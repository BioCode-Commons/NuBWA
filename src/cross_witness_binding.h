#ifndef BWAOPT_CROSS_WITNESS_BINDING_H
#define BWAOPT_CROSS_WITNESS_BINDING_H

#include <array>
#include "cross_witness_reference.h"
#include "index_binding.h"
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace cross_witness {

using Identity = std::array<uint64_t, 7>;
constexpr std::array<char, 8> binding_magic{'B', 'W', 'X', 'W', 'I', 'T', '\r', '\n'};
// Version 2 adds the CRC-32 of both files, so that the manifest binds to them by content when their identity
// differs from the build (after a copy, or on another node; src/index_binding.h). Version 1 (152 bytes, no
// checksums) binds by identity only and is still read.
constexpr uint64_t binding_version = 2;
constexpr uint64_t identity_binding_version = 1;
constexpr uint64_t binding_endian = 0x0102030405060708ULL;

inline Identity identity(const struct stat &s)
{
    return {uint64_t(s.st_dev), uint64_t(s.st_ino), uint64_t(s.st_size),
            uint64_t(s.st_mtim.tv_sec), uint64_t(s.st_mtim.tv_nsec),
            uint64_t(s.st_ctim.tv_sec), uint64_t(s.st_ctim.tv_nsec)};
}

inline bool identify(int fd, Identity &result)
{
    struct stat s{};
    if (fstat(fd, &s) || !S_ISREG(s.st_mode) || s.st_size <= 0) return false;
    result = identity(s);
    return true;
}

inline bool matches(int fd, const Identity &expected)
{
    Identity opened{};
    return identify(fd, opened) && opened == expected;
}

struct Manifest {
    std::array<char,8> magic;
    uint64_t version, endian, rows, sentinel;
    Identity bwt, text;
    uint32_t bwt_crc = 0, text_crc = 0;   // version 2
};
constexpr size_t identity_manifest_bytes = 152;
static_assert(sizeof(Manifest) == 160 && offsetof(Manifest, bwt_crc) == identity_manifest_bytes);

inline bool load_manifest(const char *path, Manifest &m)
{
    // The opt-in manifest is a local attestation from a trusted publisher.
    // Never accept a writable copy or an attestation owned by another user.
    const int fd = open(path, O_RDONLY | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK);
    if (fd < 0) return false;
    struct stat before{}, after{};
    m = Manifest{};
    bool good = fstat(fd, &before) == 0 && S_ISREG(before.st_mode) &&
                (before.st_size == sizeof(m) || before.st_size == identity_manifest_bytes) &&
                (before.st_uid == 0 || before.st_uid == geteuid()) &&
                !(before.st_mode & (S_IWUSR | S_IWGRP | S_IWOTH));
    const size_t bytes = good ? size_t(before.st_size) : 0;
    auto *dst = reinterpret_cast<char *>(&m);
    size_t done = 0;
    while (good && done < bytes) {
        const ssize_t n = read(fd, dst + done, bytes - done);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) good = false;
        else done += size_t(n);
    }
    good = good && fstat(fd, &after) == 0 && identity(before) == identity(after);
    close(fd);
    const uint64_t version = bytes == identity_manifest_bytes ? identity_binding_version : binding_version;
    return good && m.magic == binding_magic && m.version == version && m.endian == binding_endian &&
           m.rows > 1 && m.rows <= 0x7fffffffffULL && m.sentinel > 0 && m.sentinel < m.rows &&
           m.text[2] == m.rows - 1;
}

class Binding;
inline thread_local Binding *loading_reference = nullptr;

class Binding {
    const FMI_search *owner_;
    Manifest proof_{};
    Reference reference_{};
    bool requested_ = false, trusted_ = false;
    bool bwt_open_ = false, bwt_ready_ = false, text_open_ = false;
    Identity bwt_seen_{}, text_seen_{};   // the identities accepted when the files were opened

    // True when fd has the recorded identity, or else (version 2) the recorded size and CRC-32.
    bool bound(int fd, const Identity &recorded, uint32_t crc, Identity &seen, int threads) const
    {
        if (!identify(fd, seen)) return false;
        if (seen == recorded) return true;
        if (proof_.version == identity_binding_version) {
            index_binding::legacy_hint("cross-witness");
            return false;
        }
        index_binding::File file;
        file.fd = fd;
        file.current = seen;
        file.recorded = recorded;
        file.bytes = recorded[2];
        file.crc = crc;
        return index_binding::verify("cross-witness", {file}, threads);
    }

public:
    explicit Binding(const FMI_search *owner) : owner_(owner)
    {
        const char *path = std::getenv("BWAOPT_CROSS_WITNESS");
        requested_ = path && *path && std::strcmp(path, "0") != 0;
        trusted_ = requested_ && load_manifest(path, proof_);
        if (trusted_) loading_reference = this;
    }

    Binding(const Binding &) = delete;
    Binding &operator=(const Binding &) = delete;

    ~Binding()
    {
        if (loading_reference == this) loading_reference = nullptr;
        const Reference *expected = &reference_;
        active_reference.compare_exchange_strong(expected, nullptr, std::memory_order_release,
                                                  std::memory_order_relaxed);
    }

    void begin_bwt(const FMI_search *owner, int fd, int threads)
    {
        if (trusted_ && owner == owner_) bwt_open_ = bound(fd, proof_.bwt, proof_.bwt_crc, bwt_seen_, threads);
    }

    void finish_bwt(const FMI_search *owner, int fd, uint64_t rows, uint64_t sentinel, bool backends)
    {
        if (owner != owner_) return;
        bwt_ready_ = bwt_open_ && backends && rows == proof_.rows && sentinel == proof_.sentinel &&
                     matches(fd, bwt_seen_);
    }

    void begin_text(int fd, int threads)
    {
        text_open_ = bwt_ready_ && bound(fd, proof_.text, proof_.text_crc, text_seen_, threads);
    }

    void publish(int fd, const uint8_t *text, int64_t length, const uint8_t *packed)
    {
        if (loading_reference == this) loading_reference = nullptr;
        if (!requested_) return;
        if (!trusted_ || !text_open_ || (!text && !packed) || length <= 0 || uint64_t(length) != proof_.text[2] ||
            !matches(fd, text_seen_)) {
            std::fprintf(stderr, "[CROSS-WITNESS] binding=fallback\n");
            return;
        }
        // The borrowed text remains live until all BWT workers have joined.
        // The published inode must stay immutable during the alignment.
        reference_ = {owner_, text, uint64_t(length), packed};
        active_reference.store(&reference_, std::memory_order_release);
        std::fprintf(stderr, "[CROSS-WITNESS] binding=verified\n");
    }
};

} // namespace cross_witness
#endif
