// Shared FM core sidecar (reference.fm-core): the FM checkpoints of INDEX.bwt.2bit.64 and the packed reference
// of INDEX.pac, each at a 2 MiB-aligned file offset. Aligners map both sections read-only and shared, so every
// aligner on a host uses the same page-cache pages, and a mapping advised with MADV_HUGEPAGE gets 2 MiB folios
// when it first reads them. The checkpoints start at offset 48 in INDEX.bwt.2bit.64, which no mapping can align.
//
// Layout: Header at offset 0, the checkpoint bytes at offset 2 MiB, the packed reference bytes (the first
// l_pac / 4 + 1 bytes of INDEX.pac, which the loader reads) at the next 2 MiB boundary, nothing after them.
// The header binds the sidecar to INDEX.bwt.2bit.64 and INDEX.pac: their identity (device, inode, size,
// modification and change times) and, from version 2, their CRC-32. A file whose identity differs from the
// build (after a copy, or on another node) is accepted if its size and CRC-32 match (src/index_binding.h). The
// header also records the CRC-32 of each section. The builder compares INDEX.0123 with the decoded INDEX.pac;
// when they are equal it records the identity (and CRC-32) of INDEX.0123, and aligners then skip that
// comparison while INDEX.0123 is bound in the same way.
#ifndef BWA_FM_CORE_H
#define BWA_FM_CORE_H

#include "index_memory.h"
#include "index_binding.h"
#include <array>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <dlfcn.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <thread>
#include <type_traits>
#include <unistd.h>
#include <vector>
#include <zlib.h>

namespace fm_core {

using Identity = std::array<uint64_t, 7>;
constexpr std::array<char, 8> magic = {'N', 'U', 'B', 'W', 'A', 'C', 'O', 'R'};
constexpr uint32_t version = 2;            // adds the CRC-32 of the bound index files
constexpr uint32_t identity_version = 1;   // binds the index files by identity only; still read
constexpr uint64_t endian = 0x0807060504030201ULL;
constexpr uint64_t alignment = uint64_t(2) << 20;
constexpr uint64_t bwt_header_bytes = 6 * sizeof(int64_t);   // reference length and the five counts
constexpr uint64_t checkpoint_bytes = 64;                     // sizeof(CP_OCC)
constexpr unsigned checkpoint_shift = 6;                      // CP_SHIFT
constexpr uint64_t flag_text = 1;                             // INDEX.0123 equals the decoded INDEX.pac

struct Section {
    uint64_t offset, length;
    uint32_t crc, reserved;
};

struct Header {
    std::array<char, 8> magic;
    uint32_t version, bytes;
    uint64_t endian, flags;
    int64_t rows, counts[5], l_pac;
    Identity bwt, pac, text;
    Section checkpoints, packed;
    uint32_t bwt_crc, pac_crc, text_crc, reserved, reserved_tail, header_crc;
};
static_assert(std::is_trivially_copyable<Header>::value && sizeof(Section) == 24 && sizeof(Header) == 328,
              "fm-core header layout");

struct HeaderV1 {
    std::array<char, 8> magic;
    uint32_t version, bytes;
    uint64_t endian, flags;
    int64_t rows, counts[5], l_pac;
    Identity bwt, pac, text;
    Section checkpoints, packed;
    uint32_t reserved, header_crc;
};
static_assert(std::is_trivially_copyable<HeaderV1>::value && sizeof(HeaderV1) == 312 &&
              offsetof(HeaderV1, reserved) == offsetof(Header, bwt_crc), "fm-core version-1 header layout");

inline Identity identity(const struct stat &s)
{
    return {uint64_t(s.st_dev), uint64_t(s.st_ino), uint64_t(s.st_size),
            uint64_t(s.st_mtim.tv_sec), uint64_t(s.st_mtim.tv_nsec),
            uint64_t(s.st_ctim.tv_sec), uint64_t(s.st_ctim.tv_nsec)};
}

inline bool identify(int fd, Identity &result)
{
    struct stat s{};
    if (fstat(fd, &s) || !S_ISREG(s.st_mode)) return false;
    result = identity(s);
    return true;
}

inline bool identify(const char *path, Identity &result)
{
    struct stat s{};
    if (stat(path, &s) || !S_ISREG(s.st_mode)) return false;
    result = identity(s);
    return true;
}

inline uint64_t align_up(uint64_t value) { return (value + alignment - 1) & ~(alignment - 1); }

inline uint64_t checkpoint_section_bytes(int64_t rows)
{
    return ((uint64_t(rows) >> checkpoint_shift) + 1) * checkpoint_bytes;
}

inline uint64_t packed_section_bytes(int64_t l_pac) { return uint64_t(l_pac) / 4 + 1; }

// CRC-32 (zlib convention); libdeflate's carry-less multiply version when the host has it.
inline uint32_t crc32_update(uint32_t crc, const uint8_t *data, size_t bytes)
{
    using Function = uint32_t (*)(uint32_t, const void *, size_t);
    static const Function function = [] {
        void *handle = dlopen("libdeflate.so.0", RTLD_LAZY | RTLD_LOCAL);
        return handle ? reinterpret_cast<Function>(dlsym(handle, "libdeflate_crc32")) : nullptr;
    }();
    if (function) return function(crc, data, bytes);
    return uint32_t(crc32_z(crc, data, bytes));
}

inline uint32_t header_checksum(const Header &header)
{
    return crc32_update(0, reinterpret_cast<const uint8_t *>(&header), offsetof(Header, header_crc));
}

inline uint32_t header_checksum(const HeaderV1 &header)
{
    return crc32_update(0, reinterpret_cast<const uint8_t *>(&header), offsetof(HeaderV1, header_crc));
}

// Reads a version 1 or 2 header into h (version 1 without checksums). Returns nullptr or the reason.
inline const char *read_header(int fd, Header &h);

// True when the index file (open as fd, or at path) has the identity recorded in h, or else (version 2) its
// size and CRC-32; seen is its identity now.
inline bool bound(const Header &h, const Identity &recorded, uint32_t crc, int fd, const char *path,
                  Identity &seen, index_binding::Check &check)
{
    if (fd >= 0 ? !identify(fd, seen) : !identify(path, seen)) return false;
    if (seen == recorded) return true;
    if (h.version == identity_version) {
        index_binding::legacy_hint("fm-core");
        return false;
    }
    index_binding::File file;
    file.fd = fd;
    file.path = path;
    file.current = seen;
    file.recorded = recorded;
    file.bytes = recorded[2];
    file.crc = crc;
    return check.file(file);
}

// CRC-32 of data[0, bytes) on up to `threads` workers in 2 MiB chunks. With populate, each chunk is first
// faulted in with MADV_POPULATE_READ. Workers interleave new page-cache pages over the NUMA nodes.
inline bool parallel_crc(const uint8_t *data, size_t bytes, int threads, bool populate, uint32_t &crc)
{
    const size_t chunk = alignment;
    const size_t chunks = bytes ? (bytes - 1) / chunk + 1 : 0;
    const size_t workers = std::max<size_t>(1, std::min<size_t>(chunks, size_t(std::max(threads, 1))));
    std::vector<uint32_t> part;
    std::vector<size_t> part_bytes;
    try {
        part.assign(workers, 0);
        part_bytes.assign(workers, 0);
    } catch (...) {
        return false;
    }
    std::atomic<bool> ok{true};
    auto work = [&](size_t worker) {
        index_shared::Interleave interleave;
        const size_t first = chunks * worker / workers, last = chunks * (worker + 1) / workers;
        uint32_t value = 0;
        for (size_t c = first; c < last && ok.load(std::memory_order_relaxed); ++c) {
            const size_t from = c * chunk, length = std::min(chunk, bytes - from);
#ifdef MADV_POPULATE_READ
            if (populate && madvise(const_cast<uint8_t *>(data) + from - (uintptr_t(data + from) & 4095),
                                    length + (uintptr_t(data + from) & 4095), MADV_POPULATE_READ)) {
                ok = false;
                return;
            }
#endif
            value = crc32_update(value, data + from, length);
            part_bytes[worker] += length;
        }
        part[worker] = value;
    };
    std::vector<std::thread> pool;
    try {
        for (size_t worker = 1; worker < workers; ++worker) pool.emplace_back(work, worker);
    } catch (...) {
        ok = false;
    }
    if (ok) work(0);
    for (auto &thread : pool) thread.join();
    if (!ok) return false;
    uint32_t total = 0;
    for (size_t worker = 0; worker < workers; ++worker)
        if (part_bytes[worker]) total = uint32_t(crc32_combine(total, part[worker], z_off_t(part_bytes[worker])));
    crc = total;
    return true;
}

inline bool read_exact(int fd, void *buffer, size_t bytes, uint64_t offset)
{
    auto *at = static_cast<uint8_t *>(buffer);
    while (bytes) {
        const ssize_t n = pread(fd, at, bytes, off_t(offset));
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) return false;
        at += n;
        offset += uint64_t(n);
        bytes -= size_t(n);
    }
    return true;
}

// The sidecar after a successful load. The two mappings are handed to their users (the FM index and the
// index loader), which register them with index_thp so that index_thp::release() unmaps them.
struct State {
    bool loaded = false;
    Header header{};
    Identity pac_seen{};   // the identity of INDEX.pac accepted at load
    index_shared::Map checkpoints, packed;
    bool checkpoints_taken = false, packed_taken = false, packed_bound = false;
};

inline State &state()
{
    static State s;
    return s;
}

inline void unmap(index_shared::Map &map)
{
    if (map.base) munmap(map.base, map.length);
    map = {};
}

// Forgets the previous index load: unmaps what it did not hand out and clears its bindings. Call at the
// start of every index load.
inline void reset()
{
    State &s = state();
    unmap(s.checkpoints);
    unmap(s.packed);
    s = State{};
}

// Maps and validates the sidecar at path for the index whose INDEX.bwt.2bit.64 is open as bwt_fd, with the
// reference length and the five counts as read from it, and whose packed reference is pac_path. Returns
// nullptr on success, or the reason the sidecar was not used (nothing stays mapped then).
inline const char *load(const char *path, int bwt_fd, int64_t rows, const int64_t counts[5], const char *pac_path,
                        int threads)
{
    reset();
    State &s = state();
    const auto started = std::chrono::steady_clock::now();
    // Never block on a FIFO or follow a link at the last component; the launcher passes a resolved path.
    const int fd = open(path, O_RDONLY | O_CLOEXEC | O_NONBLOCK | O_NOFOLLOW);
    if (fd < 0) return "cannot open it (missing, a symbolic link, or unreadable)";
    struct Close {
        int fd;
        ~Close() { close(fd); }
    } closer{fd};
    struct stat opened{};
    if (fstat(fd, &opened) || !S_ISREG(opened.st_mode)) return "not a regular file";
    // Only an immutable sidecar can be mapped: the mapping shares its later contents.
    if ((opened.st_mode & 0222) || (opened.st_uid != 0 && opened.st_uid != geteuid()))
        return "writable or owned by another user";
    Header h{};
    if (const char *failure = read_header(fd, h)) return failure;
    if (h.rows <= 1 || h.l_pac <= 0 || h.checkpoints.offset != alignment ||
        h.checkpoints.length != checkpoint_section_bytes(h.rows) ||
        h.packed.offset != align_up(h.checkpoints.offset + h.checkpoints.length) ||
        h.packed.length != packed_section_bytes(h.l_pac) ||
        uint64_t(opened.st_size) != h.packed.offset + h.packed.length ||
        h.packed.offset + h.packed.length > SIZE_MAX)
        return "invalid geometry";
    if (h.rows != rows || std::memcmp(h.counts, counts, sizeof(h.counts)))
        return "built for another FM index";
    Identity bwt{}, pac{};
    {
        // The identity of each file, or else its size and CRC-32 (after a copy, or on another node).
        index_binding::Check check("fm-core", threads);
        if (!bound(h, h.bwt, h.bwt_crc, bwt_fd, nullptr, bwt, check))
            return "INDEX.bwt.2bit.64 changed since it was built";
        if (!bound(h, h.pac, h.pac_crc, -1, pac_path, pac, check)) return "INDEX.pac changed since it was built";
        check.report();
    }

    const bool huge = index_shared::huge_advice();
    index_shared::Map checkpoints = index_shared::map(fd, h.checkpoints.offset, h.checkpoints.length, huge);
    if (!checkpoints.data) return "cannot map the checkpoints";
    index_shared::Map packed = index_shared::map(fd, h.packed.offset, h.packed.length, huge);
    if (!packed.data) {
        unmap(checkpoints);
        return "cannot map the packed reference";
    }
    const char *failure = nullptr;
    uint32_t checkpoint_crc = 0, packed_crc = 0;
    const auto crc_started = std::chrono::steady_clock::now();
    if (!parallel_crc(checkpoints.data, h.checkpoints.length, threads, true, checkpoint_crc) ||
        !parallel_crc(packed.data, h.packed.length, threads, true, packed_crc))
        failure = "cannot read it";
    else if (checkpoint_crc != h.checkpoints.crc || packed_crc != h.packed.crc)
        failure = "incorrect section checksum";
    const double crc_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - crc_started).count();
    // Spot checks against the source files: 256 checkpoints and 256 packed windows of 64 bytes.
    if (!failure) {
        const int pac_fd = open(pac_path, O_RDONLY | O_CLOEXEC);
        uint8_t source[64];
        const uint64_t entries = h.checkpoints.length / checkpoint_bytes;
        for (uint64_t i = 0; i < 256 && !failure; ++i) {
            const uint64_t entry = i == 255 ? entries - 1 : entries / 255 * i;
            if (!read_exact(bwt_fd, source, checkpoint_bytes, bwt_header_bytes + entry * checkpoint_bytes) ||
                std::memcmp(source, checkpoints.data + entry * checkpoint_bytes, checkpoint_bytes))
                failure = "checkpoints differ from INDEX.bwt.2bit.64";
        }
        for (uint64_t i = 0; i < 256 && !failure; ++i) {
            const uint64_t length = std::min<uint64_t>(64, h.packed.length);
            const uint64_t at = i == 255 ? h.packed.length - length : (h.packed.length - length) / 255 * i;
            if (pac_fd < 0 || !read_exact(pac_fd, source, length, at) ||
                std::memcmp(source, packed.data + at, length))
                failure = "packed reference differs from INDEX.pac";
        }
        if (pac_fd >= 0) close(pac_fd);
    }
    struct stat after{};
    Identity bwt_now{}, pac_now{};
    if (!failure && (fstat(fd, &after) || identity(after) != identity(opened) || !identify(bwt_fd, bwt_now) ||
                     bwt_now != bwt || !identify(pac_path, pac_now) || pac_now != pac))
        failure = "changed while loading";
    if (failure) {
        unmap(checkpoints);
        unmap(packed);
        return failure;
    }
    const size_t checkpoint_huge = index_thp::huge_bytes(static_cast<const char *>(checkpoints.base),
                                                         checkpoints.length);
    const size_t packed_huge = index_thp::huge_bytes(static_cast<const char *>(packed.base), packed.length);
    s.loaded = true;
    s.header = h;
    s.pac_seen = pac;
    s.checkpoints = checkpoints;
    s.packed = packed;
    std::fprintf(stderr, "[fm-core] storage=shared path=%s cp_bytes=%llu cp_huge_bytes=%zu pac_bytes=%llu "
                 "pac_huge_bytes=%zu huge_advice=%d text_bound=%d crc_s=%.3f seconds=%.3f\n", path,
                 static_cast<unsigned long long>(h.checkpoints.length), checkpoint_huge,
                 static_cast<unsigned long long>(h.packed.length), packed_huge, int(huge), int(h.flags & flag_text),
                 crc_seconds, std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count());
    if (huge && checkpoint_huge != SIZE_MAX && checkpoint_huge < checkpoints.length / 2)
        std::fprintf(stderr, "[fm-core] the page cache holds most of %s in small pages; "
                     "'tools/nubwa warm' moves it to huge pages\n", path);
    return nullptr;
}

// The mapped checkpoints after a successful load, registered for index_thp::release(); nullptr otherwise.
inline const void *take_checkpoints()
{
    State &s = state();
    if (!s.loaded || !s.checkpoints.data) return nullptr;
    index_thp::adopt(index_thp::cp, s.checkpoints);
    const void *data = s.checkpoints.data;
    s.checkpoints = {};
    s.checkpoints_taken = true;
    return data;
}

// The mapped packed reference if it belongs to the open INDEX.pac with l_pac bases; nullptr otherwise. The
// mapping is released when it is not taken. When it does not match, the sidecar is not used at all:
// checkpoints_rejected() then tells the FM index to replace its mapped checkpoints with a copy.
inline uint8_t *take_packed(int64_t l_pac, int pac_fd)
{
    State &s = state();
    if (!s.loaded || !s.packed.data) return nullptr;
    Identity pac{};
    // BWAOPT_FM_CORE_TEST_LATE_PAC=1 (test/fm_core_regress.py) rejects it here as a changed INDEX.pac would.
    const char *late = std::getenv("BWAOPT_FM_CORE_TEST_LATE_PAC");
    if (l_pac != s.header.l_pac || !identify(pac_fd, pac) || pac != s.pac_seen || (late && !std::strcmp(late, "1"))) {
        std::fprintf(stderr, "[fm-core] not used: INDEX.pac does not match when the index is loaded; "
                     "reading the index\n");
        unmap(s.packed);
        s.loaded = false;
        return nullptr;
    }
    index_thp::adopt(index_thp::ref, s.packed);
    auto *data = const_cast<uint8_t *>(s.packed.data);
    s.packed = {};
    s.packed_taken = s.packed_bound = true;
    return data;
}

// True when the checkpoints were taken from a sidecar that was then rejected.
inline bool checkpoints_rejected()
{
    const State &s = state();
    return s.checkpoints_taken && !s.loaded;
}

// True when INDEX.0123 (open as fd) is the file the builder found equal to the decoded INDEX.pac (by identity,
// or else by size and CRC-32), and the packed reference in use came from this sidecar's validated INDEX.pac.
inline bool text_bound(int fd, int threads = 1)
{
    const State &s = state();
    if (!s.loaded || !s.packed_bound || !(s.header.flags & flag_text)) return false;
    Identity text{};
    index_binding::Check check("fm-core INDEX.0123", threads);
    if (!bound(s.header, s.header.text, s.header.text_crc, fd, nullptr, text, check)) return false;
    check.report();
    return true;
}

inline const char *read_header(int fd, Header &h)
{
    struct Prefix {
        std::array<char, 8> magic;
        uint32_t version, bytes;
    } prefix{};
    if (!read_exact(fd, &prefix, sizeof(prefix), 0)) return "truncated header";
    if (prefix.magic != magic) return "unsupported format";
    if (prefix.version == identity_version && prefix.bytes == sizeof(HeaderV1)) {
        HeaderV1 old{};
        if (!read_exact(fd, &old, sizeof(old), 0)) return "truncated header";
        if (old.endian != endian || old.reserved || old.checkpoints.reserved || old.packed.reserved ||
            (old.flags & ~flag_text))
            return "unsupported format";
        if (old.header_crc != header_checksum(old)) return "incorrect header checksum";
        h = Header{};
        std::memcpy(&h, &old, offsetof(HeaderV1, reserved));
        return nullptr;
    }
    if (prefix.version != version || prefix.bytes != sizeof(Header)) return "unsupported format";
    if (!read_exact(fd, &h, sizeof(h), 0)) return "truncated header";
    if (h.endian != endian || h.reserved || h.reserved_tail || h.checkpoints.reserved || h.packed.reserved ||
        (h.flags & ~flag_text))
        return "unsupported format";
    if (h.header_crc != header_checksum(h)) return "incorrect header checksum";
    if (!(h.flags & flag_text) && h.text_crc) return "unsupported format";
    return nullptr;
}

} // namespace fm_core
#endif
