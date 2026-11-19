#ifndef BWAOPT_REPEAT_PREFIX_H
#define BWAOPT_REPEAT_PREFIX_H

#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <immintrin.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

namespace repeat_prefix {

constexpr uint64_t version = 1;
constexpr uint64_t cap = 255;
constexpr uint64_t step = 64;
constexpr char magic[8] = {'B', 'W', 'R', 'E', 'P', '1', '\r', '\n'};

struct IndexIdentity {
    uint64_t device, inode, bytes, mtime_sec, mtime_nsec, ctime_sec, ctime_nsec;

    static IndexIdentity from(const struct stat &s) {
        return {uint64_t(s.st_dev), uint64_t(s.st_ino), uint64_t(s.st_size),
                uint64_t(s.st_mtim.tv_sec), uint64_t(s.st_mtim.tv_nsec),
                uint64_t(s.st_ctim.tv_sec), uint64_t(s.st_ctim.tv_nsec)};
    }
};

struct Header {
    char format[8];
    uint64_t format_version, endian, rows, sentinel, max_length, sample_step;
    IndexIdentity index;
    uint64_t payload_crc;
};

static_assert(sizeof(Header) == 120, "repeat-prefix sidecar header layout");

inline uint64_t words(uint64_t rows) { return (2 * rows + 63) / 64; }
inline uint64_t samples(uint64_t rows) { return (rows + step - 1) / step; }

class Mapping {
    const void *base_ = nullptr;
    size_t size_ = 0;

public:
    Mapping() = default;
    Mapping(const Mapping &) = delete;
    Mapping &operator=(const Mapping &) = delete;
    ~Mapping() { if (base_) munmap(const_cast<void *>(base_), size_); }

    bool open(const char *path, struct stat *info = nullptr) {
        int fd = ::open(path, O_RDONLY | O_CLOEXEC);
        if (fd < 0) return false;
        struct stat s;
        if (fstat(fd, &s) || !S_ISREG(s.st_mode) || s.st_size <= 0 ||
            uint64_t(s.st_size) > SIZE_MAX) {
            close(fd);
            return false;
        }
        void *base = mmap(nullptr, s.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
        close(fd);
        if (base == MAP_FAILED) return false;
        base_ = base;
        size_ = s.st_size;
        if (info) *info = s;
        return true;
    }

    const uint8_t *data() const { return static_cast<const uint8_t *>(base_); }
    size_t size() const { return size_; }
};

class Annotation {
    Mapping mapping_;
    const uint64_t *marks_ = nullptr;
    const uint8_t *directory_ = nullptr;
    uint64_t rows_ = 0;

public:
    bool load(const char *path, uint64_t rows, uint64_t sentinel, const struct stat &s) {
        if (!mapping_.open(path) || mapping_.size() < sizeof(Header)) return false;
        Header h;
        memcpy(&h, mapping_.data(), sizeof(h));
        const auto identity = IndexIdentity::from(s);
        if (memcmp(h.format, magic, sizeof(h.format)) != 0 ||
            h.format_version != version || h.endian != 0x0807060504030201ULL ||
            h.rows != rows || h.sentinel != sentinel || h.max_length != cap ||
            h.sample_step != step || memcmp(&h.index, &identity, sizeof(identity)) != 0)
            return false;
        const uint64_t payload_size = words(rows) * 8 + samples(rows);
        if (mapping_.size() - sizeof(Header) != payload_size) return false;
        const uint8_t *payload = mapping_.data() + sizeof(Header);
        if (crc32_z(0, payload, payload_size) != h.payload_crc) return false;
        marks_ = reinterpret_cast<const uint64_t *>(payload);
        directory_ = payload + words(rows) * 8;
        rows_ = rows;
        return true;
    }

    void prefetch(uint64_t pos) const {
        const uint64_t sampled = pos & ~(step - 1);
        _mm_prefetch(reinterpret_cast<const char *>(directory_ + sampled / step), _MM_HINT_T0);
        _mm_prefetch(reinterpret_cast<const char *>(marks_ + (2 * sampled) / 64), _MM_HINT_T0);
        const uint64_t end = (2 * pos + cap) / 64;
        const uint64_t last = words(rows_) - 1;
        _mm_prefetch(reinterpret_cast<const char *>(marks_ + (end < last ? end : last)), _MM_HINT_T0);
    }

    // Select starts at a sampled one, then skips full words and selects
    // within the last word. Each adjacent start drops by at most one in V.
    uint64_t seek(uint64_t pos) const {
        uint64_t sampled = pos & ~(step - 1);
        unsigned remaining = pos - sampled;
        uint64_t bit = 2 * sampled + directory_[sampled / step];
        if (!remaining) return bit;
        uint64_t word = bit >> 6;
        uint64_t candidates = marks_[word] & (~uint64_t(0) << (bit & 63));
        for (;;) {
            unsigned in_word = __builtin_popcountll(candidates);
            if (remaining < in_word) break;
            remaining -= in_word;
            ++word;
            if (word == words(rows_)) return 2 * rows_;
            candidates = marks_[word];
        }
#if defined(__BMI2__)
        candidates = _pdep_u64(uint64_t(1) << remaining, candidates);
#else
        while (remaining--) candidates &= candidates - 1;
#endif
        return 64 * word + __builtin_ctzll(candidates);
    }

    uint64_t previous(uint64_t bit) const {
        if (!bit) return 2 * rows_;
        --bit;
        uint64_t word = bit >> 6;
        uint64_t candidates = marks_[word] & (~uint64_t(0) >> (63 - (bit & 63)));
        while (!candidates && word)
            candidates = marks_[--word];
        return candidates ? 64 * word + 63 - __builtin_clzll(candidates) : 2 * rows_;
    }

    int value(uint64_t pos, uint64_t bit) const {
        return bit >= 2 * pos && bit - 2 * pos <= cap && bit < 2 * rows_
            ? int(bit - 2 * pos) : -1;
    }
};

} // namespace repeat_prefix

#endif
