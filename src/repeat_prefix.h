#ifndef BWAOPT_REPEAT_PREFIX_H
#define BWAOPT_REPEAT_PREFIX_H

#include <cerrno>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <immintrin.h>
#include <sys/file.h>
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
    int fd_ = -1;
    uint8_t *payload_ = nullptr;
    size_t bytes_ = 0;
    const uint64_t *marks_ = nullptr;
    const uint8_t *directory_ = nullptr;
    uint64_t rows_ = 0;

    bool read_exact(void *buffer, size_t count) const {
        auto *data = static_cast<uint8_t *>(buffer);
        while (count) {
            const ssize_t size = read(fd_, data, count);
            if (size < 0 && errno == EINTR) continue;
            if (size <= 0) return false;
            data += size;
            count -= size;
        }
        return true;
    }

    bool valid_layout() const {
        const uint64_t last = 2 * (rows_ - 1);
        if ((marks_[last / 64] >> (last % 64)) != 1) return false;
        uint64_t word = 0, rank_before = 0;
        for (uint64_t pos = 0; pos < rows_; pos += step) {
            const uint8_t length = directory_[pos / step];
            const uint64_t bit = 2 * pos + length;
            if (pos + length >= rows_ || bit / 64 < word) return false;
            while (word < bit / 64)
                rank_before += __builtin_popcountll(marks_[word++]);
            const uint64_t selected = uint64_t(1) << (bit % 64);
            if (!(marks_[word] & selected) ||
                rank_before + __builtin_popcountll(marks_[word] & (selected - 1)) != pos)
                return false;
        }
        const uint64_t end = words(rows_);
        while (word < end) rank_before += __builtin_popcountll(marks_[word++]);
        return rank_before == rows_;
    }

public:
    Annotation() = default;
    Annotation(const Annotation &) = delete;
    Annotation &operator=(const Annotation &) = delete;
    ~Annotation() {
        if (payload_) munmap(payload_, bytes_);
        if (fd_ >= 0) close(fd_);
    }

    bool load(const char *path, uint64_t rows, uint64_t sentinel, const struct stat &s) {
        if (!rows || rows > 0x7fffffffffULL || sentinel >= rows || fd_ != -1) return false;
        fd_ = ::open(path, O_RDONLY | O_CLOEXEC | O_NONBLOCK);
        if (fd_ < 0 || flock(fd_, LOCK_SH | LOCK_NB)) return false;
        struct stat source;
        Header h;
        if (fstat(fd_, &source) || !S_ISREG(source.st_mode) ||
            source.st_size < int64_t(sizeof(h)) || !read_exact(&h, sizeof(h)))
            return false;
        const auto identity = IndexIdentity::from(s);
        if (memcmp(h.format, magic, sizeof(h.format)) != 0 ||
            h.format_version != version || h.endian != 0x0807060504030201ULL ||
            h.rows != rows || h.sentinel != sentinel || h.max_length != cap ||
            h.sample_step != step || memcmp(&h.index, &identity, sizeof(identity)) != 0)
            return false;
        const uint64_t payload_size = words(rows) * 8 + samples(rows);
        if (payload_size > SIZE_MAX || uint64_t(source.st_size) - sizeof(h) != payload_size)
            return false;

        // Seal a private snapshot so a subsequently replaced or truncated
        // file cannot alter values or fault a live annotation reader.
        void *memory = mmap(nullptr, payload_size, PROT_READ | PROT_WRITE,
                            MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (memory == MAP_FAILED) return false;
        payload_ = static_cast<uint8_t *>(memory);
        bytes_ = payload_size;
        if (!read_exact(payload_, bytes_) || crc32_z(0, payload_, bytes_) != h.payload_crc ||
            mprotect(payload_, bytes_, PROT_READ))
            return false;
        marks_ = reinterpret_cast<const uint64_t *>(payload_);
        directory_ = payload_ + words(rows) * 8;
        rows_ = rows;
        return valid_layout();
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
        if (bit >= 2 * rows_) return 2 * rows_;
        uint64_t word = bit >> 6;
        uint64_t candidates = marks_[word] & (~uint64_t(0) << (bit & 63));
        if (!(candidates & (uint64_t(1) << (bit & 63)))) return 2 * rows_;
        if (!remaining) return bit;
        constexpr uint64_t select_words = 1 + (2 * (step - 1) + cap + 63) / 64;
        const uint64_t beyond = word + select_words;
        for (;;) {
            unsigned in_word = __builtin_popcountll(candidates);
            if (remaining < in_word) break;
            remaining -= in_word;
            ++word;
            if (word == beyond || word == words(rows_)) return 2 * rows_;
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
        const uint64_t word_limit = (cap + 1 + 63) / 64;
        const uint64_t first = word >= word_limit ? word - word_limit : 0;
        while (!candidates && word != first)
            candidates = marks_[--word];
        return candidates ? 64 * word + 63 - __builtin_clzll(candidates) : 2 * rows_;
    }

    int value(uint64_t pos, uint64_t bit) const {
        return bit >= 2 * pos && bit - 2 * pos <= cap && bit - pos < rows_
            ? int(bit - 2 * pos) : -1;
    }
};

} // namespace repeat_prefix

#endif
