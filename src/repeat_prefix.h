#ifndef BWAOPT_REPEAT_PREFIX_H
#define BWAOPT_REPEAT_PREFIX_H

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <immintrin.h>
#include <pthread.h>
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

struct LoadTimes {
    double copy_ms = 0, crc_ms = 0, payload_ms = 0, layout_ms = 0;
    unsigned workers = 1, readers = 1, validators = 1;
};

class Annotation {
    static constexpr unsigned max_workers = 8;
    static constexpr size_t chunk_bytes = 2u << 20;
    using Clock = std::chrono::steady_clock;

    int fd_ = -1;
    uint8_t *payload_ = nullptr;
    size_t bytes_ = 0;
    const uint64_t *marks_ = nullptr;
    const uint8_t *directory_ = nullptr;
    uint64_t rows_ = 0;

    static double ms(Clock::time_point start, Clock::time_point end) {
        return std::chrono::duration<double, std::milli>(end - start).count();
    }

    void release() {
        if (payload_) munmap(payload_, bytes_);
        if (fd_ >= 0) close(fd_);
        fd_ = -1;
        payload_ = nullptr;
        bytes_ = 0;
        marks_ = nullptr;
        directory_ = nullptr;
        rows_ = 0;
    }

    bool pread_exact(void *buffer, size_t count, off_t offset) const {
        auto *data = static_cast<uint8_t *>(buffer);
        while (count) {
            const ssize_t size = pread(fd_, data, count, offset);
            if (size < 0 && errno == EINTR) continue;
            if (size <= 0) return false;
            data += size;
            count -= size;
            offset += size;
        }
        return true;
    }

    template<class Task>
    static unsigned run_ranges(unsigned workers, Task &task) {
        struct Job { Task *task; unsigned part; };
        Job jobs[max_workers - 1];
        pthread_t threads[max_workers - 1];
        auto entry = [](void *argument) -> void * {
            const auto &job = *static_cast<Job *>(argument);
            (*job.task)(job.part);
            return nullptr;
        };
        unsigned started = 1;
        for (; started < workers; ++started) {
            jobs[started - 1] = {&task, started};
            if (pthread_create(&threads[started - 1], nullptr, entry, &jobs[started - 1]))
                break;
        }
        task(0);
        for (unsigned part = started; part < workers; ++part)
            task(part);
        for (unsigned part = 1; part < started; ++part)
            if (pthread_join(threads[part - 1], nullptr)) std::abort();
        return started;
    }

    bool copy_and_check(uint64_t expected, unsigned workers, size_t chunks, LoadTimes *times) {
        struct Part {
            uLong crc = 0;
            size_t bytes = 0;
            double copy_ms = 0, crc_ms = 0;
            bool ok = false;
        };
        Part parts[max_workers];
        auto copy = [&](unsigned part) {
            auto &result = parts[part];
            const size_t start = chunk_bytes * (part * chunks / workers);
            const size_t end = std::min(bytes_, chunk_bytes * ((part + 1) * chunks / workers));
            for (size_t from = start; from < end; from += chunk_bytes) {
                const size_t length = std::min(chunk_bytes, end - from);
                const auto began = times ? Clock::now() : Clock::time_point{};
                if (!pread_exact(payload_ + from, length, sizeof(Header) + from)) return;
                const auto copied = times ? Clock::now() : Clock::time_point{};
                result.crc = crc32_z(result.crc, payload_ + from, length);
                if (times) {
                    result.copy_ms += ms(began, copied);
                    result.crc_ms += ms(copied, Clock::now());
                }
            }
            result.bytes = end - start;
            result.ok = true;
        };
        const auto start = times ? Clock::now() : Clock::time_point{};
        const unsigned readers = run_ranges(workers, copy);
        uLong crc = 0;
        for (unsigned part = 0; part < workers; ++part) {
            const auto &result = parts[part];
            if (!result.ok) return false;
            crc = crc32_combine(crc, result.crc, result.bytes);
            if (times) {
                times->copy_ms = std::max(times->copy_ms, result.copy_ms);
                times->crc_ms = std::max(times->crc_ms, result.crc_ms);
            }
        }
        if (times) {
            times->payload_ms = ms(start, Clock::now());
            times->readers = readers;
        }
        return crc == expected;
    }

    bool sample_bit(uint64_t sample, uint64_t &bit) const {
        const uint64_t pos = sample * step;
        const uint8_t length = directory_[sample];
        bit = 2 * pos + length;
        return pos + length < rows_;
    }

    // An interior range counts from its first sampled mark, inclusive.
    // Its predecessor proves that mark's absolute rank. Both ranges check
    // the shared mark, the first starts at bit zero and the last checks N.
    bool valid_range(uint64_t begin, uint64_t end, uint64_t count) const {
        uint64_t start_bit = 0;
        if (begin && !sample_bit(begin, start_bit)) return false;
        uint64_t word = start_bit / 64;
        uint64_t bits = marks_[word] & (~uint64_t(0) << (start_bit % 64));
        uint64_t rank_before = begin * step;
        for (uint64_t sample = begin; sample <= end && sample < count; ++sample) {
            uint64_t bit;
            if (!sample_bit(sample, bit) || bit / 64 < word) return false;
            while (word < bit / 64) {
                rank_before += __builtin_popcountll(bits);
                bits = marks_[++word];
            }
            const uint64_t selected = uint64_t(1) << (bit % 64);
            if (!(bits & selected) ||
                rank_before + __builtin_popcountll(bits & (selected - 1)) != sample * step)
                return false;
        }
        if (end != count) return true;
        for (;;) {
            rank_before += __builtin_popcountll(bits);
            if (++word == words(rows_)) break;
            bits = marks_[word];
        }
        return rank_before == rows_;
    }

    bool valid_layout(unsigned workers, LoadTimes *times) const {
        const uint64_t last = 2 * (rows_ - 1);
        if ((marks_[last / 64] >> (last % 64)) != 1) return false;
        const uint64_t count = samples(rows_);
        bool part_ok[max_workers] = {};
        auto check = [&](unsigned part) {
            part_ok[part] = valid_range(part * count / workers, (part + 1) * count / workers, count);
        };
        const auto start = times ? Clock::now() : Clock::time_point{};
        const auto validators = run_ranges(workers, check);
        if (times) {
            times->layout_ms = ms(start, Clock::now());
            times->validators = validators;
        }
        return std::all_of(part_ok, part_ok + workers, [](bool ok) { return ok; });
    }

    bool load_candidate(const char *path, uint64_t rows, uint64_t sentinel, const struct stat &s,
                        int nthreads, LoadTimes *times) {
        fd_ = ::open(path, O_RDONLY | O_CLOEXEC | O_NONBLOCK);
        if (fd_ < 0 || flock(fd_, LOCK_SH | LOCK_NB)) return false;
        struct stat source;
        Header h;
        if (fstat(fd_, &source) || !S_ISREG(source.st_mode) ||
            source.st_size < int64_t(sizeof(h)) || !pread_exact(&h, sizeof(h), 0))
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

        // Read directly into one owned mapping. An external change after
        // validation cannot change this snapshot or fault a later lookup.
        void *memory = mmap(nullptr, payload_size, PROT_READ | PROT_WRITE,
                            MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (memory == MAP_FAILED) return false;
        payload_ = static_cast<uint8_t *>(memory);
        bytes_ = payload_size;
        const size_t chunks = (bytes_ - 1) / chunk_bytes + 1;
        const unsigned workers = std::min(chunks, size_t(std::clamp(nthreads, 1, int(max_workers))));
        if (times) times->workers = workers;
        if (!copy_and_check(h.payload_crc, workers, chunks, times) ||
            mprotect(payload_, bytes_, PROT_READ))
            return false;
        struct stat current;
        if (fstat(fd_, &current)) return false;
        const auto before = IndexIdentity::from(source);
        const auto after = IndexIdentity::from(current);
        if (memcmp(&before, &after, sizeof(before))) return false;

        marks_ = reinterpret_cast<const uint64_t *>(payload_);
        directory_ = payload_ + words(rows) * 8;
        rows_ = rows;
        return valid_layout(workers, times);
    }

public:
    Annotation() = default;
    Annotation(const Annotation &) = delete;
    Annotation &operator=(const Annotation &) = delete;
    ~Annotation() { release(); }

    bool load(const char *path, uint64_t rows, uint64_t sentinel, const struct stat &s,
              int nthreads = 1, LoadTimes *times = nullptr) {
        if (!rows || rows > 0x7fffffffffULL || sentinel >= rows || fd_ != -1) return false;
        if (times) *times = {};
        if (load_candidate(path, rows, sentinel, s, nthreads, times)) return true;
        release();
        return false;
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

    bool unique_twenty(uint64_t p) const
    {
        if (p >= rows_ || rows_ - p <= 20) return false;
        const uint64_t sample = p & ~(step - 1);
        const uint64_t first = 2 * sample + directory_[sample / step];
        const uint64_t last = std::min(2 * p + 19, 2 * rows_ - 1);
        if (last < first) return false;
        const uint64_t lo = first / 64, hi = last / 64;
        unsigned score = 0;
        for (uint64_t i = lo; i <= hi; ++i) {
            uint64_t bits = marks_[i];
            if (i == lo) bits &= UINT64_MAX << (first & 63);
            if (i == hi) bits &= UINT64_MAX >> (63 - (last & 63));
            score += __builtin_popcountll(bits);
        }
        return score >= p - sample + 1;
    }

    int value(uint64_t pos, uint64_t bit) const {
        return bit >= 2 * pos && bit - 2 * pos <= cap && bit - pos < rows_
            ? int(bit - 2 * pos) : -1;
    }
};

} // namespace repeat_prefix

#endif
