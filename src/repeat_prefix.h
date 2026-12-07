#ifndef BWAOPT_REPEAT_PREFIX_H
#define BWAOPT_REPEAT_PREFIX_H

#include <algorithm>
#include <cerrno>
#include "index_memory.h"
#include "index_binding.h"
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

// Version 2 appends IndexContent to the header and the receipt: the size and CRC-32 of INDEX.bwt.2bit.64, so
// that the sidecar binds to the index by content when the index's identity differs from the build (after a
// copy, or on another node; src/index_binding.h). Version 1 binds by identity only and is still read.
constexpr uint64_t version = 2;
constexpr uint64_t identity_version = 1;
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

struct IndexContent {
    uint64_t bytes;
    uint32_t crc, reserved;
};

static_assert(sizeof(Header) == 120, "repeat-prefix sidecar header layout");
static_assert(sizeof(Header) % alignof(uint64_t) == 0);
static_assert(sizeof(IndexIdentity) == 56);
static_assert(sizeof(IndexContent) == 16 && (sizeof(Header) + sizeof(IndexContent)) % alignof(uint64_t) == 0,
              "repeat-prefix version-2 header layout");

// The payload follows the header: 120 bytes in version 1, 136 bytes (Header, IndexContent) in version 2.
inline size_t header_bytes(uint64_t format_version)
{
    return format_version == identity_version ? sizeof(Header) : sizeof(Header) + sizeof(IndexContent);
}

constexpr char receipt_magic[8] = {'B','W','R','E','P','M','A','P'};
constexpr uint64_t receipt_version = 2;   // version 1: without the IndexContent that follows Receipt
constexpr uint64_t receipt_endian = 0x0807060504030201ULL;

struct Receipt {
    char magic[8];
    uint64_t version, endian, rows, sentinel, payload_crc;
    IndexIdentity index, annotation;
};

static_assert(sizeof(Receipt) == 160);

struct ReceiptV2 {
    Receipt base;
    IndexContent index_content;
};

static_assert(sizeof(ReceiptV2) == 176 && offsetof(ReceiptV2, index_content) == sizeof(Receipt));

inline bool same_identity(const IndexIdentity &a, const IndexIdentity &b) {
    return std::memcmp(&a, &b, sizeof(a)) == 0;
}

inline bool trusted_readonly(const struct stat &s) {
    return S_ISREG(s.st_mode) && s.st_size > 0 && !(s.st_mode & 0222) &&
           (s.st_uid == 0 || s.st_uid == geteuid());
}

inline bool read_at(int fd, void *buffer, size_t count, off_t offset) {
    auto *data = static_cast<uint8_t *>(buffer);
    while (count) {
        const ssize_t size = pread(fd, data, count, offset);
        if (size < 0 && errno == EINTR) continue;
        if (size <= 0) return false;
        data += size;
        count -= size;
        offset += size;
    }
    return true;
}

// Reads a version 1 or 2 receipt; content is zero for version 1.
inline bool load_receipt(const char *path, Receipt &proof, IndexContent &content) {
    const int fd = open(path, O_RDONLY | O_CLOEXEC | O_NONBLOCK | O_NOFOLLOW);
    if (fd < 0) return false;
    struct stat before, after;
    ReceiptV2 full{};
    const bool ok = !fstat(fd, &before) && trusted_readonly(before) &&
        (before.st_size == sizeof(Receipt) || before.st_size == sizeof(ReceiptV2)) &&
        read_at(fd, &full, size_t(before.st_size), 0) &&
        !fstat(fd, &after) && trusted_readonly(after) &&
        same_identity(IndexIdentity::from(before), IndexIdentity::from(after));
    close(fd);
    proof = full.base;
    content = full.index_content;
    const uint64_t expected = before.st_size == sizeof(Receipt) ? identity_version : receipt_version;
    return ok && !memcmp(proof.magic, receipt_magic, sizeof(proof.magic)) &&
           proof.version == expected && proof.endian == receipt_endian &&
           (proof.version == identity_version || (!content.reserved && content.bytes == proof.index.bytes));
}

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
    size_t header_bytes_ = sizeof(Header);
    uint8_t *mapping_ = nullptr;
    size_t bytes_ = 0;
    bool huge_ = false;
    const uint64_t *marks_ = nullptr;
    const uint8_t *directory_ = nullptr;
    uint64_t rows_ = 0;

    static double ms(Clock::time_point start, Clock::time_point end) {
        return std::chrono::duration<double, std::milli>(end - start).count();
    }

    static void legacy_hint() {
        index_binding::legacy_hint("repeat-prefix");
    }

    static index_binding::Stamp stamp(const IndexIdentity &i) {
        return {i.device, i.inode, i.bytes, i.mtime_sec, i.mtime_nsec, i.ctime_sec, i.ctime_nsec};
    }

    void release() {
        if (mapping_ && huge_) index_thp::release(mapping_);
        else if (mapping_) munmap(mapping_, bytes_);
        huge_ = false;
        if (fd_ >= 0) close(fd_);
        fd_ = -1;
        header_bytes_ = sizeof(Header);
        mapping_ = nullptr;
        bytes_ = 0;
        marks_ = nullptr;
        directory_ = nullptr;
        rows_ = 0;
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

    template<bool Copy>
    bool check_payload(uint8_t *payload, size_t bytes, uint64_t expected, unsigned workers,
                       size_t chunks, LoadTimes *times) {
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
            const size_t end = std::min(bytes, chunk_bytes * ((part + 1) * chunks / workers));
            for (size_t from = start; from < end; from += chunk_bytes) {
                const size_t length = std::min(chunk_bytes, end - from);
                const auto began = times ? Clock::now() : Clock::time_point{};
                if constexpr (Copy)
                    if (!read_at(fd_, payload + from, length, header_bytes_ + from)) return;
                const auto copied = times ? Clock::now() : Clock::time_point{};
                result.crc = crc32_z(result.crc, payload + from, length);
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

    using Prefault = bool (*)(uint8_t *, size_t, int);
    template<bool Mapped>
    bool load_candidate(const char *path, uint64_t rows, uint64_t sentinel, const struct stat &s,
                        int nthreads, LoadTimes *times, const Receipt *proof = nullptr,
                        int index_fd = -1, Prefault prefault = nullptr, const char **reason = nullptr,
                        const IndexContent *proof_content = nullptr) {
        if constexpr (Mapped) *reason = "annotation";
        fd_ = ::open(path, O_RDONLY | O_CLOEXEC | O_NONBLOCK | (Mapped ? O_NOFOLLOW : 0));
        if (fd_ < 0 || flock(fd_, LOCK_SH | LOCK_NB)) return false;
        struct stat source;
        Header h;
        IndexContent content{};
        if (fstat(fd_, &source) || !S_ISREG(source.st_mode) ||
            source.st_size < int64_t(sizeof(h)) || !read_at(fd_, &h, sizeof(h), 0))
            return false;
        const bool legacy = h.format_version == identity_version;
        if (!legacy && (h.format_version != version || source.st_size < int64_t(header_bytes(version)) ||
                        !read_at(fd_, &content, sizeof(content), sizeof(h)) || content.reserved ||
                        content.bytes != h.index.bytes))
            return false;
        header_bytes_ = header_bytes(h.format_version);
        const auto identity = IndexIdentity::from(s);
        if (memcmp(h.format, magic, sizeof(h.format)) != 0 ||
            h.endian != 0x0807060504030201ULL ||
            h.rows != rows || h.sentinel != sentinel || h.max_length != cap ||
            h.sample_step != step)
            return false;
        // The identity of INDEX.bwt.2bit.64, or else (version 2) its size and CRC-32.
        if (!same_identity(h.index, identity)) {
            if constexpr (Mapped) *reason = "source";
            if (legacy) {
                legacy_hint();
                return false;
            }
            index_binding::File file;
            file.fd = index_fd;
            file.current = stamp(identity);
            file.recorded = stamp(h.index);
            file.bytes = content.bytes;
            file.crc = content.crc;
            if (index_fd < 0 || !index_binding::verify("repeat-prefix", {file}, nthreads)) return false;
            if constexpr (Mapped) *reason = "annotation";
        }
        const uint64_t payload_size = words(rows) * 8 + samples(rows);
        if (payload_size > SIZE_MAX || uint64_t(source.st_size) - header_bytes_ != payload_size)
            return false;

        const auto before = IndexIdentity::from(source);
        if constexpr (Mapped) {
            *reason = "identity";
            // A version-2 receipt names the annotation by content: its header is compared below and its
            // payload is checked against the receipt's CRC, so a copy owned by this user or root is accepted.
            if (!trusted_readonly(source) || proof->version != h.format_version ||
                !same_identity(h.index, proof->index) || h.payload_crc != proof->payload_crc ||
                (legacy ? !same_identity(before, proof->annotation)
                        : (proof_content->bytes != content.bytes || proof_content->crc != content.crc)))
                return false;
            *reason = "map";
        }

        // The copy remains an owned snapshot even if its source later changes.
        // A mapped source has the trusted publisher's stable inode contract.
        const size_t mapped_size = Mapped ? size_t(source.st_size) : size_t(payload_size);
        if (Mapped && uint64_t(source.st_size) > SIZE_MAX) return false;
        const bool huge = !Mapped && index_thp::requested(index_thp::rp);
        void *memory;
        if constexpr (Mapped) {
            // Shared, 2 MiB-congruent and advised for huge pages before the prefault.
            const auto shared = index_shared::map(fd_, 0, mapped_size, index_shared::huge_advice());
            memory = shared.base ? shared.base : MAP_FAILED;
        } else {
            memory = huge ? index_thp::allocate(index_thp::rp, mapped_size)
                          : mmap(nullptr, mapped_size, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        }
        if (memory == MAP_FAILED) return false;
        mapping_ = static_cast<uint8_t *>(memory);
        bytes_ = mapped_size;
        huge_ = huge;
        uint8_t *payload = mapping_ + (Mapped ? header_bytes_ : 0);
        const size_t chunks = (payload_size - 1) / chunk_bytes + 1;
        const unsigned workers = std::min(chunks, size_t(std::clamp(nthreads, 1, int(max_workers))));
        if (times) times->workers = workers;
        struct stat current;
        if constexpr (Mapped) {
            *reason = "prefault";
            if (!prefault(mapping_, bytes_, nthreads)) return false;
            *reason = "during-prefault";
            if (fstat(fd_, &current) || !same_identity(before, IndexIdentity::from(current)) ||
                memcmp(mapping_, &h, sizeof(h)) ||
                (!legacy && memcmp(mapping_ + sizeof(h), &content, sizeof(content))))
                return false;
            *reason = "crc";
        }
        if (huge) {
            // The budgeted huge-page loader fills the copy; the checksum is the same.
            const auto began = times ? Clock::now() : Clock::time_point{};
            if (!index_thp::load(fd_, header_bytes_, payload, payload_size, nthreads)) return false;
            if (times) times->copy_ms = ms(began, Clock::now());
            if (!check_payload<false>(payload, payload_size, h.payload_crc, workers, chunks, times))
                return false;
            if (!index_thp::seal(mapping_, bytes_)) return false;
        } else {
            if (!check_payload<!Mapped>(payload, payload_size, h.payload_crc, workers, chunks, times))
                return false;
            if constexpr (!Mapped)
                if (mprotect(mapping_, bytes_, PROT_READ)) return false;
        }
        if (fstat(fd_, &current) || !same_identity(before, IndexIdentity::from(current))) return false;

        marks_ = reinterpret_cast<const uint64_t *>(payload);
        directory_ = payload + words(rows) * 8;
        rows_ = rows;
        if constexpr (Mapped) *reason = "layout";
        if (!valid_layout(workers, times)) return false;
        if constexpr (Mapped) {
            *reason = "after-validation";
            struct stat last_index;
            if (fstat(fd_, &current) || !trusted_readonly(current) ||
                !same_identity(before, IndexIdentity::from(current)) ||
                fstat(index_fd, &last_index) || !S_ISREG(last_index.st_mode) ||
                !same_identity(identity, IndexIdentity::from(last_index)))
                return false;
            *reason = nullptr;
        }
        return true;
    }

public:
    Annotation() = default;
    Annotation(const Annotation &) = delete;
    Annotation &operator=(const Annotation &) = delete;
    ~Annotation() { release(); }

    // index_fd: INDEX.bwt.2bit.64, with the identity in s; needed to bind by content (version 2) when the
    // identity differs from the build.
    bool load(const char *path, uint64_t rows, uint64_t sentinel, const struct stat &s,
              int nthreads = 1, LoadTimes *times = nullptr, int index_fd = -1) {
        if (!rows || rows > 0x7fffffffffULL || sentinel >= rows || fd_ != -1) return false;
        if (times) *times = {};
        if (load_candidate<false>(path, rows, sentinel, s, nthreads, times, nullptr, index_fd)) return true;
        release();
        return false;
    }

    bool load_mapped(const char *path, const char *proof_path, uint64_t rows, uint64_t sentinel,
                     int index_fd, int nthreads, Prefault prefault, const char *&reason,
                     LoadTimes *times = nullptr) {
        reason = "geometry";
        if (!rows || rows > 0x7fffffffffULL || sentinel >= rows || fd_ != -1 || !prefault)
            return false;
        if (times) *times = {};
        Receipt proof{};
        IndexContent proof_content{};
        reason = "receipt";
        if (!load_receipt(proof_path, proof, proof_content) || proof.rows != rows || proof.sentinel != sentinel)
            return false;
        struct stat index;
        reason = "source";
        // A version-1 receipt binds INDEX.bwt.2bit.64 by identity only; version 2 also by content, which
        // load_candidate checks with the sidecar's header.
        if (fstat(index_fd, &index) || !S_ISREG(index.st_mode))
            return false;
        if (proof.version == identity_version && !same_identity(proof.index, IndexIdentity::from(index))) {
            legacy_hint();
            return false;
        }
        if (load_candidate<true>(path, rows, sentinel, index, nthreads, times,
                                 &proof, index_fd, prefault, &reason, &proof_content))
            return true;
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
