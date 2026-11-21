#pragma once

#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include "bwa.h"

int bseq_read_one_packed(void *ks, bseq1_t *record, int copy_comment, bool &packed,
                        bool force_fallback = false);

namespace p4_owner {

inline size_t bitmap_bytes(size_t capacity)
{
    return capacity / 8 + (capacity % 8 != 0);
}

inline unsigned char *bitmap(bseq1_t *records, size_t capacity)
{
    return reinterpret_cast<unsigned char *>(records) + capacity * sizeof(bseq1_t);
}

inline bool marked(const unsigned char *map, size_t index)
{
    return map[index / 8] & (1u << (index % 8));
}

inline void mark(unsigned char *map, size_t index)
{
    map[index / 8] |= (1u << (index % 8));
}

[[noreturn]] inline void allocation_failure()
{
    std::fputs("[E::pipeio] cannot grow owned record descriptors\n", stderr);
    std::abort();
}

// The owner map grows transactionally with the header array. Prefix users hold
// independent headers and borrow only strings, which never move in this operation.
inline void grow(bseq1_t *&records, int64_t &capacity, int64_t count)
{
    if (count > INT_MAX - 2) allocation_failure();
    const size_t old = static_cast<size_t>(capacity);
    const size_t next = old == 0 ? 256 : (old > INT_MAX / 2 ? INT_MAX : 2 * old);
    const size_t map_bytes = bitmap_bytes(next);
    if (next > (SIZE_MAX - map_bytes) / sizeof(*records)) allocation_failure();
    auto *grown = static_cast<bseq1_t *>(std::realloc(records, next * sizeof(*records) + map_bytes));
    if (!grown) allocation_failure();
    const size_t previous_bytes = bitmap_bytes(old);
    auto *map = bitmap(grown, next);
    if (previous_bytes) std::memmove(map, bitmap(grown, old), previous_bytes);
    std::memset(map + previous_bytes, 0, map_bytes - previous_bytes);
    records = grown;
    capacity = next;
}

inline void release(bseq1_t &record, bool packed)
{
    std::free(record.name);
    if (!packed) {
        std::free(record.comment);
        std::free(record.seq);
        std::free(record.qual);
    }
    std::free(record.sam);
}

#ifdef BWAOPT_P4_RECORD_OWNER_AUDIT
inline bool force_fallback()
{
    static const unsigned long every = [] {
        const char *value = std::getenv("BWAOPT_P4_OWNER_FAIL_EVERY");
        if (!value) return 0ul;
        char *end = nullptr;
        const unsigned long interval = std::strtoul(value, &end, 10);
        if (!*value || *end || interval == 0) std::abort();
        return interval;
    }();
    static thread_local unsigned long consumed = 0;
    return every && ++consumed % every == 0;
}
#else
inline constexpr bool force_fallback() { return false; }
#endif

} // namespace p4_owner
