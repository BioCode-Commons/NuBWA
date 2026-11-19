#ifndef SA_ROW_CACHE_H
#define SA_ROW_CACHE_H

#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>
#include "mech_scratch.h"

namespace sa_lookup {

constexpr size_t retained_slots = 8192;

inline int32_t emitted_count(int64_t interval_size, int32_t max_occ)
{
    if (interval_size <= 0 || max_occ <= 0) return 0;
    return std::min<int64_t>(interval_size, max_occ);
}

// Scratch belongs to the calling thread, not to an index. Each call starts a
// new epoch, including when the caller switches indexes.
struct RowCache {
    static constexpr unsigned bits = 12;
    static constexpr unsigned size = 1 << bits;
    static constexpr unsigned duplicate_limit = 4096;
    int64_t row[size] = {};
    int32_t slot[size] = {};
    uint32_t row_epoch[size] = {};
    uint32_t epoch = 0;
    std::vector<std::pair<int32_t, int32_t>> duplicates;
    mech_buffer requests;

    void begin_call()
    {
        duplicates.clear();
        // Do not retain oversized storage, even if supplied by another user
        // of this scratch. Normal recording never grows beyond the limit.
        if (duplicates.capacity() > duplicate_limit)
            decltype(duplicates)().swap(duplicates);
        if (++epoch == 0) {
            std::memset(row_epoch, 0, sizeof(row_epoch));
            epoch = 1;
        }
    }
};

inline RowCache &row_cache()
{
    static thread_local RowCache cache;
    return cache;
}

} // namespace sa_lookup

#endif
