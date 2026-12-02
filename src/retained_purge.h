#ifndef BWAOPT_RETAINED_PURGE_H
#define BWAOPT_RETAINED_PURGE_H

#include <climits>
#include "env_default.h"
#include <cstdint>
#include <cstdlib>
#include <immintrin.h>
#include <new>

namespace retained_purge {

struct alignas(64) Block {
    int64_t begin[8], end[8];
    uint16_t region[8];
};

constexpr size_t min_regions = 16;
constexpr size_t max_regions = 4096;

// sort_one is no longer used by the single-chain sorter at this point.
inline Block *prepare(mech_buffer &scratch, size_t regions, int qlen, const mem_opt_t *opt)
{
    if (regions < min_regions || regions > max_regions || qlen <= 0 ||
        opt->a <= 0 || qlen > (INT_MAX - 1) / opt->a ||
        opt->o_del < 0 || opt->o_ins < 0 || opt->e_del <= 0 || opt->e_ins <= 0 ||
        opt->w < 0 || opt->w > INT_MAX / 2) {
        return nullptr;
    }
    const size_t blocks = (regions + 7) / 8;
    if (!scratch.try_reserve(blocks * sizeof(Block))) return nullptr;
    return ::new (scratch.data) Block[blocks];
}

inline bool enabled()
{
    static const bool active = [] {
        return env_default_on("BWAOPT_RETAINED_PURGE") && __builtin_cpu_supports("avx512f");
    }();
    return active;
}

// The seed being tested is the av entry the purge loop is at.
inline bool valid_seed(size_t ordinal, const mem_alnreg_v &av, const mem_seed_t &seed, int qlen)
{
    return ordinal < av.n && seed.aln >= 0 && size_t(seed.aln) == ordinal &&
        seed.rbeg >= 0 && seed.qbeg >= 0 && seed.qbeg < qlen && seed.len > 0 &&
        seed.len <= qlen - seed.qbeg && seed.rbeg <= INT64_MAX - seed.len;
}

// A region about to be retained is a well-formed alignment (in particular not
// marked purged, which stock's scan would skip). Checked only for regions that
// are retained: with lazy extension a seed that was not extended has no
// alignment yet, but it is purged before it could be retained.
inline bool valid_region(const mem_alnreg_t &region, int qlen)
{
    return region.qb >= 0 && region.qb <= region.qe && region.qe <= qlen &&
        region.rb >= 0 && region.rb <= region.re &&
        region.seedlen0 >= 0 && region.seedlen0 <= qlen && region.w >= 0;
}

inline void append(Block *blocks, size_t kept, size_t ordinal, const mem_alnreg_t &region)
{
    Block &block = blocks[kept / 8];
    const size_t lane = kept % 8;
    block.begin[lane] = region.rb;
    block.end[lane] = region.re;
    block.region[lane] = ordinal;
}

template<bool vector_filter>
inline bool contains(const Block *blocks, size_t kept, const mem_opt_t *opt,
                     const mem_seed_t *seed, const mem_alnreg_t *regions, int qlen)
{
    const int64_t seed_end = seed->rbeg + seed->len;
    size_t i = 0;
    if constexpr (vector_filter) {
        const __m512i begin = _mm512_set1_epi64(seed->rbeg);
        const __m512i end = _mm512_set1_epi64(seed_end);
        for (; i + 8 <= kept; i += 8) {
            const Block &block = blocks[i / 8];
            unsigned matches = _mm512_cmple_epi64_mask(_mm512_load_si512(block.begin), begin) &
                               _mm512_cmpge_epi64_mask(_mm512_load_si512(block.end), end);
            while (matches) {
                const unsigned lane = __builtin_ctz(matches);
                if (seed_contained(opt, seed, regions + block.region[lane], qlen)) return true;
                matches &= matches - 1;
            }
        }
    }
    for (; i < kept; ++i) {
        const Block &block = blocks[i / 8];
        const size_t lane = i % 8;
        if (block.begin[lane] <= seed->rbeg && block.end[lane] >= seed_end &&
            seed_contained(opt, seed, regions + block.region[lane], qlen)) {
            return true;
        }
    }
    return false;
}

} // namespace retained_purge
#endif
