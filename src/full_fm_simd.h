#ifndef BWAOPT_FULL_FM_SIMD_H
#define BWAOPT_FULL_FM_SIMD_H

#include "full_fm_index.h"

namespace paired_fm {
namespace full_index_detail {

inline uint32_t prefix_word(uint64_t bases)
{
    bases = __builtin_bswap64(bases);
    bases = (bases | (bases >> 6)) & 0x000f000f000f000fULL;
    bases = (bases | (bases >> 12)) & 0x000000ff000000ffULL;
    return uint32_t(bases | (bases >> 24)) & 0xffff;
}

// Read exactly K bytes, including for a prefix ending at the query boundary.
// The zero-filled partial word makes its unused bytes canonical padding.
template<unsigned K>
inline bool prefix_code(const uint8_t *query, uint32_t &code)
{
    static_assert(K >= 1 && K <= 14, "supported full-index prefix width");
    static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "prefix byte order");
    constexpr unsigned first = K < 8 ? K : 8;
    uint64_t low = 0;
    std::memcpy(&low, query, first);
    if constexpr (K <= 8) {
        if (low & 0xfcfcfcfcfcfcfcfcULL) return false;
        code = prefix_word(low) >> (2 * (8 - K));
    } else {
        constexpr unsigned tail = K - 8;
        uint64_t high = 0;
        std::memcpy(&high, query + 8, tail);
        if ((low | high) & 0xfcfcfcfcfcfcfcfcULL) return false;
        code = (prefix_word(low) << (2 * tail)) |
               (prefix_word(high) >> (2 * (8 - tail)));
    }
    return true;
}

} // namespace full_index_detail
} // namespace paired_fm

#if defined(__AVX512BW__)
#include <immintrin.h>

namespace paired_fm {

// A lane holds one complete rank component. Low/high interval endpoints use
// lanes 0..3/4..7; each group contains first, greater-first, pair, greater-pair.
// The caller supplies the same popcount implementation selected by the legacy
// SMEM driver, including its AVX-512BW fallback on CPUs without VPOPCNTDQ.
struct FullIndexSimd {
private:
    static inline uint64_t equal(uint64_t low, uint64_t high, Base base)
    {
        return (low ^ (uint64_t{base & 1} - 1)) &
               (high ^ (uint64_t{base >> 1} - 1));
    }

    static inline uint64_t greater(uint64_t low, uint64_t high, Base base)
    {
        const uint64_t differs = high ^ (uint64_t{0} - (base >> 1));
        return (high & differs) | (low & ~differs & (uint64_t{base & 1} - 1));
    }

    static inline uint64_t local_word(const uint16_t *counts)
    {
        uint64_t word;
        std::memcpy(&word, counts, sizeof(word));
        return word;
    }

    static inline Row sum(uint64_t word)
    {
        return (word * 0x0001000100010001ULL) >> 48;
    }

    template<bool Two>
    static inline __attribute__((always_inline)) void endpoint(
        const FullIndex &index, Row row, Base a, Base b, Row *initial, Row *bits)
    {
        const unsigned code = a * 4 + b;
        if (row == index.rows_) {
            initial[0] = index.end_.first[a];
            initial[1] = index.end_.first_greater[a];
            bits[0] = bits[1] = 0;
            if constexpr (Two) {
                initial[2] = index.end_.pair[code];
                initial[3] = index.end_.pair_greater[code];
                bits[2] = bits[3] = 0;
            }
        } else {
            const auto &tile = index.tiles_[row >> FullIndex::tile_shift];
            const auto &dir = index.directory_[row >> FullIndex::directory_shift];
            const uint64_t mask = (uint64_t{1} << (row & 63)) - 1;
            const uint64_t same = local_word(tile.local.data() + a * 4);
            const uint64_t one = local_word(tile.local.data() + 4) & (uint64_t{0} - (a < 1));
            const uint64_t two = local_word(tile.local.data() + 8) & (uint64_t{0} - (a < 2));
            const uint64_t three = local_word(tile.local.data() + 12) & (uint64_t{0} - (a < 3));
            initial[0] = dir.first[a] + sum(same);
            initial[1] = dir.first_greater[a] + sum(one + two + three);
            bits[0] = equal(tile.planes[2], tile.planes[3], a) & mask;
            bits[1] = greater(tile.planes[2], tile.planes[3], a) & mask;
            if constexpr (Two) {
                initial[2] = dir.pair[code] + tile.local[code];
                initial[3] = dir.pair_greater[code] + sum((same >> (16 * b)) >> 16);
                bits[2] = bits[0] & equal(tile.planes[0], tile.planes[1], b);
                bits[3] = bits[0] & greater(tile.planes[0], tile.planes[1], b);
            }
        }
        if constexpr (!Two) initial[2] = initial[3] = bits[2] = bits[3] = 0;

        // Corrections are unsigned: subtraction may wrap before the popcount
        // is added, but the completed rank is the same nonnegative value.
        const Row missing = index.before_sentinel_ < row;
        const Row exceptions = (index.sentinel_ < row) + missing;
        initial[0] += (a == index.first_at_one_) * missing;
        initial[0] -= (a == 0) * exceptions;
        initial[1] += (index.first_at_one_ > a) * missing;
        if constexpr (Two) initial[2] -= (code == 0) * exceptions;
    }

    template<bool Two, class Popcount>
    static inline __attribute__((always_inline)) Extension run_same_tile(
        const FullIndex &index, Interval input, Base a, Base b, Popcount popcount)
    {
        const Row end = input.k + input.size;
        const auto &tile = index.tiles_[input.k >> FullIndex::tile_shift];
        const auto &dir = index.directory_[input.k >> FullIndex::directory_shift];
        const uint64_t lower = (uint64_t{1} << (input.k & 63)) - 1;
        const uint64_t range = ((uint64_t{1} << (end & 63)) - 1) ^ lower;
        const uint64_t first = equal(tile.planes[2], tile.planes[3], a);
        const uint64_t same = local_word(tile.local.data() + a * 4);
        const Row missing_lower = index.before_sentinel_ < input.k;
        const Row exceptions_lower = (index.sentinel_ < input.k) + missing_lower;
        const Row missing_range = input.k <= index.before_sentinel_ && index.before_sentinel_ < end;
        const Row sentinel_range = input.k <= index.sentinel_ && index.sentinel_ < end;
        const Row exceptions_range = sentinel_range + missing_range;
        alignas(64) Row initial[8], bits[8], rank[8];

        // Low lanes contain absolute starts; high lanes contain only interval
        // differences. No absolute greater-prefix or upper-endpoint counters
        // need to be loaded from the shared directory/tile.
        initial[0] = dir.first[a] + sum(same) + (a == index.first_at_one_) * missing_lower -
                     (a == 0) * exceptions_lower;
        initial[1] = initial[3] = initial[7] = 0;
        initial[4] = (a == index.first_at_one_) * missing_range - (a == 0) * exceptions_range;
        initial[5] = (index.first_at_one_ > a) * missing_range;
        bits[0] = first & lower;
        bits[1] = bits[3] = 0;
        bits[4] = first & range;
        bits[5] = greater(tile.planes[2], tile.planes[3], a) & range;
        if constexpr (Two) {
            const unsigned code = a * 4 + b;
            const uint64_t pair = first & equal(tile.planes[0], tile.planes[1], b);
            initial[2] = dir.pair[code] + uint16_t(same >> (16 * b)) - (code == 0) * exceptions_lower;
            initial[6] = Row{0} - (code == 0) * exceptions_range;
            bits[2] = pair & lower;
            bits[6] = pair & range;
            bits[7] = first & range & greater(tile.planes[0], tile.planes[1], b);
        } else {
            initial[2] = initial[6] = bits[2] = bits[6] = bits[7] = 0;
        }
        const __m512i counts = _mm512_add_epi64(
            _mm512_load_si512(initial), popcount(_mm512_load_si512(bits)));
        _mm512_store_si512(rank, counts);
        const Interval one{index.first_[a] + rank[0], input.l + sentinel_range + rank[5], rank[4]};
        if constexpr (Two) {
            return {one, {index.pair_start_[a * 4 + b] + rank[2],
                one.l + (a == index.first_at_one_) * missing_range + rank[7], rank[6]}};
        }
        return {one, {}};
    }

    template<bool Two, class Popcount>
    static inline __attribute__((always_inline)) Extension run(
        const FullIndex &index, Interval input, Base a, Base b, Popcount popcount)
    {
        alignas(64) Row initial[8], bits[8], rank[8];
        const Row end = input.k + input.size;
        if (input.size - 1 < 63 && ((input.k ^ end) >> 6) == 0 && end < index.rows_)
            return run_same_tile<Two>(index, input, a, b, popcount);
        endpoint<Two>(index, input.k, a, b, initial, bits);
        endpoint<Two>(index, end, a, b, initial + 4, bits + 4);
        const __m512i counts = _mm512_add_epi64(
            _mm512_load_si512(initial), popcount(_mm512_load_si512(bits)));
        _mm512_store_si512(rank, counts);
        const Interval first{index.first_[a] + rank[0],
            input.l + (input.k <= index.sentinel_ && index.sentinel_ < end) + rank[5] - rank[1],
            rank[4] - rank[0]};
        if constexpr (Two) {
            return {first, {index.pair_start_[a * 4 + b] + rank[2],
                first.l + (a == index.first_at_one_ && input.k <= index.before_sentinel_ &&
                           index.before_sentinel_ < end) + rank[7] - rank[3],
                rank[6] - rank[2]}};
        }
        return {first, {}};
    }

public:
    template<class Popcount>
    static inline __attribute__((always_inline)) Interval extend(
        const FullIndex &index, Interval input, Base a, Popcount popcount)
    {
        return run<false>(index, input, a, 0, popcount).first;
    }

    template<class Popcount>
    static inline __attribute__((always_inline)) Extension extend_two(
        const FullIndex &index, Interval input, Base a, Base b, Popcount popcount)
    {
        return run<true>(index, input, a, b, popcount);
    }
};

} // namespace paired_fm
#endif // __AVX512BW__
#endif // BWAOPT_FULL_FM_SIMD_H
