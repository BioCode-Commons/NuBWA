#ifndef BWAOPT_FULL_FM_INDEX_INLINE_H
#define BWAOPT_FULL_FM_INDEX_INLINE_H

#if defined(__GNUC__) || defined(__clang__)
#define NUBWA_FULL_INLINE inline __attribute__((always_inline))
#else
#define NUBWA_FULL_INLINE inline
#endif

// Inline rank kernels derived from full_fm_index.cpp and the base-specialized
// bwd_ext_rank kernel in FMI_smem_batch.cpp, under the repository MIT license.
// Included by full_fm_index.h after the complete FullIndex declaration.
namespace paired_fm {
namespace full_index_detail {

NUBWA_FULL_INLINE uint64_t rank_prefix(unsigned offset)
{
    return (uint64_t{1} << offset) - 1;
}

template<Base A> NUBWA_FULL_INLINE uint64_t rank_equal(uint64_t low, uint64_t high)
{
    static_assert(A < 4, "DNA base");
    return (A & 1 ? low : ~low) & (A & 2 ? high : ~high);
}

NUBWA_FULL_INLINE uint64_t rank_equal(uint64_t low, uint64_t high, Base a)
{
    return (low ^ (uint64_t{a & 1} - 1)) & (high ^ (uint64_t{a >> 1} - 1));
}

template<Base A> NUBWA_FULL_INLINE uint64_t rank_greater(uint64_t low, uint64_t high)
{
    if constexpr (A == 0) return low | high;
    if constexpr (A == 1) return high;
    if constexpr (A == 2) return low & high;
    return 0;
}

NUBWA_FULL_INLINE uint64_t rank_greater(uint64_t low, uint64_t high, Base a)
{
    const uint64_t high_differs = high ^ (uint64_t{0} - (a >> 1));
    return (high & high_differs) | (low & ~high_differs & (uint64_t{a & 1} - 1));
}

NUBWA_FULL_INLINE uint64_t rank_local(const uint16_t *counts)
{
    static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "packed counter lane order");
    uint64_t packed;
    std::memcpy(&packed, counts, sizeof(packed));
    return packed;
}

NUBWA_FULL_INLINE unsigned rank_sum(uint64_t packed)
{
    // At most 65,472 preceding rows occur within one directory block, so
    // additions of these 16-bit lanes cannot carry into a neighboring lane.
    return (packed * 0x0001000100010001ULL) >> 48;
}

template<Base A> NUBWA_FULL_INLINE unsigned rank_local_greater(const uint16_t *counts)
{
    uint64_t packed = 0;
    if constexpr (A < 1) packed += rank_local(counts + 4);
    if constexpr (A < 2) packed += rank_local(counts + 8);
    if constexpr (A < 3) packed += rank_local(counts + 12);
    return rank_sum(packed);
}

NUBWA_FULL_INLINE bool rank_contains(Row begin, Row end, Row row)
{
    return begin <= row && row < end;
}

NUBWA_FULL_INLINE Interval unpack_seed(uint64_t start_low_width, uint64_t opposite_high_width)
{
    constexpr uint64_t mask = (uint64_t{1} << 40) - 1;
    return {start_low_width & mask, opposite_high_width & mask,
            (start_low_width >> 40) | ((opposite_high_width >> 40) << 24)};
}

} // namespace full_index_detail

template<Base A> NUBWA_FULL_INLINE Row FullIndex::rank_base(Row row) const
{
    using namespace full_index_detail;
    Row value;
    if (row == rows_) {
        value = end_.first[A];
    } else {
        const auto &tile = tiles_[row >> tile_shift];
        const auto &dir = directory_[row >> directory_shift];
        const uint64_t bits = rank_equal<A>(tile.planes[2], tile.planes[3]);
        value = dir.first[A] + rank_sum(rank_local(tile.local.data() + A * 4)) +
                __builtin_popcountll(bits & rank_prefix(row & 63));
    }
    const unsigned missing_second = before_sentinel_ < row;
    value += (A == first_at_one_) * missing_second;
    if constexpr (A == 0) value -= (sentinel_ < row) + missing_second;
    return value;
}

NUBWA_FULL_INLINE Row FullIndex::rank(Row row, Base a) const
{
    switch (a) {
    case 0: return rank_base<0>(row);
    case 1: return rank_base<1>(row);
    case 2: return rank_base<2>(row);
    default: return rank_base<3>(row);
    }
}

NUBWA_FULL_INLINE Row FullIndex::pair_rank(Row row, Base a, Base b) const
{
    using namespace full_index_detail;
    const unsigned code = a * 4 + b;
    Row value;
    if (row == rows_) {
        value = end_.pair[code];
    } else {
        const auto &tile = tiles_[row >> tile_shift];
        const auto &dir = directory_[row >> directory_shift];
        const uint64_t bits = rank_equal(tile.planes[2], tile.planes[3], a) &
                              rank_equal(tile.planes[0], tile.planes[1], b);
        value = dir.pair[code] + tile.local[code] +
                __builtin_popcountll(bits & rank_prefix(row & 63));
    }
    return value - (code == 0) * ((sentinel_ < row) + (before_sentinel_ < row));
}

template<Base A> NUBWA_FULL_INLINE Interval FullIndex::extend_base(Interval interval) const
{
    static_assert(A < 4, "DNA base");
    const Row end = interval.k + interval.size;
    const Row start_rank = rank_base<A>(interval.k);
    const Row size = rank_base<A>(end) - start_rank;
    // The four base counts and the sentinel account for every input row.
    // As in the original scalar kernel, A needs no second base count, C
    // subtracts A, G adds T, and T only needs the sentinel correction.
    if constexpr (A == 0) {
        interval.l += interval.size - size;
    } else if constexpr (A == 1) {
        interval.l += interval.size - size - (rank_base<0>(end) - rank_base<0>(interval.k));
    } else {
        interval.l += full_index_detail::rank_contains(interval.k, end, sentinel_);
        if constexpr (A == 2) interval.l += rank_base<3>(end) - rank_base<3>(interval.k);
    }
    interval.k = first_[A] + start_rank;
    interval.size = size;
    return interval;
}

NUBWA_FULL_INLINE Interval FullIndex::extend(Interval interval, Base a) const
{
    switch (a) {
    case 0: return extend_base<0>(interval);
    case 1: return extend_base<1>(interval);
    case 2: return extend_base<2>(interval);
    default: return extend_base<3>(interval);
    }
}

NUBWA_FULL_INLINE bool FullIndex::try_extend_singleton(Interval interval, Base a, Interval &result) const
{
    if (interval.size != 1 || symbol(interval.k) != a) return false;
    result = {first_[a] + rank(interval.k, a), interval.l, 1};
    return true;
}

template<Base A> NUBWA_FULL_INLINE FullIndex::Endpoint FullIndex::pair_endpoint(Row row, Base b) const
{
    using namespace full_index_detail;
    const unsigned code = A * 4 + b;
    Endpoint value;
    if (row == rows_) {
        value = {end_.first[A], end_.first_greater[A], end_.pair[code], end_.pair_greater[code]};
    } else {
        const auto &tile = tiles_[row >> tile_shift];
        const auto &dir = directory_[row >> directory_shift];
        const uint64_t prefix = rank_prefix(row & 63);
        const uint64_t first_bits = rank_equal<A>(tile.planes[2], tile.planes[3]) & prefix;
        const uint64_t same_first = rank_local(tile.local.data() + A * 4);
        value.first = dir.first[A] + rank_sum(same_first) + __builtin_popcountll(first_bits);
        value.first_greater = dir.first_greater[A] + rank_local_greater<A>(tile.local.data()) +
                              __builtin_popcountll(rank_greater<A>(tile.planes[2], tile.planes[3]) & prefix);
        value.pair = dir.pair[code] + tile.local[code] +
                     __builtin_popcountll(first_bits & rank_equal(tile.planes[0], tile.planes[1], b));
        value.pair_greater = dir.pair_greater[code] + rank_sum((same_first >> (16 * b)) >> 16) +
                             __builtin_popcountll(first_bits & rank_greater(tile.planes[0], tile.planes[1], b));
    }
    const unsigned missing_second = before_sentinel_ < row;
    const unsigned exceptions = (sentinel_ < row) + missing_second;
    value.first += (A == first_at_one_) * missing_second;
    if constexpr (A == 0) value.first -= exceptions;
    value.first_greater += (first_at_one_ > A) * missing_second;
    value.pair -= (code == 0) * exceptions;
    return value;
}

template<Base A> NUBWA_FULL_INLINE Extension FullIndex::extend_two_base(Interval interval, Base b) const
{
    const Row end = interval.k + interval.size;
    const auto lo = pair_endpoint<A>(interval.k, b);
    const auto hi = pair_endpoint<A>(end, b);
    Interval one{first_[A] + lo.first, interval.l, hi.first - lo.first};
    if constexpr (A == 0) {
        one.l += interval.size - one.size;
    } else {
        one.l += full_index_detail::rank_contains(interval.k, end, sentinel_);
        if constexpr (A < 3) one.l += hi.first_greater - lo.first_greater;
    }
    return {one, {pair_start(A, b) + lo.pair,
                  one.l + (A == first_at_one_ && full_index_detail::rank_contains(interval.k, end, before_sentinel_)) +
                      hi.pair_greater - lo.pair_greater,
                  hi.pair - lo.pair}};
}

NUBWA_FULL_INLINE Extension FullIndex::extend_two(Interval interval, Base a, Base b) const
{
    switch (a) {
    case 0: return extend_two_base<0>(interval, b);
    case 1: return extend_two_base<1>(interval, b);
    case 2: return extend_two_base<2>(interval, b);
    default: return extend_two_base<3>(interval, b);
    }
}

NUBWA_FULL_INLINE Extension FullIndex::extend_two_forward(Interval interval, Base a, Base b) const
{
    auto value = extend_two({interval.l, interval.k, interval.size}, 3 - a, 3 - b);
    std::swap(value.first.k, value.first.l);
    std::swap(value.second.k, value.second.l);
    return value;
}

NUBWA_FULL_INLINE Base FullIndex::symbol(Row row) const
{
    if (row == sentinel_) return 4;
    if (row == before_sentinel_) return first_at_one_;
    const auto &tile = tiles_[row >> tile_shift];
    const unsigned offset = row & 63;
    return ((tile.planes[2] >> offset) & 1) | (((tile.planes[3] >> offset) & 1) << 1);
}

NUBWA_FULL_INLINE void FullIndex::prefetch(Row row) const
{
    __builtin_prefetch(positions_.data() + ((row * bit_width_) >> 3));
}

NUBWA_FULL_INLINE void FullIndex::prefetch_rank(Row row) const
{
    // N is a valid endpoint and uses the small terminal directory. The first
    // and first_greater arrays share the directory's final aligned cache line.
    if (row < rows_) {
        __builtin_prefetch(&tiles_[row >> tile_shift]);
        __builtin_prefetch(directory_[row >> directory_shift].first.data());
    }
}

NUBWA_FULL_INLINE Interval FullIndex::seed_interval(uint32_t code) const
{
    const auto &entry = seed_table_[code];
    return full_index_detail::unpack_seed(entry.start_low_width, entry.opposite_high_width);
}

NUBWA_FULL_INLINE void FullIndex::prefetch_seed(uint32_t code) const
{
    __builtin_prefetch(seed_table_.data() + code);
}

} // namespace paired_fm
#undef NUBWA_FULL_INLINE
#endif
