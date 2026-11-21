#ifndef BWAOPT_FULL_FM_INDEX_H
#define BWAOPT_FULL_FM_INDEX_H

#include "paired_fm_index.h"

namespace paired_fm {

namespace full_index_detail {
// Little-endian continuous bit packing. Widths 1..57 need only one unaligned
// eight-byte access; the backing allocation includes seven readable tail bytes.
inline unsigned packed_width(Row rows)
{
    unsigned width = 0;
    for (Row value = rows - 1; value; value >>= 1) ++width;
    return width ? width : 1;
}

inline Row packed_load(const uint8_t *bytes, Row row, unsigned width)
{
    const Row bit = row * width;
    uint64_t word;
    std::memcpy(&word, bytes + (bit >> 3), sizeof(word));
    return (word >> (bit & 7)) & ((uint64_t{1} << width) - 1);
}

inline void packed_store(uint8_t *bytes, Row row, unsigned width, Row value)
{
    const Row bit = row * width;
    const unsigned shift = bit & 7;
    const uint64_t mask = ((uint64_t{1} << width) - 1) << shift;
    uint64_t word;
    std::memcpy(&word, bytes + (bit >> 3), sizeof(word));
    word = (word & ~mask) | (value << shift);
    std::memcpy(bytes + (bit >> 3), &word, sizeof(word));
}
} // namespace full_index_detail

// A complete SA, two-symbol FM rank, and an independent configurable prefix
// table. There is no TextSamples base class or retained legacy checkpoint data.
// Rank/extension code is derived from paired_fm_index.cpp (repository MIT
// license); the two-symbol sentinel corrections retain that implementation.
class FullIndex {
public:
    FullIndex() = default;
    FullIndex(FullIndex &&) noexcept = default;
    FullIndex &operator=(FullIndex &&) noexcept = default;
    FullIndex(const FullIndex &) = delete;
    FullIndex &operator=(const FullIndex &) = delete;

    static FullIndex build(LegacyView legacy, unsigned seed_k = 14);
    static FullIndex read_sidecar(const std::string &path, const ReferenceStamps &stamps,
                                  Row rows, Row sentinel);
    void write_sidecar(const std::string &path, const ReferenceStamps &stamps,
                       const ReferenceFingerprint &source) const;

    Row rows() const { return rows_; }
    Row sentinel() const { return sentinel_; }
    Row predecessor_of_sentinel() const { return before_sentinel_; }
    Row legacy_cutoff() const { return legacy_cutoff_; }
    unsigned bit_width() const { return bit_width_; }
    size_t locate_bytes() const { return positions_.size(); }
    size_t rank_bytes() const;
    size_t seed_table_bytes() const;

    Row true_position(Row row) const
    {
        return full_index_detail::packed_load(positions_.data(), row, bit_width_);
    }
    Row locate(Row row) const
    {
        const Row position = true_position(row);
        return position < legacy_cutoff_ ? 0 : position;
    }
    Row rank(Row row, Base a) const;
    Row pair_rank(Row row, Base a, Base b) const;
    Row pair_start(Base a, Base b) const { return pair_start_[a * 4 + b]; }
    Base symbol(Row row) const;
    Interval extend(Interval interval, Base a) const;
    Extension extend_two(Interval interval, Base a, Base b) const;
    Extension extend_two_forward(Interval interval, Base a, Base b) const;
    void prefetch(Row row) const;
    void prefetch_rank(Row row) const;

    unsigned seed_table_k() const { return seed_k_; }
    Interval seed_interval(uint32_t code) const;
    void prefetch_seed(uint32_t code) const;

private:
    static constexpr unsigned tile_shift = 6;
    static constexpr unsigned directory_shift = 16;
    struct alignas(64) Tile {
        std::array<uint16_t, 16> local;
        std::array<uint64_t, 4> planes;
    };
    struct RankDirectory {
        std::array<Row, 16> pair, pair_greater;
        std::array<Row, 4> first, first_greater;
    };
    struct alignas(16) SeedEntry { uint64_t start_low_width, opposite_high_width; };
    static_assert(sizeof(Tile) == 64 && alignof(Tile) == 64, "pair rank cache line");
    static_assert(sizeof(RankDirectory) == 320, "pair rank directory layout");
    static_assert(sizeof(SeedEntry) == 16 && alignof(SeedEntry) == 16,
                  "prefix entries do not straddle a 64-byte cache line");
    struct Endpoint { Row first, first_greater, pair, pair_greater; };
    struct DiskHeader;

    static RankDirectory summarize(const std::array<Row, 16> &pairs);
    Endpoint endpoint(Row row, Base a, Base b, bool two) const;
    void build_seed_table(unsigned k);
    void validate() const;

    Row rows_ = 0, sentinel_ = 0, before_sentinel_ = 0, legacy_cutoff_ = 0;
    Base first_at_one_ = 0;
    unsigned bit_width_ = 0, seed_k_ = 0;
    std::array<Row, 5> first_{};
    std::array<Row, 16> pair_start_{};
    RankDirectory end_{};
    std::vector<uint8_t> positions_;
    std::vector<Tile> tiles_;
    std::vector<RankDirectory> directory_;
    std::vector<SeedEntry> seed_table_;
};

} // namespace paired_fm
#endif
