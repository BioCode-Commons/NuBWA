#include "paired_fm_index.h"
#include "env_default.h"
#include "paired_fm_parallel.h"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <utility>

namespace paired_fm {
namespace {

constexpr unsigned tile_mask = 63;
constexpr unsigned sample_shift = 2;
constexpr unsigned sample_mask = (1u << sample_shift) - 1;
constexpr uint64_t legacy_sample_mask = SA_COMPX_MASK;

unsigned popcount(uint64_t bits)
{
    return __builtin_popcountll(bits);
}

bool contains(Row begin, Row end, Row row)
{
    return begin <= row && row < end;
}

uint64_t low_prefix(unsigned offset)
{
    return (uint64_t{1} << offset) - 1;
}

uint64_t high_prefix(unsigned offset)
{
    return ~low_prefix(63 - offset) << 1;
}

uint64_t equal_bits(uint64_t low, uint64_t high, Base a)
{
    return (low ^ (uint64_t{a & 1} - 1)) & (high ^ (uint64_t{a >> 1} - 1));
}

uint64_t greater_bits(uint64_t low, uint64_t high, Base a)
{
    const uint64_t high_differs = high ^ (uint64_t{0} - (a >> 1));
    return (high & high_differs) | (low & ~high_differs & (uint64_t{a & 1} - 1));
}

uint64_t packed_local(const uint16_t *counts)
{
    static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "packed counter lane order");
    uint64_t packed;
    std::memcpy(&packed, counts, sizeof(packed));
    return packed;
}

unsigned sum_lanes(uint64_t packed)
{
    // A tile-start prefix has at most 65,472 rows. No partial lane sum
    // can carry into a neighboring 16-bit lane.
    return (packed * 0x0001000100010001ULL) >> 48;
}

unsigned local_first_greater(const uint16_t *counts, Base a)
{
    const uint64_t group_one = packed_local(counts + 4) & (uint64_t{0} - (a < 1));
    const uint64_t group_two = packed_local(counts + 8) & (uint64_t{0} - (a < 2));
    const uint64_t group_three = packed_local(counts + 12) & (uint64_t{0} - (a < 3));
    return sum_lanes(group_one + group_two + group_three);
}

void validate_legacy_checkpoints(LegacyView legacy)
{
    std::array<Row, 4> prefix{};
    for (Row begin = 0; begin < legacy.rows; begin += 64) {
        const auto &tile = legacy.occ[begin >> CP_SHIFT];
        const Row end = std::min(begin + 64, legacy.rows);
        const unsigned width = end - begin;
        uint64_t expected = width == 64 ? UINT64_MAX : high_prefix(width);
        if (contains(begin, end, legacy.sentinel))
            expected &= ~(uint64_t{1} << (63 - (legacy.sentinel & CP_MASK)));
        uint64_t seen = 0;
        for (Base a = 0; a < 4; ++a) {
            const uint64_t plane = tile.one_hot_bwt_str[a];
            if (static_cast<Row>(tile.cp_count[a]) != prefix[a] || (seen & plane))
                throw std::runtime_error("inconsistent legacy FM checkpoints");
            seen |= plane;
            prefix[a] += popcount(plane);
        }
        if (expected != seen)
            throw std::runtime_error("incorrect legacy BWT sentinel or tile padding");
    }
    for (Base a = 0; a < 4; ++a) {
        if (prefix[a] != legacy.first[a + 1] - legacy.first[a])
            throw std::runtime_error("incorrect legacy cumulative counts");
    }
}

} // namespace

Row LegacyView::rank(Row row, Base a) const
{
    // Legacy padded checkpoint is empty at an exactly aligned end.
    if (row == rows)
        return first[a + 1] - first[a];
    const auto &tile = occ[row >> CP_SHIFT];
    return tile.cp_count[a] + popcount(tile.one_hot_bwt_str[a] & high_prefix(row & CP_MASK));
}

Base LegacyView::symbol(Row row) const
{
    if (row == sentinel)
        return 4;
    const auto &tile = occ[row >> CP_SHIFT];
    const unsigned bit = 63 - (row & CP_MASK);
    return ((tile.one_hot_bwt_str[1] >> bit) & 1) +
           ((tile.one_hot_bwt_str[2] >> bit) & 1) * 2 +
           ((tile.one_hot_bwt_str[3] >> bit) & 1) * 3;
}

Row LegacyView::lf(Row row) const
{
    const Base a = symbol(row);
    return a == 4 ? 0 : first[a] + rank(row, a);
}

Row LegacyView::sample(Row row) const
{
    const Row slot = row >> SA_COMPX;
    return (Row{static_cast<uint8_t>(sa_high[slot])} << 32) | sa_low[slot];
}

Row LegacyView::locate(Row row) const
{
    Row offset = 0;
    while (row & legacy_sample_mask) {
        if (row == sentinel)
            return 0;
        row = lf(row);
        ++offset;
    }
    return sample(row) + offset;
}

Interval LegacyView::extend(Interval interval, Base a) const
{
    const Row end = interval.k + interval.size;
    const Row start_rank = rank(interval.k, a);
    Row opposite = interval.l + contains(interval.k, end, sentinel);
    for (Base c = a + 1; c < 4; ++c)
        opposite += rank(end, c) - rank(interval.k, c);
    return {first[a] + start_rank, opposite, rank(end, a) - start_rank};
}

void validate_legacy_metadata(LegacyView legacy)
{
    if (!legacy.rows || legacy.sentinel >= legacy.rows || legacy.first[0] != 1 ||
        legacy.first[4] != legacy.rows ||
        !std::is_sorted(legacy.first.begin(), legacy.first.end()))
        throw std::runtime_error("invalid legacy FM metadata");

    validate_legacy_checkpoints(legacy);
}

TextSamples TextSamples::build(LegacyView legacy, bool force_wide_samples)
{
    validate_legacy_metadata(legacy);
    TextSamples index;
    index.rows_ = legacy.rows;
    index.sentinel_ = legacy.sentinel;
    index.before_sentinel_ = legacy.rows;
    index.legacy_cutoff_ = legacy.rows;
    const Row tile_count = (legacy.rows - 1) / 64 + 1;
    const Row directory_count = (legacy.rows - 1) / (1u << directory_shift) + 1;
    const Row sample_count = (legacy.rows - 1) / 4 + 1;
    const bool wide = needs_wide_samples(legacy.rows) || force_wide_samples;
    const bool relative_ranks = needs_relative_sample_ranks(legacy.rows) || force_wide_samples;
    index.residues_.resize(tile_count);
    index.sample_ranks_.resize(tile_count);
    if (wide)
        index.samples_wide_.resize(sample_count);
    else
        index.samples_.resize(sample_count);
    if (relative_ranks)
        index.sample_directory_.resize(directory_count);

    // Visit true text coordinates in descending order. The legacy samples also
    // identify the exact range affected by the normal locator's zero result.
    Row row = 0;
    for (Row p = legacy.rows; p-- > 0; ) {
        if (row >= legacy.rows || ((p == 0) != (row == legacy.sentinel)))
            throw std::runtime_error("invalid legacy LF cycle");
        if (!(row & legacy_sample_mask)) {
            if (legacy.sample(row) != p)
                throw std::runtime_error("legacy suffix-array sample disagrees with LF cycle");
            index.legacy_cutoff_ = p;
        }
        if (p == 1) {
            index.before_sentinel_ = row;
            index.first_at_one_ = legacy.symbol(row);
        }
        auto &tile = index.residues_[row >> tile_shift];
        const unsigned bit = row & tile_mask;
        tile.low |= (p & 1) << bit;
        tile.high |= ((p >> 1) & 1) << bit;
        row = legacy.lf(row);
    }
    if (row != 0 || index.legacy_cutoff_ == legacy.rows)
        throw std::runtime_error("invalid legacy LF traversal");

    constexpr Row tiles_per_directory = 1u << (directory_shift - tile_shift);
    Row sampled = 0;
    for (Row t = 0; t < tile_count; ++t) {
        if (relative_ranks && t % tiles_per_directory == 0)
            index.sample_directory_[t / tiles_per_directory] = sampled;
        const Row relative = relative_ranks ? sampled - index.sample_directory_[t / tiles_per_directory] : sampled;
        if (relative > UINT32_MAX)
            throw std::runtime_error("sample rank directory overflow");
        index.sample_ranks_[t] = static_cast<uint32_t>(relative);
        const auto &tile = index.residues_[t];
        const Row remaining = legacy.rows - t * 64;
        const uint64_t valid = remaining < 64 ? low_prefix(remaining) : UINT64_MAX;
        sampled += popcount(~(tile.low | tile.high) & valid);
    }
    if (sampled != sample_count)
        throw std::runtime_error("incorrect number of text-coordinate samples");

    // A second LF traversal fills row-order sample slots without a full SA.
    index.bind_owned_samples();
    row = 0;
    for (Row p = legacy.rows; p-- > 0; ) {
        if (!(p & sample_mask)) {
            const Row slot = index.sample_index(row);
            if (wide)
                index.samples_wide_[slot] = p / 4;
            else
                index.samples_[slot] = static_cast<uint32_t>(p / 4);
        }
        row = legacy.lf(row);
    }

    return index;
}

TextSamples TextSamples::build_stride_eight(LegacyView legacy, bool force_wide_samples, SegmentBuild &stats)
{
    using Clock = std::chrono::steady_clock;
    validate_legacy_metadata(legacy);
    if (stats.workers == 0 || stats.workers > 8 || legacy.sample(0) != legacy.rows - 1)
        throw std::runtime_error("invalid worker count or initial legacy suffix sample");

    TextSamples text;
    text.stride_ = 8;
    text.rows_ = legacy.rows;
    text.sentinel_ = legacy.sentinel;
    text.before_sentinel_ = legacy.rows;
    text.legacy_cutoff_ = legacy.rows;
    const Row tiles = (legacy.rows - 1) / 64 + 1;
    const Row max_quotient = (legacy.rows - 1) / 8;
    const bool wide = force_wide_samples || max_quotient > UINT32_MAX;
    const bool relative = force_wide_samples || max_quotient >= UINT32_MAX;
    text.sampled_rows_.resize(tiles);
    text.sample_ranks_.resize(tiles);
    if (relative)
        text.sample_directory_.resize((legacy.rows - 1) / (1u << directory_shift) + 1);
    if (wide)
        text.samples_wide_.resize(max_quotient + 1);
    else
        text.samples_.resize(max_quotient + 1);

    constexpr Row anchor_chunk = 8192;
    const Row anchors = ((legacy.rows - 1) >> SA_COMPX) + 1;
    const size_t chunks = (anchors - 1) / anchor_chunk + 1;
    struct ChunkStats {
        Row rows = 0;
        Row min_anchor = UINT64_MAX;
        Row predecessor = UINT64_MAX;
        Row max_length = 0;
    };
    std::vector<ChunkStats> totals(chunks);
    auto walk_chunk = [&](size_t chunk, auto visit) {
        const Row end = std::min<Row>((chunk + 1) * anchor_chunk, anchors);
        for (Row index = chunk * anchor_chunk; index < end; ++index) {
            const Row anchor = index << SA_COMPX;
            Row row = anchor;
            Row p = legacy.sample(anchor);
            if (p >= legacy.rows)
                throw std::runtime_error("legacy segment anchor is out of range");
            Row length = 0;
            do {
                if (row >= legacy.rows || ((p == 0) != (row == legacy.sentinel)))
                    throw std::runtime_error("legacy segment disagrees with its sentinel");
                visit(anchor, row, p, ++length);
                if (p == 0)
                    break;
                row = legacy.lf(row);
                --p;
                if ((row & legacy_sample_mask) == 0) {
                    if (row >= legacy.rows || legacy.sample(row) != p)
                        throw std::runtime_error("legacy segment disagrees with the next anchor");
                    break;
                }
            } while (true);
        }
    };

    // LF is a permutation after checkpoint validation. Stopping before each
    // next anchor gives disjoint segments, and the visited count detects a
    // cycle with no anchor. Shards share bitmap words during this pass.
    auto started = Clock::now();
    parallel_chunks(chunks, stats.workers, [&](size_t chunk) {
        auto &out = totals[chunk];
        walk_chunk(chunk, [&](Row anchor, Row row, Row p, Row length) {
            ++out.rows;
            if (anchor == row)
                out.min_anchor = std::min(out.min_anchor, p);
            out.max_length = std::max(out.max_length, length);
            if (p == 1) {
                if (out.predecessor != UINT64_MAX)
                    throw std::runtime_error("duplicate predecessor in legacy segments");
                out.predecessor = row;
            }
            if ((p & 7) == 0) {
                const uint64_t bit = uint64_t{1} << (row & tile_mask);
                const auto old = __atomic_fetch_or(&text.sampled_rows_[row >> tile_shift], bit, __ATOMIC_RELAXED);
                if (old & bit)
                    throw std::runtime_error("duplicate row in legacy sampled segments");
            }
        });
    });
    stats.mark_seconds = std::chrono::duration<double>(Clock::now() - started).count();

    started = Clock::now();
    Row visited = 0;
    for (const auto &chunk : totals) {
        visited += chunk.rows;
        stats.max_length = std::max(stats.max_length, chunk.max_length);
        text.legacy_cutoff_ = std::min(text.legacy_cutoff_, chunk.min_anchor);
        if (chunk.predecessor != UINT64_MAX) {
            if (text.before_sentinel_ != legacy.rows)
                throw std::runtime_error("duplicate predecessor across legacy segments");
            text.before_sentinel_ = chunk.predecessor;
            text.first_at_one_ = legacy.symbol(chunk.predecessor);
        }
    }
    if (visited != legacy.rows || text.legacy_cutoff_ == legacy.rows ||
        (legacy.rows > 1 && text.before_sentinel_ == legacy.rows))
        throw std::runtime_error("legacy segments do not cover the index");
    Row sample_slot = 0, base = 0;
    for (Row t = 0; t < tiles; ++t) {
        const Row row = t << tile_shift;
        if (relative && (row & ((1u << directory_shift) - 1)) == 0) {
            base = sample_slot;
            text.sample_directory_[row >> directory_shift] = base;
        }
        if (sample_slot - base > UINT32_MAX)
            throw std::runtime_error("stride-eight sample directory overflow");
        text.sample_ranks_[t] = sample_slot - base;
        sample_slot += popcount(text.sampled_rows_[t]);
    }
    if (sample_slot != max_quotient + 1)
        throw std::runtime_error("legacy segments produced an incorrect membership count");
    text.bind_owned_samples();
    stats.pack_seconds = std::chrono::duration<double>(Clock::now() - started).count();

    started = Clock::now();
    parallel_chunks(chunks, stats.workers, [&](size_t chunk) {
        walk_chunk(chunk, [&](Row, Row row, Row p, Row) {
            if ((p & 7) == 0) {
                const Row slot = text.slot_eight(row);
                if (wide)
                    text.samples_wide_[slot] = p / 8;
                else
                    text.samples_[slot] = static_cast<uint32_t>(p / 8);
            }
        });
    });
    stats.fill_seconds = std::chrono::duration<double>(Clock::now() - started).count();
    return text;
}

Index Index::build(LegacyView legacy, bool force_wide_samples)
{
    Index index;
    static_cast<TextSamples &>(index) = TextSamples::build(legacy, force_wide_samples);
    index.first_ = legacy.first;
    const Row tile_count = (legacy.rows - 1) / 64 + 1;
    const Row directory_count = (legacy.rows - 1) / (1u << directory_shift) + 1;
    index.tiles_.resize(tile_count);
    index.directory_.resize(directory_count);
    constexpr Row tiles_per_directory = 1u << (directory_shift - tile_shift);
    std::array<Row, 16> totals{};
    std::array<Row, 4> next = {legacy.first[0], legacy.first[1], legacy.first[2], legacy.first[3]};
    for (Row t = 0; t < tile_count; ++t) {
        auto &tile = index.tiles_[t];
        const Row d = t / tiles_per_directory;
        if (t % tiles_per_directory == 0)
            index.directory_[d] = summarize(totals);
        for (unsigned code = 0; code < 16; ++code) {
            const Row relative = totals[code] - index.directory_[d].pair[code];
            if (relative > UINT16_MAX)
                throw std::runtime_error("pair checkpoint overflow");
            tile.local[code] = static_cast<uint16_t>(relative);
        }
        const unsigned count = std::min<Row>(64, legacy.rows - 64 * t);
        for (unsigned b = 0; b < count; ++b) {
            const Row here = 64 * t + b;
            unsigned code = 0;
            if (here != legacy.sentinel) {
                const Base first = legacy.symbol(here);
                const Row target = next[first]++;
                if (target >= legacy.first[first + 1])
                    throw std::runtime_error("legacy BWT symbol count disagrees with header");
                if (target != legacy.sentinel)
                    code = first * 4 + legacy.symbol(target);
                else if (here != index.before_sentinel_)
                    throw std::runtime_error("incorrect predecessor of legacy sentinel");
            }
            ++totals[code];
            for (unsigned i = 0; i < 4; ++i)
                tile.planes[i] |= uint64_t{(code >> i) & 1} << b;
        }
    }
    if (!std::equal(next.begin(), next.end(), legacy.first.begin() + 1))
        throw std::runtime_error("legacy BWT symbol count disagrees with header");
    index.end_ = summarize(totals);
    for (Base a = 0; a < 4; ++a)
        for (Base b = 0; b < 4; ++b)
            index.pair_start_[a * 4 + b] = legacy.first[b] + legacy.rank(legacy.first[a], b);
    return index;
}

Index::RankDirectory Index::summarize(const std::array<Row, 16> &pairs)
{
    RankDirectory dir{};
    dir.pair = pairs;
    Row grand_total = 0;
    for (Base a = 4; a-- > 0; ) {
        Row group_total = 0;
        for (Base b = 4; b-- > 0; ) {
            dir.pair_greater[a * 4 + b] = group_total;
            group_total += pairs[a * 4 + b];
        }
        dir.first[a] = group_total;
        dir.first_greater[a] = grand_total;
        grand_total += group_total;
    }
    return dir;
}

size_t Index::rank_bytes() const
{
    return tiles_.size() * sizeof(Tile) + directory_.size() * sizeof(RankDirectory);
}

void TextSamples::bind_owned_samples()
{
    wide_ = !samples_wide_.empty();
    sections_ = {{
        stride_ == 8 ? SectionView{reinterpret_cast<const uint8_t *>(sampled_rows_.data()),
                                  sampled_rows_.size() * sizeof(uint64_t)}
                     : SectionView{reinterpret_cast<const uint8_t *>(residues_.data()),
                                  residues_.size() * sizeof(ResidueTile)},
        {reinterpret_cast<const uint8_t *>(sample_ranks_.data()), sample_ranks_.size() * sizeof(uint32_t)},
        {reinterpret_cast<const uint8_t *>(sample_directory_.data()), sample_directory_.size() * sizeof(Row)},
        wide_ ? SectionView{reinterpret_cast<const uint8_t *>(samples_wide_.data()), samples_wide_.size() * sizeof(Row)}
              : SectionView{reinterpret_cast<const uint8_t *>(samples_.data()), samples_.size() * sizeof(uint32_t)}
    }};
}

size_t TextSamples::locate_bytes() const
{
    return sections_[0].bytes + sections_[1].bytes + sections_[2].bytes + sections_[3].bytes;
}

Index::Endpoint Index::endpoint(Row row, Base a, Base b, bool two) const
{
    const unsigned code = a * 4 + b;
    Endpoint rank{};
    if (row == rows_) {
        rank = {end_.first[a], end_.first_greater[a], end_.pair[code], end_.pair_greater[code]};
    } else {
        const auto &tile = tiles_[row >> tile_shift];
        const auto &dir = directory_[row >> directory_shift];
        const uint64_t prefix = low_prefix(row & tile_mask);
        const uint64_t first_bits = equal_bits(tile.planes[2], tile.planes[3], a) & prefix;
        const uint64_t same_first = packed_local(tile.local.data() + a * 4);
        rank.first = dir.first[a] + sum_lanes(same_first) + popcount(first_bits);
        rank.first_greater = dir.first_greater[a] + local_first_greater(tile.local.data(), a) +
                             popcount(greater_bits(tile.planes[2], tile.planes[3], a) & prefix);
        if (two) {
            rank.pair = dir.pair[code] + tile.local[code] +
                        popcount(first_bits & equal_bits(tile.planes[0], tile.planes[1], b));
            rank.pair_greater = dir.pair_greater[code] + sum_lanes((same_first >> (16 * b)) >> 16) +
                               popcount(first_bits & greater_bits(tile.planes[0], tile.planes[1], b));
        }
    }
    const unsigned missing_second = before_sentinel_ < row;
    const unsigned exceptions = (sentinel_ < row) + missing_second;
    rank.first += (a == first_at_one_) * missing_second;
    rank.first -= (a == 0) * exceptions;
    rank.first_greater += (first_at_one_ > a) * missing_second;
    rank.pair -= (two && code == 0) * exceptions;
    return rank;
}

Row Index::rank(Row row, Base a) const
{
    return endpoint(row, a, 0, false).first;
}

Row Index::pair_rank(Row row, Base a, Base b) const
{
    const unsigned code = a * 4 + b;
    Row count;
    if (row == rows_) {
        count = end_.pair[code];
    } else {
        const auto &tile = tiles_[row >> tile_shift];
        const auto &dir = directory_[row >> directory_shift];
        const uint64_t equal = equal_bits(tile.planes[2], tile.planes[3], a) &
                               equal_bits(tile.planes[0], tile.planes[1], b);
        count = dir.pair[code] + tile.local[code] + popcount(equal & low_prefix(row & tile_mask));
    }
    return count - (code == 0) * ((sentinel_ < row) + (before_sentinel_ < row));
}

Interval Index::extend(Interval interval, Base a) const
{
    const Row end = interval.k + interval.size;
    const auto lo = endpoint(interval.k, a, 0, false);
    const auto hi = endpoint(end, a, 0, false);
    return {first_[a] + lo.first,
            interval.l + contains(interval.k, end, sentinel_) + hi.first_greater - lo.first_greater,
            hi.first - lo.first};
}

Extension Index::extend_two(Interval interval, Base a, Base b) const
{
    const Row end = interval.k + interval.size;
    const auto lo = endpoint(interval.k, a, b, true);
    const auto hi = endpoint(end, a, b, true);
    const Interval one{first_[a] + lo.first,
                       interval.l + contains(interval.k, end, sentinel_) + hi.first_greater - lo.first_greater,
                       hi.first - lo.first};
    return {one, {pair_start(a, b) + lo.pair,
                  one.l + (a == first_at_one_ && contains(interval.k, end, before_sentinel_)) +
                      hi.pair_greater - lo.pair_greater,
                  hi.pair - lo.pair}};
}

Extension Index::extend_two_forward(Interval interval, Base a, Base b) const
{
    auto ext = extend_two({interval.l, interval.k, interval.size}, 3 - a, 3 - b);
    std::swap(ext.first.k, ext.first.l);
    std::swap(ext.second.k, ext.second.l);
    return ext;
}

Base Index::symbol(Row row) const
{
    if (row == sentinel_)
        return 4;
    if (row == before_sentinel_)
        return first_at_one_;
    const auto &tile = tiles_[row >> tile_shift];
    const unsigned b = row & tile_mask;
    return ((tile.planes[2] >> b) & 1) | (((tile.planes[3] >> b) & 1) << 1);
}

unsigned TextSamples::residue(Row row) const
{
    const auto tile = sections_[0].load<ResidueTile>(row >> tile_shift);
    const unsigned b = row & tile_mask;
    return ((tile.low >> b) & 1) | (((tile.high >> b) & 1) << 1);
}

Row TextSamples::sample_index(Row row) const
{
    const auto tile = sections_[0].load<ResidueTile>(row >> tile_shift);
    Row start = sections_[1].load<uint32_t>(row >> tile_shift);
    if (sections_[2].bytes)
        start += sections_[2].load<Row>(row >> directory_shift);
    return start + popcount(~(tile.low | tile.high) & low_prefix(row & tile_mask));
}

Row Index::lf(Row row) const
{
    assert(row != sentinel_);
    if (row == before_sentinel_)
        return sentinel_;
    const auto &tile = tiles_[row >> tile_shift];
    const Base a = symbol(row);
    const uint64_t matches = equal_bits(tile.planes[2], tile.planes[3], a);
    const Row first = directory_[row >> directory_shift].first[a] +
                      sum_lanes(packed_local(tile.local.data() + a * 4)) +
                      popcount(matches & low_prefix(row & tile_mask));
    const unsigned missing_second = before_sentinel_ < row;
    return first_[a] + first + (a == first_at_one_) * missing_second -
           (a == 0) * ((sentinel_ < row) + missing_second);
}

Row Index::lf_two(Row row) const
{
    assert(row != sentinel_ && row != before_sentinel_);
    const auto &planes = tiles_[row >> tile_shift].planes;
    const unsigned bit = row & tile_mask;
    const Base a = ((planes[2] >> bit) & 1) | (((planes[3] >> bit) & 1) << 1);
    const Base b = ((planes[0] >> bit) & 1) | (((planes[1] >> bit) & 1) << 1);
    return pair_start(a, b) + pair_rank(row, a, b);
}

Row TextSamples::quotient(Row slot) const
{
    const auto limit = sections_[3].bytes / (wide_samples() ? sizeof(Row) : sizeof(uint32_t));
    if (slot >= limit)
        throw std::runtime_error("text sample slot out of bounds");
    return wide_samples() ? sections_[3].load<Row>(slot) : sections_[3].load<uint32_t>(slot);
}

Row TextSamples::sample_position(Row row, unsigned delta) const
{
    return quotient(sample_index(row)) * 4 + delta;
}

Row TextSamples::true_position(LegacyView legacy, Row row) const
{
    if (stride_ == 8) {
        unsigned delta = 0;
        while (!sampled_eight(row)) {
            if (delta == 7)
                throw std::runtime_error("stride-eight walk missed its sample");
            ++delta;
            row = legacy.lf(row);
        }
        return quotient(slot_eight(row)) * 8 + delta;
    }
    const unsigned delta = residue(row);
    for (unsigned step = 0; step < delta; ++step)
        row = legacy.lf(row);
    return sample_position(row, delta);
}

Row TextSamples::locate(LegacyView legacy, Row row) const
{
    const Row p = true_position(legacy, row);
    return p < legacy_cutoff_ ? 0 : p;
}

Row Index::true_position(Row row) const
{
    const unsigned delta = residue(row);
    if (delta & 2)
        row = lf_two(row);
    if (delta & 1)
        row = lf(row);
    return sample_position(row, delta);
}

Row Index::locate(Row row) const
{
    const Row p = true_position(row);
    return p < legacy_cutoff_ ? 0 : p;
}

Row Index::locate_single_lf(Row row) const
{
    const unsigned delta = residue(row);
    for (unsigned step = 0; step < delta; ++step)
        row = lf(row);
    const Row p = sample_position(row, delta);
    return p < legacy_cutoff_ ? 0 : p;
}


TextSamples TextSamples::stride_eight_ablation(bool force_wide_samples) const
{
    if (stride_ != 4)
        throw std::runtime_error("stride-eight derivation requires stride-four samples");
    TextSamples eight;
    eight.stride_ = 8;
    eight.rows_ = rows_;
    eight.sentinel_ = sentinel_;
    eight.before_sentinel_ = before_sentinel_;
    eight.legacy_cutoff_ = legacy_cutoff_;
    eight.first_at_one_ = first_at_one_;
    const Row max_quotient = (rows_ - 1) / 8;
    const bool wide = max_quotient > UINT32_MAX || force_wide_samples;
    const bool relative = max_quotient >= UINT32_MAX || force_wide_samples;
    const Row tiles = (rows_ - 1) / 64 + 1;
    eight.sampled_rows_.resize(tiles);
    eight.sample_ranks_.resize(tiles);
    if (relative)
        eight.sample_directory_.resize((rows_ - 1) / (1u << directory_shift) + 1);
    if (wide)
        eight.samples_wide_.reserve(max_quotient + 1);
    else
        eight.samples_.reserve(max_quotient + 1);

    Row input_slot = 0, output_slot = 0, base = 0;
    for (Row i = 0; i < tiles; ++i) {
        const Row row = i << tile_shift;
        if (relative && (row & ((1u << directory_shift) - 1)) == 0) {
            base = output_slot;
            eight.sample_directory_[row >> directory_shift] = base;
        }
        eight.sample_ranks_[i] = output_slot - base;
        const auto tile = sections_[0].load<ResidueTile>(i);
        uint64_t zero = ~(tile.low | tile.high);
        if (rows_ - row < 64)
            zero &= low_prefix(rows_ - row);
        while (zero) {
            const uint64_t bit = zero & (uint64_t{0} - zero);
            const Row q = quotient(input_slot++);
            if (!(q & 1)) {
                eight.sampled_rows_[i] |= bit;
                if (wide)
                    eight.samples_wide_.push_back(q / 2);
                else
                    eight.samples_.push_back(static_cast<uint32_t>(q / 2));
                ++output_slot;
            }
            zero ^= bit;
        }
    }
    if (output_slot != max_quotient + 1)
        throw std::runtime_error("stride-eight membership count disagrees with sample quotients");
    eight.bind_owned_samples();
    return eight;
}

bool TextSamples::sampled_eight(Row row) const
{
    return (sections_[0].load<uint64_t>(row >> tile_shift) >> (row & tile_mask)) & 1;
}

Row TextSamples::slot_eight(Row row) const
{
    Row base = sections_[1].load<uint32_t>(row >> tile_shift);
    if (sections_[2].bytes)
        base += sections_[2].load<Row>(row >> directory_shift);
    return base + popcount(sections_[0].load<uint64_t>(row >> tile_shift) & low_prefix(row & tile_mask));
}

#ifdef BWAOPT_REPEAT_PREFIX
void TextSamples::start_true_position(const LegacyView &legacy,
                                     repeat_prefix::TruePositionWalk &walk) const
{
    using Stage = repeat_prefix::TruePositionWalk::Stage;
    walk.stage = stride_ == 8 ? Stage::Walk : Stage::Start;
    if (stride_ == 8)
        __builtin_prefetch(sections_[0].address<uint64_t>(walk.row >> tile_shift));
    else
        __builtin_prefetch(sections_[0].address<ResidueTile>(walk.row >> tile_shift));
    __builtin_prefetch(&legacy.occ[walk.row >> CP_SHIFT]);
}

repeat_prefix::LocateResult TextSamples::step_true_position(const LegacyView &legacy,
    repeat_prefix::TruePositionWalk &walk, Row &position) const
{
    using Stage = repeat_prefix::TruePositionWalk::Stage;
    using Result = repeat_prefix::LocateResult;
    if (walk.stage == Stage::Start) {
        walk.remaining = residue(walk.row);
        walk.stage = Stage::Walk;
    }
    if (walk.stage == Stage::Walk) {
        if (walk.row == sentinel_) {
            position = walk.distance;
            return Result::Found;
        }
        const bool sampled = stride_ == 8 ? sampled_eight(walk.row) : walk.remaining == 0;
        if (sampled) {
            __builtin_prefetch(sections_[1].address<uint32_t>(walk.row >> tile_shift));
            if (sections_[2].bytes)
                __builtin_prefetch(sections_[2].address<Row>(walk.row >> directory_shift));
            walk.stage = Stage::Rank;
        } else {
            if (walk.distance == stride_ - 1) return Result::Invalid;
            walk.row = legacy.lf(walk.row);
            if (walk.row >= rows_) return Result::Invalid;
            ++walk.distance;
            if (stride_ == 8)
                __builtin_prefetch(sections_[0].address<uint64_t>(walk.row >> tile_shift));
            else
                --walk.remaining;
            __builtin_prefetch(&legacy.occ[walk.row >> CP_SHIFT]);
        }
        return Result::Pending;
    }
    if (walk.stage == Stage::Rank) {
        if (stride_ == 4 && residue(walk.row) != 0) return Result::Invalid;
        walk.row = stride_ == 8 ? slot_eight(walk.row) : sample_index(walk.row);
        const auto sample_size = wide_ ? sizeof(Row) : sizeof(uint32_t);
        if (walk.row >= sections_[3].bytes / sample_size) return Result::Invalid;
        __builtin_prefetch(sections_[3].data + walk.row * sample_size);
        walk.stage = Stage::Sample;
        return Result::Pending;
    }
    const Row q = quotient(walk.row);
    if (q >= rows_) return Result::Invalid;
    position = q * stride_ + walk.distance;
    return position < rows_ ? Result::Found : Result::Invalid;
}
#endif

void TextSamples::locate_grouped_eight(LegacyView legacy, const int64_t *rows, const int64_t *slots,
                                       size_t count, int64_t *output) const
{
    constexpr size_t depth = 20;
    enum class Stage : uint8_t { Walk, Rank, Payload, Done };
    struct Lane {
        Row row;
        size_t output_slot;
        unsigned delta;
        Stage stage;
    };
    std::array<Lane, depth> lanes;
    size_t issued = 0, finished = 0;
    const size_t active = std::min(depth, count);
    const bool wide = wide_samples();
    auto prefetch_walk = [&](Row row) {
        __builtin_prefetch(sections_[0].address<uint64_t>(row >> tile_shift));
        __builtin_prefetch(&legacy.occ[row >> CP_SHIFT]);
    };
    auto issue = [&](Lane &lane) {
        if (issued == count) {
            lane.stage = Stage::Done;
            return;
        }
        lane = {static_cast<Row>(rows[issued]), static_cast<size_t>(slots[issued]), 0, Stage::Walk};
        ++issued;
        prefetch_walk(lane.row);
    };
    for (size_t i = 0; i < active; ++i)
        issue(lanes[i]);
    while (finished < count) {
        for (size_t i = 0; i < active; ++i) {
            auto &lane = lanes[i];
            switch (lane.stage) {
            case Stage::Walk:
                if (sampled_eight(lane.row)) {
                    __builtin_prefetch(sections_[1].address<uint32_t>(lane.row >> tile_shift));
                    if (sections_[2].bytes)
                        __builtin_prefetch(sections_[2].address<Row>(lane.row >> directory_shift));
                    lane.stage = Stage::Rank;
                } else {
                    if (lane.delta == 7)
                        throw std::runtime_error("stride-eight walk missed its sample");
                    ++lane.delta;
                    lane.row = legacy.lf(lane.row);
                    prefetch_walk(lane.row);
                }
                break;
            case Stage::Rank:
                lane.row = slot_eight(lane.row);
                if (wide)
                    __builtin_prefetch(sections_[3].address<Row>(lane.row));
                else
                    __builtin_prefetch(sections_[3].address<uint32_t>(lane.row));
                lane.stage = Stage::Payload;
                break;
            case Stage::Payload: {
                const Row p = quotient(lane.row) * 8 + lane.delta;
                output[lane.output_slot] = p < legacy_cutoff_ ? 0 : p;
                ++finished;
                issue(lane);
                break;
            }
            case Stage::Done:
                break;
            }
        }
    }
}

template<unsigned tile_shift, unsigned directory_shift, class Sections, class LoadQuotient>
static void locate_grouped_eight_eager(LegacyView legacy, const int64_t *rows, const int64_t *slots,
                                      size_t count, int64_t *output, const Sections &sections_,
                                      Row cutoff, bool wide, LoadQuotient load_quotient)
{
    constexpr size_t depth = 20;
    enum class Stage : uint8_t { Walk, Payload, Done };
    struct Lane {
        Row row;
        size_t output_slot;
        unsigned delta;
        Stage stage;
    };
    std::array<Lane, depth> lanes;
    size_t issued = 0, finished = 0;
    const size_t active = std::min(depth, count);
    auto prefetch_walk = [&](Row row) {
        __builtin_prefetch(sections_[0].template address<uint64_t>(row >> tile_shift));
        __builtin_prefetch(&legacy.occ[row >> CP_SHIFT]);
        __builtin_prefetch(sections_[1].template address<uint32_t>(row >> tile_shift));
    };
    auto issue = [&](Lane &lane) {
        if (issued == count) {
            lane.stage = Stage::Done;
            return;
        }
        lane = {static_cast<Row>(rows[issued]), static_cast<size_t>(slots[issued]), 0, Stage::Walk};
        ++issued;
        prefetch_walk(lane.row);
    };
    for (size_t i = 0; i < active; ++i)
        issue(lanes[i]);
    while (finished < count) {
        for (size_t i = 0; i < active; ++i) {
            auto &lane = lanes[i];
            switch (lane.stage) {
            case Stage::Walk: {
                const Row row = lane.row, tile = row >> tile_shift;
                const unsigned bit = row & tile_mask;
                const uint64_t mask = sections_[0].template load<uint64_t>(tile);
                if ((mask >> bit) & 1) {
                    Row base = sections_[1].template load<uint32_t>(tile);
                    if (sections_[2].bytes)
                        base += sections_[2].template load<Row>(row >> directory_shift);
                    lane.row = base + popcount(mask & low_prefix(bit));
                    if (wide)
                        __builtin_prefetch(sections_[3].template address<Row>(lane.row));
                    else
                        __builtin_prefetch(sections_[3].template address<uint32_t>(lane.row));
                    lane.stage = Stage::Payload;
                } else {
                    if (lane.delta == 7)
                        throw std::runtime_error("stride-eight walk missed its sample");
                    ++lane.delta;
                    lane.row = legacy.lf(lane.row);
                    prefetch_walk(lane.row);
                }
                break;
            }
            case Stage::Payload: {
                const Row p = load_quotient(lane.row) * 8 + lane.delta;
                output[lane.output_slot] = p < cutoff ? 0 : p;
                ++finished;
                issue(lane);
                break;
            }
            case Stage::Done:
                break;
            }
        }
    }
}

void TextSamples::locate_grouped(LegacyView legacy, const int64_t *rows, const int64_t *slots,
                                 size_t count, int64_t *output) const
{
    if (stride_ == 8) {
        static const bool eager_rank = [] {
            return env_default_on("BWAOPT_TEXT_SA_INLINE_RANK");
        }();
        if (eager_rank) {
            locate_grouped_eight_eager<tile_shift, directory_shift>(
                legacy, rows, slots, count, output, sections_, legacy_cutoff_, wide_samples(),
                [this](Row slot) { return quotient(slot); });
        } else {
            locate_grouped_eight(legacy, rows, slots, count, output);
        }
        return;
    }
    constexpr size_t depth = 20;
    enum class Stage : uint8_t { Start, Walk, Rank, Payload, Done };
    struct Lane {
        Row row;
        size_t output_slot;
        unsigned delta, left;
        Stage stage;
    };
    std::array<Lane, depth> lanes;
    size_t issued = 0, finished = 0;
    const size_t active = std::min(depth, count);
    auto prefetch_rank = [&](Row row) {
        __builtin_prefetch(sections_[0].address<ResidueTile>(row >> tile_shift));
        __builtin_prefetch(sections_[1].address<uint32_t>(row >> tile_shift));
        if (sections_[2].bytes)
            __builtin_prefetch(sections_[2].address<Row>(row >> directory_shift));
    };
    auto issue = [&](Lane &lane) {
        if (issued == count) {
            lane.stage = Stage::Done;
            return;
        }
        lane.row = rows[issued];
        lane.output_slot = slots[issued++];
        lane.stage = Stage::Start;
        prefetch_rank(lane.row);
        __builtin_prefetch(&legacy.occ[lane.row >> CP_SHIFT]);
    };
    auto prepare_payload = [&](Lane &lane) {
        lane.row = sample_index(lane.row);
        if (wide_samples()) {
            if (lane.row < sections_[3].bytes / sizeof(Row))
                __builtin_prefetch(sections_[3].address<Row>(lane.row));
        } else if (lane.row < sections_[3].bytes / sizeof(uint32_t)) {
            __builtin_prefetch(sections_[3].address<uint32_t>(lane.row));
        }
        lane.stage = Stage::Payload;
    };
    auto walk = [&](Lane &lane) {
        lane.row = legacy.lf(lane.row);
        if (--lane.left) {
            __builtin_prefetch(&legacy.occ[lane.row >> CP_SHIFT]);
            lane.stage = Stage::Walk;
        } else {
            prefetch_rank(lane.row);
            lane.stage = Stage::Rank;
        }
    };

    for (size_t i = 0; i < active; ++i)
        issue(lanes[i]);
    while (finished < count) {
        for (size_t i = 0; i < active; ++i) {
            auto &lane = lanes[i];
            switch (lane.stage) {
            case Stage::Start:
                lane.delta = residue(lane.row);
                lane.left = lane.delta;
                if (lane.left)
                    walk(lane);
                else
                    prepare_payload(lane);
                break;
            case Stage::Walk:
                walk(lane);
                break;
            case Stage::Rank:
                prepare_payload(lane);
                break;
            case Stage::Payload: {
                const Row p = quotient(lane.row) * 4 + lane.delta;
                output[lane.output_slot] = p < legacy_cutoff_ ? 0 : p;
                ++finished;
                issue(lane);
                break;
            }
            case Stage::Done:
                break;
            }
        }
    }
}

} // namespace paired_fm
