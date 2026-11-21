/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019  Intel Corporation, Heng Li.

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

Authors: Sanchit Misra <sanchit.misra@intel.com>; Vasimuddin Md <vasimuddin.md@intel.com>;
*****************************************************************************************/

// Pair-rank implementation derived from paired_fm_index.cpp in this repository.
#include "full_fm_index.h"

#include <algorithm>
#include <cerrno>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

namespace paired_fm {
namespace {

constexpr unsigned tile_mask = 63;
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

static void validate_legacy(LegacyView legacy)
{
    if (!legacy.rows || legacy.sentinel >= legacy.rows || legacy.first[0] != 1 ||
        legacy.first[4] != legacy.rows ||
        !std::is_sorted(legacy.first.begin(), legacy.first.end()))
        throw std::runtime_error("invalid legacy FM metadata");

    validate_legacy_checkpoints(legacy);
}

namespace {
constexpr Row entry_mask = (Row{1} << 40) - 1;
void require(bool condition, const char *message)
{
    if (!condition) throw std::runtime_error(message);
}
size_t packed_bytes(Row rows, unsigned width)
{
    require(rows && width && width <= 57 && rows <= (UINT64_MAX - 7) / width,
            "invalid full-index packed geometry");
    const uint64_t bytes = (rows * width + 7) / 8;
    require(bytes <= SIZE_MAX - 7, "full-index packed array exceeds address space");
    return static_cast<size_t>(bytes) + 7;
}
}

FullIndex FullIndex::build(LegacyView legacy, unsigned seed_k)
{
    static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "full-index byte order");
    require(legacy.occ && legacy.sa_low && legacy.sa_high && legacy.rows <= entry_mask &&
            seed_k >= 1 && seed_k <= 14, "invalid full-index build parameters");
    validate_legacy(legacy);
    FullIndex index;
    index.rows_ = legacy.rows;
    index.sentinel_ = legacy.sentinel;
    index.before_sentinel_ = legacy.rows;
    index.legacy_cutoff_ = legacy.rows;
    index.bit_width_ = full_index_detail::packed_width(legacy.rows);
    index.positions_.resize(packed_bytes(legacy.rows, index.bit_width_), 0);
    // Every true coordinate is visited exactly once. No temporary uint64 SA
    // or ISA is needed, and sampled-row legacy behavior remains a projection.
    Row row = 0;
    for (Row p = legacy.rows; p-- > 0;) {
        require(row < legacy.rows && ((p == 0) == (row == legacy.sentinel)),
                "invalid full-index legacy LF cycle");
        if (!(row & legacy_sample_mask)) {
            require(legacy.sample(row) == p, "legacy sample disagrees with full SA");
            index.legacy_cutoff_ = p;
        }
        if (p == 1) {
            index.before_sentinel_ = row;
            index.first_at_one_ = legacy.symbol(row);
        }
        full_index_detail::packed_store(index.positions_.data(), row, index.bit_width_, p);
        row = legacy.lf(row);
    }
    require(row == 0 && index.legacy_cutoff_ != legacy.rows, "incomplete full-index LF cycle");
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
    index.build_seed_table(seed_k);
    return index;
}

FullIndex::RankDirectory FullIndex::summarize(const std::array<Row, 16> &pairs)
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

size_t FullIndex::rank_bytes() const
{
    return tiles_.size() * sizeof(Tile) + directory_.size() * sizeof(RankDirectory);
}

FullIndex::Endpoint FullIndex::endpoint(Row row, Base a, Base b, bool two) const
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

Row FullIndex::rank(Row row, Base a) const
{
    return endpoint(row, a, 0, false).first;
}

Row FullIndex::pair_rank(Row row, Base a, Base b) const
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

Interval FullIndex::extend(Interval interval, Base a) const
{
    const Row end = interval.k + interval.size;
    const auto lo = endpoint(interval.k, a, 0, false);
    const auto hi = endpoint(end, a, 0, false);
    return {first_[a] + lo.first,
            interval.l + contains(interval.k, end, sentinel_) + hi.first_greater - lo.first_greater,
            hi.first - lo.first};
}

Extension FullIndex::extend_two(Interval interval, Base a, Base b) const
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

Extension FullIndex::extend_two_forward(Interval interval, Base a, Base b) const
{
    auto ext = extend_two({interval.l, interval.k, interval.size}, 3 - a, 3 - b);
    std::swap(ext.first.k, ext.first.l);
    std::swap(ext.second.k, ext.second.l);
    return ext;
}

Base FullIndex::symbol(Row row) const
{
    if (row == sentinel_)
        return 4;
    if (row == before_sentinel_)
        return first_at_one_;
    const auto &tile = tiles_[row >> tile_shift];
    const unsigned b = row & tile_mask;
    return ((tile.planes[2] >> b) & 1) | (((tile.planes[3] >> b) & 1) << 1);
}

void FullIndex::prefetch(Row row) const
{
    __builtin_prefetch(positions_.data() + ((row * bit_width_) >> 3));
}

void FullIndex::prefetch_rank(Row row) const
{
    // N is a valid rank endpoint and uses the small terminal directory.
    if (row < rows_) {
        __builtin_prefetch(&tiles_[row >> tile_shift]);
        __builtin_prefetch(&directory_[row >> directory_shift]);
    }
}

size_t FullIndex::seed_table_bytes() const
{
    return seed_table_.size() * sizeof(SeedEntry);
}

Interval FullIndex::seed_interval(uint32_t code) const
{
    const SeedEntry &entry = seed_table_[code];
    return {entry.start_low_width & entry_mask, entry.opposite_high_width & entry_mask,
            (entry.start_low_width >> 40) | ((entry.opposite_high_width >> 40) << 24)};
}

void FullIndex::prefetch_seed(uint32_t code) const
{
    __builtin_prefetch(seed_table_.data() + code);
}

void FullIndex::build_seed_table(unsigned k)
{
    seed_k_ = k;
    seed_table_.resize(size_t{1} << (2 * k));
    const auto fill = [&](auto &self, unsigned depth, uint32_t code, Interval interval) -> void {
        if (depth == k) {
            seed_table_[code] = {interval.k | ((interval.size & 0xffffff) << 40),
                                 interval.l | ((interval.size >> 24) << 40)};
            return;
        }
        // Preserve the stock forward-extension order, including all empty
        // children: their insertion coordinates are not canonicalized away.
        const Row lo = interval.l, hi = interval.l + interval.size;
        Row start = interval.k + contains(lo, hi, sentinel_);
        for (Base a = 0; a < 4; ++a) {
            const Base opposite = 3 - a;
            const Row before = rank(lo, opposite), after = rank(hi, opposite);
            self(self, depth + 1, code * 4 + a,
                 Interval{start, first_[opposite] + before, after - before});
            start += after - before;
        }
    };
    for (Base a = 0; a < 4; ++a) {
        const Row size = first_[a + 1] - first_[a];
        require(size == first_[4 - a] - first_[3 - a],
                "full-index prefix table requires a double-stranded reference");
        fill(fill, 1, a, Interval{first_[a], first_[3 - a], size});
    }
}

void FullIndex::validate() const
{
    std::array<Row, 16> counts{};
    RankDirectory block{};
    for (Row t = 0; t < tiles_.size(); ++t) {
        const Row begin = t << tile_shift;
        const unsigned count = static_cast<unsigned>(std::min<Row>(64, rows_ - begin));
        const uint64_t used = count == 64 ? UINT64_MAX : low_prefix(count);
        const auto &tile = tiles_[t];
        for (uint64_t plane : tile.planes)
            require(!(plane & ~used), "invalid full-index rank padding");
        if (begin % (Row{1} << directory_shift) == 0) {
            block = summarize(counts);
            const auto &disk = directory_[begin >> directory_shift];
            require(disk.pair == block.pair && disk.pair_greater == block.pair_greater &&
                    disk.first == block.first && disk.first_greater == block.first_greater,
                    "invalid full-index rank directory");
        }
        for (Base a = 0; a < 4; ++a) {
            for (Base b = 0; b < 4; ++b) {
                const unsigned code = a * 4 + b;
                require(tile.local[code] == counts[code] - block.pair[code],
                        "invalid full-index relative rank");
                counts[code] += popcount(used & equal_bits(tile.planes[2], tile.planes[3], a) &
                                        equal_bits(tile.planes[0], tile.planes[1], b));
            }
        }
    }
    require(counts == end_.pair, "incorrect full-index terminal rank");
    for (Row row : {sentinel_, before_sentinel_}) {
        if (row < rows_)
            for (uint64_t plane : tiles_[row >> tile_shift].planes)
                require(!((plane >> (row & tile_mask)) & 1), "invalid full-index sentinel code");
    }
    for (Base a = 0; a < 4; ++a) {
        require(rank(rows_, a) == first_[a + 1] - first_[a], "incorrect full-index base total");
        require(first_[a + 1] - first_[a] == first_[4 - a] - first_[3 - a],
                "full-index reference is not double-stranded");
        for (Base b = 0; b < 4; ++b)
            require(pair_start(a, b) == first_[b] + rank(first_[a], b), "incorrect full-index pair start");
    }
    // The builder checks the complete LF cycle against legacy samples. At
    // load time CRCs bind the payload; a sequential range/metadata pass avoids
    // repeating a genome-length dependent LF walk before every mapping run.
    Row cutoff = rows_;
    for (Row row = 0; row < rows_; ++row) {
        const Row value = true_position(row);
        require(value < rows_, "full-index coordinate exceeds reference");
        require((value == 0) == (row == sentinel_) &&
                (value != 1 || row == before_sentinel_), "incorrect full-index sentinel coordinate");
        if (!(row & legacy_sample_mask)) cutoff = std::min(cutoff, value);
    }
    require(true_position(0) == rows_ - 1 && cutoff == legacy_cutoff_ &&
            (rows_ == 1 || true_position(before_sentinel_) == 1), "incorrect full-index legacy projection");
    const size_t data_bytes = positions_.size() - 7;
    const unsigned used_bits = (rows_ * bit_width_) & 7;
    require(!used_bits || !(positions_[data_bytes - 1] >> used_bits), "invalid full-index packed padding");
    for (size_t i = data_bytes; i < positions_.size(); ++i)
        require(positions_[i] == 0, "invalid full-index read padding");
    for (size_t code = 0; code < seed_table_.size(); ++code) {
        const Interval interval = seed_interval(static_cast<uint32_t>(code));
        require(interval.k <= rows_ && interval.l <= rows_ && interval.size <= rows_ - interval.k &&
                interval.size <= rows_ - interval.l, "invalid full-index seed interval");
    }
}

namespace {
constexpr uint32_t disk_version = 1, disk_endian = 0x01020304;
constexpr uint64_t disk_alignment = 64;
constexpr std::array<char, 8> disk_magic = {'N', 'U', 'B', 'F', 'U', 'L', 'L', '\0'};
struct Section { uint64_t offset, length; uint32_t crc, reserved; };
uint32_t checksum(const void *data, size_t bytes)
{
    return crc32_z(0, static_cast<const Bytef *>(data), bytes);
}
uint64_t align_section(uint64_t offset)
{
    require(offset <= UINT64_MAX - (disk_alignment - 1), "full-index section offset overflow");
    return (offset + disk_alignment - 1) & ~(disk_alignment - 1);
}
void write_exact(int descriptor, const void *data, size_t bytes)
{
    const char *source = static_cast<const char *>(data);
    while (bytes) {
        const ssize_t count = write(descriptor, source, std::min<size_t>(bytes, 1u << 26));
        if (count < 0 && errno == EINTR) continue;
        require(count > 0, "cannot write full-index sidecar");
        source += count;
        bytes -= count;
    }
}
template<class T>
void read_section(std::ifstream &stream, const Section &section, std::vector<T> &output)
{
    output.resize(section.length / sizeof(T));
    stream.seekg(static_cast<std::streamoff>(section.offset));
    require(bool(stream.read(reinterpret_cast<char *>(output.data()), section.length)),
            "truncated full-index section");
    require(checksum(output.data(), section.length) == section.crc, "incorrect full-index section checksum");
}
} // namespace

struct FullIndex::DiskHeader {
    std::array<char, 8> magic;
    uint32_t version, endian, bytes, width;
    Row rows, sentinel, before_sentinel, legacy_cutoff;
    uint32_t first_at_one, seed_k;
    std::array<Row, 5> first;
    std::array<Row, 16> pair_start, terminal;
    ReferenceStamps stamps;
    std::array<uint64_t, 5> source_sizes;
    std::array<uint32_t, 5> source_checksums;
    uint32_t reserved;
    std::array<Section, 4> sections;
    uint32_t header_crc, reserved_tail;
};

void FullIndex::write_sidecar(const std::string &path, const ReferenceStamps &stamps,
                            const ReferenceFingerprint &source) const
{
    static_assert(std::is_trivially_copyable<DiskHeader>::value && sizeof(Section) == 24,
                  "full-index fixed disk structures");
    static_assert(sizeof(DiskHeader) == 808, "full-index version-one header");
    require(rows_ && seed_k_, "cannot write an empty full index");
    DiskHeader header;
    std::memset(&header, 0, sizeof(header));
    header.magic = disk_magic;
    header.version = disk_version;
    header.endian = disk_endian;
    header.bytes = sizeof(header);
    header.width = bit_width_;
    header.rows = rows_;
    header.sentinel = sentinel_;
    header.before_sentinel = before_sentinel_;
    header.legacy_cutoff = legacy_cutoff_;
    header.first_at_one = first_at_one_;
    header.seed_k = seed_k_;
    header.first = first_;
    header.pair_start = pair_start_;
    header.terminal = end_.pair;
    header.stamps = stamps;
    header.source_sizes = source.sizes;
    header.source_checksums = source.checksums;
    const std::array<const void *, 4> data = {positions_.data(), tiles_.data(), directory_.data(), seed_table_.data()};
    const std::array<size_t, 4> lengths = {positions_.size(), tiles_.size() * sizeof(Tile),
                                         directory_.size() * sizeof(RankDirectory), seed_table_bytes()};
    uint64_t cursor = sizeof(header);
    for (unsigned i = 0; i < data.size(); ++i) {
        const uint64_t offset = align_section(cursor);
        require(lengths[i] <= UINT64_MAX - offset, "full-index file size overflow");
        header.sections[i] = {offset, lengths[i], checksum(data[i], lengths[i]), 0};
        cursor = offset + lengths[i];
    }
    header.header_crc = checksum(&header, offsetof(DiskHeader, header_crc));
    std::string temporary = path + ".XXXXXX";
    const int descriptor = mkstemp(temporary.data());
    require(descriptor >= 0, "cannot create full-index temporary file");
    try {
        write_exact(descriptor, &header, sizeof(header));
        const std::array<uint8_t, disk_alignment> padding{};
        cursor = sizeof(header);
        for (unsigned i = 0; i < data.size(); ++i) {
            write_exact(descriptor, padding.data(), header.sections[i].offset - cursor);
            write_exact(descriptor, data[i], lengths[i]);
            cursor = header.sections[i].offset + lengths[i];
        }
        require(fsync(descriptor) == 0, "cannot sync full-index sidecar");
    } catch (...) {
        close(descriptor);
        unlink(temporary.c_str());
        throw;
    }
    if (close(descriptor) != 0 || rename(temporary.c_str(), path.c_str()) != 0) {
        unlink(temporary.c_str());
        throw std::runtime_error("cannot publish full-index sidecar");
    }
}

FullIndex FullIndex::read_sidecar(const std::string &path, const ReferenceStamps &stamps,
                                Row rows, Row sentinel)
{
    static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "full-index byte order");
    std::ifstream stream(path, std::ios::binary | std::ios::ate);
    require(bool(stream), "cannot open full-index sidecar");
    const auto length = stream.tellg();
    require(length >= static_cast<std::streamoff>(sizeof(DiskHeader)), "truncated full-index header");
    stream.seekg(0);
    DiskHeader header{};
    require(bool(stream.read(reinterpret_cast<char *>(&header), sizeof(header))), "cannot read full-index header");
    require(header.magic == disk_magic && header.version == disk_version && header.endian == disk_endian &&
            header.bytes == sizeof(header) && !header.reserved && !header.reserved_tail,
            "unsupported full-index sidecar format");
    require(header.header_crc == checksum(&header, offsetof(DiskHeader, header_crc)),
            "incorrect full-index header checksum");
    require(rows && rows <= entry_mask && header.rows == rows && header.sentinel == sentinel && sentinel < rows &&
            header.width == full_index_detail::packed_width(rows) &&
            header.seed_k >= 1 && header.seed_k <= 14,
            "full-index reference geometry mismatch");
    require(header.stamps == stamps, "full-index reference file identity mismatch");
    require(header.first[0] == 1 && header.first[4] == rows &&
            std::is_sorted(header.first.begin(), header.first.end()) && header.legacy_cutoff < rows &&
            header.first_at_one < 4 && (rows == 1 ? header.before_sentinel == rows : header.before_sentinel < rows),
            "invalid full-index metadata");
    for (unsigned i = 0; i < stamps.size(); ++i)
        require(header.source_sizes[i] == stamps[i][2], "full-index source length mismatch");
    const Row expected_legacy = 7 * sizeof(Row) + ((rows >> CP_SHIFT) + 1) * sizeof(CP_OCC) +
                                ((rows >> SA_COMPX) + 1) * 5;
    require(header.source_sizes[0] == expected_legacy && header.source_sizes[1] == rows - 1,
            "full-index source geometry mismatch");
    const std::array<uint64_t, 4> expected = {packed_bytes(rows, header.width),
        ((rows - 1) / 64 + 1) * sizeof(Tile), ((rows - 1) / (Row{1} << directory_shift) + 1) * sizeof(RankDirectory),
        (Row{1} << (2 * header.seed_k)) * sizeof(SeedEntry)};
    uint64_t cursor = sizeof(header);
    for (unsigned i = 0; i < expected.size(); ++i) {
        const auto &section = header.sections[i];
        require(!section.reserved && section.offset == align_section(cursor) && section.length == expected[i] &&
                section.offset <= static_cast<uint64_t>(length) &&
                section.length <= static_cast<uint64_t>(length) - section.offset && section.length <= SIZE_MAX,
                "invalid full-index section geometry");
        cursor = section.offset + section.length;
    }
    require(cursor == static_cast<uint64_t>(length), "incorrect full-index file length");
    FullIndex index;
    index.rows_ = rows;
    index.sentinel_ = sentinel;
    index.before_sentinel_ = header.before_sentinel;
    index.legacy_cutoff_ = header.legacy_cutoff;
    index.first_at_one_ = header.first_at_one;
    index.bit_width_ = header.width;
    index.seed_k_ = header.seed_k;
    index.first_ = header.first;
    index.pair_start_ = header.pair_start;
    index.end_ = summarize(header.terminal);
    read_section(stream, header.sections[0], index.positions_);
    read_section(stream, header.sections[1], index.tiles_);
    read_section(stream, header.sections[2], index.directory_);
    read_section(stream, header.sections[3], index.seed_table_);
    index.validate();
    return index;
}

} // namespace paired_fm

