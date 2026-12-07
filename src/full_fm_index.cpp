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
#include "paired_fm_parallel.h"
#include "index_memory.h"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <limits>
#include <new>
#include <system_error>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <dlfcn.h>
#include <fcntl.h>
#include <pthread.h>
#include <sys/file.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>
#include "cpu_test.h"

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
    index.position_data_ = index.positions_.data();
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
    index.seed_k_ = seed_k;
    index.build_seed_table(seed_k, index.seed_table_);
    if (seed_k != 10) index.build_seed_table(10, index.internal_seed_table_);
    index.bind_internal_seed_table();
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

void FullIndex::discard_rank_and_seed_storage()
{
    internal_seed_data_ = nullptr;
    std::vector<Tile>{}.swap(tiles_);
    std::vector<RankDirectory>{}.swap(directory_);
    std::vector<SeedEntry>{}.swap(seed_table_);
    std::vector<SeedEntry>{}.swap(internal_seed_table_);
}

size_t FullIndex::rank_bytes() const
{
    return tiles_.size() * sizeof(Tile) + directory_.size() * sizeof(RankDirectory);
}

size_t FullIndex::seed_table_bytes() const
{
    return seed_table_.size() * sizeof(SeedEntry);
}

void FullIndex::build_seed_table(unsigned k, std::vector<SeedEntry> &table)
{
    table.resize(size_t{1} << (2 * k));
    const auto fill = [&](auto &self, unsigned depth, uint32_t code, Interval interval) -> void {
        if (depth == k) {
            table[code] = {interval.k | ((interval.size & 0xffffff) << 40),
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

void FullIndex::validate(const std::array<uint32_t, 5> *expected_crc) const
{
    // Keep CRC and semantic checks in the same bounded working set. The
    // builder has no disk checksums; the loader passes all payload CRCs.
    constexpr size_t window_bytes = 64 * 1024;
    const auto crc_window = [](uint32_t crc, const void *data, size_t bytes) {
        return uint32_t(crc32_z(crc, static_cast<const Bytef *>(data), bytes));
    };
    const auto verify_crc = [&](unsigned section, uint32_t crc) {
        if (expected_crc)
            require(crc == (*expected_crc)[section], "incorrect full-index section checksum");
    };
    if (expected_crc)
        verify_crc(2, crc_window(0, directory_.data(), directory_.size() * sizeof(RankDirectory)));

    std::array<Row, 16> counts{};
    RankDirectory block{};
    uint32_t tile_crc = 0;
    constexpr Row window_tiles = window_bytes / sizeof(Tile);
    for (Row tile_begin = 0; tile_begin < tiles_.size(); tile_begin += window_tiles) {
        const Row tile_end = std::min<Row>(tiles_.size(), tile_begin + window_tiles);
        if (expected_crc)
            tile_crc = crc_window(tile_crc, tiles_.data() + tile_begin, (tile_end - tile_begin) * sizeof(Tile));
        for (Row t = tile_begin; t < tile_end; ++t) {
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
    }
    verify_crc(1, tile_crc);
    const auto terminal = summarize(counts);
    require(terminal.pair == end_.pair && terminal.pair_greater == end_.pair_greater &&
            terminal.first == end_.first && terminal.first_greater == end_.first_greater,
            "incorrect full-index terminal rank");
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
    // The builder checks the complete LF cycle against legacy samples. Load
    // verification only scans the stored arrays; it never repeats that walk.
    // Tiny payloads use the same scan without starting worker threads.
    constexpr unsigned max_workers = 8;
    constexpr uint64_t parallel_threshold = 8 * 1024 * 1024;
    unsigned parts = expected_crc && uint64_t(positions_.size()) + seed_table_bytes() +
        internal_seed_table_bytes() >= parallel_threshold
        ? max_workers : 1;
    struct Piece {
        uint32_t position_crc = 0;
        std::array<uint32_t, 2> seed_crc{};
        size_t position_bytes = 0;
        std::array<size_t, 2> seed_bytes{};
        Row cutoff = 0, bad_row = 0;
        unsigned row_error = 0; // 1: range, 2: sentinel; range wins at the same row.
        std::array<size_t, 2> bad_seed{};
    };
    std::array<Piece, max_workers> pieces{};
    const Row groups = (rows_ + 7) / 8;
    const Row window_rows = (window_bytes / bit_width_) * 8;
    constexpr size_t window_entries = window_bytes / sizeof(SeedEntry);
    const auto scan = [&](size_t part) {
        Piece piece;
        piece.cutoff = piece.bad_row = rows_;
        piece.bad_seed = {seed_table_.size(), internal_seed_table_.size()};
        // Partition on groups of eight rows, so all internal boundaries are
        // byte-aligned at every supported bit width. Only the last part owns
        // the packed tail and its seven readable padding bytes.
        const Row first_row = std::min<Row>(rows_, 8 * (groups * part / parts));
        const Row last_row = std::min<Row>(rows_, 8 * (groups * (part + 1) / parts));
        for (Row begin = first_row; begin < last_row; begin += window_rows) {
            const Row end = std::min<Row>(last_row, begin + window_rows);
            if (expected_crc) {
                const size_t byte_begin = begin * bit_width_ / 8;
                const size_t byte_end = end == rows_ ? positions_.size() : end * bit_width_ / 8;
                const size_t bytes = byte_end - byte_begin;
                piece.position_crc = crc_window(piece.position_crc, positions_.data() + byte_begin, bytes);
                piece.position_bytes += bytes;
            }
            for (Row row = begin; row < end; ++row) {
                const Row value = true_position(row);
                if (value >= rows_) {
                    if (piece.bad_row == rows_) { piece.bad_row = row; piece.row_error = 1; }
                } else if ((value == 0) != (row == sentinel_) ||
                           (value == 1 && row != before_sentinel_)) {
                    if (piece.bad_row == rows_) { piece.bad_row = row; piece.row_error = 2; }
                }
                if (!(row & legacy_sample_mask)) piece.cutoff = std::min(piece.cutoff, value);
            }
        }
        for (unsigned which = 0; which < 2; ++which) {
            const auto &table = which ? internal_seed_table_ : seed_table_;
            const size_t first_seed = table.size() * part / parts;
            const size_t last_seed = table.size() * (part + 1) / parts;
            for (size_t begin = first_seed; begin < last_seed; begin += window_entries) {
                const size_t end = std::min(last_seed, begin + window_entries);
                if (expected_crc) {
                    const size_t bytes = (end - begin) * sizeof(SeedEntry);
                    piece.seed_crc[which] = crc_window(piece.seed_crc[which], table.data() + begin, bytes);
                    piece.seed_bytes[which] += bytes;
                }
                for (size_t code = begin; code < end; ++code) {
                    const auto &entry = table[code];
                    const Interval interval = full_index_detail::unpack_seed(
                        entry.start_low_width, entry.opposite_high_width);
                    const bool valid = interval.k <= rows_ && interval.l <= rows_ &&
                        interval.size <= rows_ - interval.k && interval.size <= rows_ - interval.l;
                    if (!valid && piece.bad_seed[which] == table.size()) piece.bad_seed[which] = code;
                }
            }
        }
        pieces[part] = piece;
    };
    try {
        parallel_chunks(parts, parts, scan);
    } catch (const std::system_error &) {
        // parallel_chunks joins every started worker before propagating a
        // resource failure. Recheck the complete payload on the caller.
        parts = 1;
        scan(0);
    } catch (const std::bad_alloc &) {
        parts = 1;
        scan(0);
    }
    Row cutoff = rows_, bad_row = rows_;
    unsigned row_error = 0;
    std::array<size_t, 2> bad_seed{seed_table_.size(), internal_seed_table_.size()};
    uint32_t position_crc = 0;
    std::array<uint32_t, 2> seed_crc{};
    for (unsigned part = 0; part < parts; ++part) {
        const auto &piece = pieces[part];
        cutoff = std::min(cutoff, piece.cutoff);
        if (piece.bad_row < bad_row) { bad_row = piece.bad_row; row_error = piece.row_error; }
        // Combine disjoint byte ranges in file order, independently of worker
        // completion order. Empty ranges contribute no bytes to either CRC.
        if (piece.position_bytes)
            position_crc = crc32_combine(position_crc, piece.position_crc, piece.position_bytes);
        for (unsigned which = 0; which < 2; ++which) {
            bad_seed[which] = std::min(bad_seed[which], piece.bad_seed[which]);
            if (piece.seed_bytes[which])
                seed_crc[which] = crc32_combine(seed_crc[which], piece.seed_crc[which], piece.seed_bytes[which]);
        }
    }
    require(row_error != 1, "full-index coordinate exceeds reference");
    require(row_error != 2, "incorrect full-index sentinel coordinate");
    verify_crc(0, position_crc);
    require(true_position(0) == rows_ - 1 && cutoff == legacy_cutoff_ &&
            (rows_ == 1 || true_position(before_sentinel_) == 1), "incorrect full-index legacy projection");
    const size_t data_bytes = positions_.size() - 7;
    const unsigned used_bits = (rows_ * bit_width_) & 7;
    require(!used_bits || !(positions_[data_bytes - 1] >> used_bits), "invalid full-index packed padding");
    for (size_t i = data_bytes; i < positions_.size(); ++i)
        require(positions_[i] == 0, "invalid full-index read padding");
    require(bad_seed[0] == seed_table_.size(), "invalid full-index seed interval");
    verify_crc(3, seed_crc[0]);
    require(bad_seed[1] == internal_seed_table_.size(), "invalid full-index internal seed interval");
    verify_crc(4, seed_crc[1]);
}

namespace {
constexpr uint32_t disk_version = 2, disk_endian = 0x01020304;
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
    if (!section.length) return;
    stream.seekg(static_cast<std::streamoff>(section.offset));
    require(bool(stream.read(reinterpret_cast<char *>(output.data()), section.length)),
            "truncated full-index section");
    // validate() checks this payload's CRC and semantics in bounded windows.
}
template<size_t Sections, size_t TerminalCounts>
struct DiskHeaderLayout {
    std::array<char, 8> magic;
    uint32_t version, endian, bytes, width;
    Row rows, sentinel, before_sentinel, legacy_cutoff;
    uint32_t first_at_one, seed_k;
    std::array<Row, 5> first;
    std::array<Row, 16> pair_start;
    std::array<Row, TerminalCounts> terminal;
    ReferenceStamps stamps;
    std::array<uint64_t, 5> source_sizes;
    std::array<uint32_t, 5> source_checksums;
    uint32_t reserved;
    std::array<Section, Sections> sections;
    uint32_t header_crc, reserved_tail;
};
using DiskHeaderV1 = DiskHeaderLayout<4, 16>;
using DiskHeader = DiskHeaderLayout<5, 40>;
static_assert(sizeof(DiskHeaderV1) == 808 && sizeof(DiskHeader) == 1024, "full-index disk headers");
static_assert(offsetof(DiskHeaderV1, terminal) == offsetof(DiskHeader, terminal), "shared header prefix");

template<class Tile, class Directory, class Entry, unsigned DirectoryShift>
void check_disk_geometry(const DiskHeader &header, const ReferenceStamps &stamps,
                         Row rows, Row sentinel, uint64_t length,
                         const std::string *prefix = nullptr, int threads = 1)
{
    require(rows && rows <= entry_mask && header.rows == rows && header.sentinel == sentinel && sentinel < rows &&
            header.width == full_index_detail::packed_width(rows) && header.seed_k >= 1 && header.seed_k <= 14,
            "full-index reference geometry mismatch");
    // The identity of each index file, or else its size and CRC-32 (after a copy, or on another node).
    require(header.stamps == stamps ||
            (prefix && reference_binding_matches("full-sa", *prefix, header.stamps, stamps,
                                                 ReferenceFingerprint{header.source_sizes, header.source_checksums},
                                                 threads)),
            "full-index reference file identity mismatch");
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
    const std::array<uint64_t, 5> expected = {packed_bytes(rows, header.width),
        ((rows - 1) / 64 + 1) * sizeof(Tile), ((rows - 1) / (Row{1} << DirectoryShift) + 1) * sizeof(Directory),
        (Row{1} << (2 * header.seed_k)) * sizeof(Entry),
        header.version == 1 || header.seed_k == 10 ? 0 : (Row{1} << 20) * sizeof(Entry)};
    uint64_t cursor = header.bytes;
    const unsigned section_count = header.version == 1 ? 4 : 5;
    for (unsigned i = 0; i < section_count; ++i) {
        const auto &section = header.sections[i];
        require(!section.reserved && section.offset == align_section(cursor) && section.length == expected[i] &&
                section.offset <= length && section.length <= length - section.offset && section.length <= SIZE_MAX,
                "invalid full-index section geometry");
        cursor = section.offset + section.length;
    }
    require(cursor == length, "incorrect full-index file length");
}

using PackedClock = std::chrono::steady_clock;
constexpr size_t max_packed_workers = 16;

// Validation and release use the original launch affinity. The caller's
// affinity is never modified, and all launched workers join on every path.
struct PackedLanes {
    std::array<int, max_packed_workers> cpus{};
    size_t count = 0;

    explicit PackedLanes(int threads)
    {
        cpu_set_t allowed;
        const size_t limit = std::min<size_t>(std::max(threads, 1), cpus.size());
        if (sched_getaffinity(0, sizeof(allowed), &allowed) == 0) {
            for (int cpu = 0; cpu < CPU_SETSIZE && count < limit; ++cpu)
                if (CPU_ISSET(cpu, &allowed)) cpus[count++] = cpu;
        }
    }

    template<class Work> bool run(const Work &work) const
    {
        std::array<std::thread, max_packed_workers> workers;
        std::array<int, max_packed_workers> errors{};
        size_t started = 0;
        try {
            for (; started < count; ++started) {
                workers[started] = std::thread([&, i = started] {
                    cpu_set_t mask;
                    CPU_ZERO(&mask);
                    CPU_SET(cpus[i], &mask);
                    errors[i] = pthread_setaffinity_np(pthread_self(), sizeof(mask), &mask);
                    // Pages first read here spread over the NUMA nodes, not only the lanes' node.
                    index_shared::Interleave interleave;
                    if (!errors[i]) work(i);
                });
            }
        } catch (...) {
            // The caller can complete serially after the partial pool joins.
        }
        for (size_t i = 0; i < started; ++i) workers[i].join();
        return started == count && std::all_of(errors.begin(), errors.end(), [](int error) { return !error; });
    }
};

struct PackedFile {
    int fd;
    explicit PackedFile(const std::string &path)
        : fd(open(path.c_str(), O_RDONLY | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK))
    {
        require(fd >= 0, "cannot open mapped full-index sidecar");
    }
    ~PackedFile() { close(fd); }
    PackedFile(const PackedFile &) = delete;
};

FileStamp packed_stamp(const struct stat &st)
{
    require(S_ISREG(st.st_mode) && st.st_size >= 0 && !(st.st_mode & 0222),
            "mapped full-index sidecar must be a read-only regular file");
    return {Row(st.st_dev), Row(st.st_ino), Row(st.st_size), Row(st.st_mtim.tv_sec), Row(st.st_mtim.tv_nsec),
            Row(st.st_ctim.tv_sec), Row(st.st_ctim.tv_nsec)};
}

void read_packed_header(int fd, DiskHeader &header)
{
    auto *bytes = reinterpret_cast<char *>(&header);
    size_t at = 0;
    while (at < sizeof(header)) {
        const ssize_t n = pread(fd, bytes + at, sizeof(header) - at, at);
        if (n < 0 && errno == EINTR) continue;
        require(n > 0, "truncated mapped full-index header");
        at += n;
    }
}

struct PositionCrc {
    using Function = uint32_t (*)(uint32_t, const void *, size_t);
    void *handle = dlopen("libdeflate.so.0", RTLD_LAZY | RTLD_LOCAL);
    Function function = handle ? reinterpret_cast<Function>(dlsym(handle, "libdeflate_crc32")) : nullptr;
    ~PositionCrc() { if (handle) dlclose(handle); }
    PositionCrc() = default;
    PositionCrc(const PositionCrc &) = delete;
    uint32_t operator()(const uint8_t *data, size_t size) const
    {
        return function ? function(0, data, size) : checksum(data, size);
    }
};

struct PositionCheck {
    Row cutoff, bad;
    size_t bytes = 0;
    uint32_t crc = 0;
};

bool valid_position(const DiskHeader &header, Row row, Row coordinate)
{
    return coordinate < header.rows && (coordinate == 0) == (row == header.sentinel) &&
           (coordinate == 1) == (row == header.before_sentinel);
}

__attribute__((target("avx512vbmi,avx512bw")))
Row inspect_positions33(const uint8_t *data, const DiskHeader &header, Row begin, Row end, PositionCheck &part)
{
    static_assert(SA_COMPX == 3, "one sampled row per eight packed coordinates");
    const auto length = header.sections[0].length;
    if (length < 64) return begin;
    const auto gather = _mm512_set_epi64(0x232221201f1e1d1cULL, 0x1f1e1d1c1b1a1918ULL,
        0x1b1a191817161514ULL, 0x1716151413121110ULL, 0x131211100f0e0d0cULL,
        0x0f0e0d0c0b0a0908ULL, 0x0b0a090807060504ULL, 0x0706050403020100ULL);
    const auto shifts = _mm512_set_epi64(7, 6, 5, 4, 3, 2, 1, 0);
    const auto bound = _mm512_set1_epi64(header.rows);
    const auto mask = _mm512_set1_epi64((Row{1} << 33) - 1);
    const auto two = _mm512_set1_epi64(2);
    auto minimum = bound;
    Row row = begin;
    for (; row + 8 <= end && row * 33 / 8 <= length - 64; row += 8) {
        const auto raw = _mm512_loadu_si512(data + row * 33 / 8);
        const auto shifted = _mm512_srlv_epi64(_mm512_permutexvar_epi8(gather, raw), shifts);
        const auto coords = _mm512_and_si512(shifted, mask);
        unsigned exceptional = _mm512_cmpge_epu64_mask(coords, bound) | _mm512_cmplt_epu64_mask(coords, two);
        while (exceptional) {
            const Row special = row + __builtin_ctz(exceptional);
            const auto value = full_index_detail::packed_load(data, special, 33);
            if (!valid_position(header, special, value)) part.bad = std::min(part.bad, special);
            exceptional &= exceptional - 1;
        }
        minimum = _mm512_min_epu64(minimum, coords);
    }
    part.cutoff = _mm_cvtsi128_si64(_mm512_castsi512_si128(minimum));
    return row;
}

PositionCheck check_positions(const uint8_t *data, const DiskHeader &header, const PositionCrc &crc,
                              bool vectorized, size_t index, size_t lanes)
{
    PositionCheck part{header.rows, header.rows};
    const Row groups = (header.rows + 7) / 8;
    const Row begin = std::min(header.rows, groups * index / lanes * 8);
    const Row end = std::min(header.rows, groups * (index + 1) / lanes * 8);
    if (begin == end) return part;
    const size_t byte_begin = begin * header.width / 8;
    const size_t byte_end = end == header.rows ? header.sections[0].length : end * header.width / 8;
    part.bytes = byte_end - byte_begin;
    part.crc = crc(data + byte_begin, part.bytes);
    for (Row row = vectorized ? inspect_positions33(data, header, begin, end, part) : begin; row < end; ++row) {
        const auto value = full_index_detail::packed_load(data, row, header.width);
        if (!valid_position(header, row, value)) part.bad = std::min(part.bad, row);
        if (!(row & legacy_sample_mask)) part.cutoff = std::min(part.cutoff, value);
    }
    return part;
}
} // namespace

struct FullIndex::PackedMapping {
    PackedFile image;
    PackedLanes lanes;
    void *base = MAP_FAILED;
    size_t bytes = 0;
    size_t page_size = 0;
    bool validated = false;

    PackedMapping(const std::string &path, int threads) : image(path), lanes(threads) {}

    ~PackedMapping()
    {
        if (base == MAP_FAILED) return;
        const auto start = PackedClock::now();
        const size_t pages = (bytes - 1) / page_size + 1;
        const size_t workers = lanes.count;
        const bool use_advice = validated && workers > 1 && pages >= workers;
        bool advised = false;
        if (use_advice) {
            std::array<int, max_packed_workers> errors{};
            advised = lanes.run([&](size_t worker) {
                const size_t first = pages * worker / workers;
                const size_t end = pages * (worker + 1) / workers;
                auto *begin = static_cast<uint8_t *>(base) + first * page_size;
                errors[worker] = madvise(begin, (end - first) * page_size, MADV_DONTNEED);
            }) && std::all_of(errors.begin(), errors.end(), [](int error) { return !error; });
        }
        // Workers have joined even if a launch, affinity, or advice failed.
        const int result = munmap(base, bytes);
        if (validated) {
            const double seconds = std::chrono::duration<double>(PackedClock::now() - start).count();
            std::fprintf(stderr, "[full-locate-mmap] release=%s workers=%zu pages=%zu munmap=%s seconds=%.6f\n",
                         advised ? "advice" : use_advice ? "fallback" : "serial", workers, pages,
                         result == 0 ? "ok" : "error", seconds);
        }
    }
};

void FullIndex::UnmapPacked::operator()(PackedMapping *mapping) const noexcept
{
    delete mapping;
}

FullIndex FullIndex::map_packed_sidecar(const std::string &path, const ReferenceStamps &stamps,
                                     Row rows, Row sentinel, int threads, const std::string *prefix)
{
    static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "full-index byte order");
    const auto start = PackedClock::now();
    FullIndex index;
    index.mapped_positions_.reset(new PackedMapping(path, threads));
    auto &mapping = *index.mapped_positions_;
    const int fd = mapping.image.fd;
    struct stat opened{};
    require(fstat(fd, &opened) == 0, "cannot stat mapped full-index sidecar");
    const auto original = packed_stamp(opened);
    require(flock(fd, LOCK_SH | LOCK_NB) == 0, "cannot lock mapped full-index sidecar");
    DiskHeader header{};
    read_packed_header(fd, header);
    require(header.magic == disk_magic && header.endian == disk_endian && header.version == disk_version &&
            header.bytes == sizeof(header) && !header.reserved && !header.reserved_tail,
            "unsupported mapped full-index sidecar format");
    require(header.header_crc == checksum(&header, offsetof(DiskHeader, header_crc)),
            "incorrect full-index header checksum");
    check_disk_geometry<Tile, RankDirectory, SeedEntry, directory_shift>(header, stamps, rows, sentinel, original[2],
                                                                         prefix, threads);
    require(rows > 1 && header.before_sentinel != sentinel, "invalid mapped full-index sentinel rows");

    const auto &positions = header.sections[0];
    const long page_size = sysconf(_SC_PAGESIZE);
    require(page_size > 0, "cannot obtain page size for mapped full-index sidecar");
    mapping.page_size = page_size;
    const size_t delta = positions.offset % mapping.page_size;
    require(positions.length <= SIZE_MAX - delta, "mapped packed positions exceed address space");
    mapping.bytes = delta + positions.length;
    require(fstat(fd, &opened) == 0 && packed_stamp(opened) == original,
            "mapped full-index sidecar changed before mmap");
    // Shared, 2 MiB-congruent and advised for huge pages before the checksum below touches every page.
    const auto shared = index_shared::map(fd, positions.offset, positions.length, index_shared::huge_advice());
    require(shared.base && shared.length == mapping.bytes, "cannot map packed positions");
    mapping.base = shared.base;
    const auto *data = shared.data;

    const PositionCrc crc;
    // Resolve the CRC implementation's cold dispatch before parallel calls.
    static_cast<void>(crc(data, 1));
    const bool vectorized = header.width == 33 && __builtin_cpu_supports("avx512vbmi") &&
        !cpu_test::no_icelake_extensions();
    std::array<PositionCheck, max_packed_workers> parts{};
    size_t workers = std::min<Row>((rows + 7) / 8, mapping.lanes.count);
    if (workers > 1) {
        mapping.lanes.count = workers;
        const bool complete = mapping.lanes.run([&](size_t part) {
            parts[part] = check_positions(data, header, crc, vectorized, part, workers);
        });
        if (!complete) workers = 1;
    }
    if (workers <= 1) {
        workers = 1;
        index_shared::Interleave interleave;
        parts[0] = check_positions(data, header, crc, vectorized, 0, 1);
    }
    PositionCheck total{rows, rows};
    for (size_t i = 0; i < workers; ++i) {
        const auto &part = parts[i];
        total.cutoff = std::min(total.cutoff, part.cutoff);
        total.bad = std::min(total.bad, part.bad);
        total.bytes += part.bytes;
        if (part.bytes) total.crc = crc32_combine(total.crc, part.crc, part.bytes);
    }
    require(total.bytes == positions.length && total.crc == positions.crc,
            "incorrect mapped full-index position checksum");
    require(total.bad == rows, "invalid mapped full-index packed coordinate");
    const auto coordinate = [&](Row row) { return full_index_detail::packed_load(data, row, header.width); };
    require(coordinate(sentinel) == 0 && coordinate(header.before_sentinel) == 1,
            "invalid mapped full-index sentinel coordinate");
    require(coordinate(0) == rows - 1 && total.cutoff == header.legacy_cutoff,
            "invalid mapped full-index legacy cutoff or row zero");
    const size_t data_bytes = positions.length - 7;
    const unsigned used_bits = (rows * header.width) & 7;
    require(!used_bits || !(data[data_bytes - 1] >> used_bits), "invalid mapped full-index packed padding");
    require(std::all_of(data + data_bytes, data + positions.length, [](uint8_t byte) { return !byte; }),
            "invalid mapped full-index read padding");

    struct stat at_path{};
    require(fstat(fd, &opened) == 0 && packed_stamp(opened) == original &&
            fstatat(AT_FDCWD, path.c_str(), &at_path, AT_SYMLINK_NOFOLLOW) == 0 && packed_stamp(at_path) == original,
            "mapped full-index sidecar changed while loading");
    index.rows_ = rows;
    index.sentinel_ = sentinel;
    index.before_sentinel_ = header.before_sentinel;
    index.legacy_cutoff_ = header.legacy_cutoff;
    index.bit_width_ = header.width;
    index.seed_k_ = header.seed_k;
    index.position_data_ = data;
    index.mapped_position_bytes_ = positions.length;
    mapping.validated = true;
    const double seconds = std::chrono::duration<double>(PackedClock::now() - start).count();
    const size_t huge = index_thp::huge_bytes(static_cast<const char *>(mapping.base), mapping.bytes);
    std::fprintf(stderr, "[full-locate-mmap] storage=shared bytes=%zu width=%u crc=%u cutoff=%llu "
                 "workers=%zu crc_backend=%s coordinates=%s huge_bytes=%zu seconds=%.6f\n", index.mapped_position_bytes_,
                 header.width, total.crc, static_cast<unsigned long long>(total.cutoff), workers,
                 crc.function ? "libdeflate" : "zlib", vectorized ? "vbmi" : "scalar", huge, seconds);
    return index;
}

void FullIndex::write_sidecar(const std::string &path, const ReferenceStamps &stamps,
                            const ReferenceFingerprint &source) const
{
    static_assert(std::is_trivially_copyable<DiskHeader>::value && sizeof(Section) == 24,
                  "full-index fixed disk structures");
    static_assert(sizeof(DiskHeader) == 1024, "full-index version-two header");
    require(rows_ && seed_k_, "cannot write an empty full index");
    require(has_internal_seed_table(), "rebuild legacy full index to persist internal K10");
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
    std::memcpy(header.terminal.data(), &end_, sizeof(end_));
    header.stamps = stamps;
    header.source_sizes = source.sizes;
    header.source_checksums = source.checksums;
    const std::array<const void *, 5> data = {positions_.data(), tiles_.data(), directory_.data(),
                                             seed_table_.data(), internal_seed_table_.data()};
    const std::array<size_t, 5> lengths = {positions_.size(), tiles_.size() * sizeof(Tile),
        directory_.size() * sizeof(RankDirectory), seed_table_bytes(), internal_seed_table_bytes()};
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
    struct Prefix { std::array<char, 8> magic; uint32_t version, endian, bytes, width; };
    require(length >= static_cast<std::streamoff>(sizeof(Prefix)), "truncated full-index header");
    stream.seekg(0);
    Prefix prefix{};
    require(bool(stream.read(reinterpret_cast<char *>(&prefix), sizeof(prefix))), "cannot read full-index header");
    require(prefix.magic == disk_magic && prefix.endian == disk_endian &&
            ((prefix.version == 1 && prefix.bytes == sizeof(DiskHeaderV1)) ||
             (prefix.version == disk_version && prefix.bytes == sizeof(DiskHeader))),
            "unsupported full-index sidecar format");
    require(length >= static_cast<std::streamoff>(prefix.bytes), "truncated full-index header");
    stream.seekg(0);
    DiskHeader header{};
    if (prefix.version == 1) {
        DiskHeaderV1 legacy{};
        require(bool(stream.read(reinterpret_cast<char *>(&legacy), sizeof(legacy))), "cannot read full-index header");
        require(!legacy.reserved && !legacy.reserved_tail, "unsupported full-index sidecar format");
        require(legacy.header_crc == checksum(&legacy, offsetof(DiskHeaderV1, header_crc)),
                "incorrect full-index header checksum");
        std::memcpy(&header, &legacy, offsetof(DiskHeader, terminal));
        const auto terminal = summarize(legacy.terminal); // Legacy v1 compatibility only.
        std::memcpy(header.terminal.data(), &terminal, sizeof(terminal));
        header.stamps = legacy.stamps;
        header.source_sizes = legacy.source_sizes;
        header.source_checksums = legacy.source_checksums;
        std::copy(legacy.sections.begin(), legacy.sections.end(), header.sections.begin());
    } else {
        require(bool(stream.read(reinterpret_cast<char *>(&header), sizeof(header))), "cannot read full-index header");
        require(!header.reserved && !header.reserved_tail, "unsupported full-index sidecar format");
        require(header.header_crc == checksum(&header, offsetof(DiskHeader, header_crc)),
                "incorrect full-index header checksum");
    }
    require(header.magic == prefix.magic && header.version == prefix.version &&
            header.endian == prefix.endian && header.bytes == prefix.bytes,
            "full-index header changed while loading");
    check_disk_geometry<Tile, RankDirectory, SeedEntry, directory_shift>(
        header, stamps, rows, sentinel, static_cast<uint64_t>(length));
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
    std::memcpy(&index.end_, header.terminal.data(), sizeof(index.end_));
    read_section(stream, header.sections[0], index.positions_);
    index.position_data_ = index.positions_.data();
    read_section(stream, header.sections[1], index.tiles_);
    read_section(stream, header.sections[2], index.directory_);
    read_section(stream, header.sections[3], index.seed_table_);
    if (header.version != 1) read_section(stream, header.sections[4], index.internal_seed_table_);
    index.bind_internal_seed_table();
    require(header.version == 1 || index.has_internal_seed_table(), "missing full-index internal K10");
    const std::array<uint32_t, 5> payload_crc = {header.sections[0].crc, header.sections[1].crc,
        header.sections[2].crc, header.sections[3].crc, header.sections[4].crc};
    index.validate(&payload_crc);
    return index;
}

} // namespace paired_fm

#ifdef NUBWA_FULL_INDEX_RETABLE
#include "../tools/full_index_retable.inc"
#endif
