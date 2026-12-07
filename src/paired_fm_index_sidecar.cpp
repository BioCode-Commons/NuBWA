#include "paired_fm_index.h"
#include "env_default.h"
#include "index_memory.h"
#include "paired_fm_parallel.h"
#include "index_binding.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <type_traits>

#include <fcntl.h>
#include <sys/file.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

namespace paired_fm {
namespace {

constexpr uint32_t version = 1;
constexpr uint32_t endian = 0x01020304;
constexpr Row max_legacy_rows = 0x7fffffffffULL;
constexpr uint32_t wide_samples_flag = 1;
constexpr uint32_t relative_ranks_flag = 2;
constexpr unsigned max_text_io_workers = 8;
constexpr uint64_t alignment = 64;
constexpr std::array<char, 8> magic = {'B', 'W', 'A', 'P', 'A', 'I', 'R', '\0'};
constexpr std::array<char, 8> text_magic = {'B', 'W', 'A', 'T', 'S', 'A', '\0', '\0'};
constexpr std::array<const char *, 5> source_suffixes = {CP_FILENAME_SUFFIX, ".0123", ".ann", ".amb", ".pac"};
using Clock = std::chrono::steady_clock;

struct Section {
    uint64_t offset, length;
    uint32_t crc, reserved;
};

uint32_t checksum(const void *data, size_t bytes)
{
    return crc32_z(0, static_cast<const Bytef *>(data), bytes);
}

uint64_t align_section(uint64_t position)
{
    return (position + alignment - 1) & ~(alignment - 1);
}

void require(bool condition, const char *message)
{
    if (!condition)
        throw std::runtime_error(message);
}

bool source_sizes_match(const ReferenceFingerprint &source, Row rows)
{
    const Row legacy_length = 7 * sizeof(Row) + ((rows >> CP_SHIFT) + 1) * sizeof(CP_OCC) +
                              ((rows >> SA_COMPX) + 1) * (sizeof(uint32_t) + sizeof(int8_t));
    return source.sizes[0] == legacy_length && source.sizes[1] == rows - 1;
}

void write_exact(int descriptor, const void *data, size_t remaining)
{
    auto *bytes = static_cast<const char *>(data);
    while (remaining) {
        const auto written = write(descriptor, bytes, std::min<size_t>(remaining, 1u << 26));
        if (written < 0 && errno == EINTR)
            continue;
        require(written > 0, "cannot write paired-index sidecar");
        bytes += written;
        remaining -= written;
    }
}

class OpenFile {
public:
    explicit OpenFile(const std::string &path) : fd_(open(path.c_str(), O_RDONLY | O_CLOEXEC | O_NONBLOCK))
    {
        require(fd_ >= 0, "cannot open text-sample sidecar");
    }
    ~OpenFile() { if (fd_ >= 0) close(fd_); }
    OpenFile(const OpenFile &) = delete;
    OpenFile &operator=(const OpenFile &) = delete;
    int get() const { return fd_; }
    int release() { const int fd = fd_; fd_ = -1; return fd; }
private:
    int fd_;
};

void pread_exact(int fd, void *data, size_t length, off_t offset)
{
    auto *out = static_cast<uint8_t *>(data);
    while (length) {
        const ssize_t n = pread(fd, out, std::min<size_t>(length, 1u << 26), offset);
        if (n < 0 && errno == EINTR)
            continue;
        require(n > 0, "truncated or unreadable text-sample sidecar");
        out += n;
        offset += n;
        length -= n;
    }
}

template<class T>
void read_text_section(int fd, const Section &section, std::vector<T> &out, TextSampleLoadTimes &times)
{
    const auto read_start = Clock::now();
    out.resize(section.length / sizeof(T));
    pread_exact(fd, out.data(), section.length, section.offset);
    const auto crc_start = Clock::now();
    require(checksum(out.data(), section.length) == section.crc, "incorrect index sidecar section checksum");
    times.payload_seconds += std::chrono::duration<double>(crc_start - read_start).count();
    times.checksum_seconds += std::chrono::duration<double>(Clock::now() - crc_start).count();
}

void checksum_chunks(const uint8_t *data, size_t bytes, size_t chunk_bytes, unsigned workers,
                     const std::array<Section, 4> &sections)
{
    struct Piece { uint32_t crc = 0, length = 0; };
    const size_t chunks = (bytes - 1) / chunk_bytes + 1;
    std::vector<std::array<Piece, 4>> pieces(chunks);
    parallel_chunks(chunks, workers, [&](size_t chunk) {
        const size_t from = chunk * chunk_bytes;
        const size_t to = std::min(from + chunk_bytes, bytes);
        for (size_t i = 0; i < sections.size(); ++i) {
            const size_t start = std::max<size_t>(from, sections[i].offset);
            const size_t end = std::min<size_t>(to, sections[i].offset + sections[i].length);
            if (start < end)
                pieces[chunk][i] = {checksum(data + start, end - start), static_cast<uint32_t>(end - start)};
        }
    });
    for (size_t i = 0; i < sections.size(); ++i) {
        uLong crc = 0;
        for (const auto &parts : pieces) {
            if (parts[i].length)
                crc = crc32_combine(crc, parts[i].crc, parts[i].length);
        }
        require(crc == sections[i].crc, "incorrect index sidecar section checksum");
    }
}

template<class Header, size_t N>
void publish(const std::string &path, Header &header, const std::array<const void *, N> &data,
             const std::array<uint64_t, N> &lengths, bool read_only = false)
{
    uint64_t cursor = sizeof(header);
    for (size_t i = 0; i < data.size(); ++i) {
        const auto offset = align_section(cursor);
        header.sections[i] = {offset, lengths[i], checksum(data[i], lengths[i]), 0};
        cursor = offset + lengths[i];
    }
    header.header_crc = checksum(&header, offsetof(Header, header_crc));

    std::string temporary = path + ".XXXXXX";
    const int descriptor = mkstemp(temporary.data());
    require(descriptor >= 0, "cannot create paired-index sidecar temporary file");
    try {
        write_exact(descriptor, &header, sizeof(header));
        const std::array<char, alignment> padding{};
        cursor = sizeof(header);
        for (size_t i = 0; i < data.size(); ++i) {
            const auto &section = header.sections[i];
            write_exact(descriptor, padding.data(), section.offset - cursor);
            write_exact(descriptor, data[i], section.length);
            cursor = section.offset + section.length;
        }
        if (read_only)
            require(fchmod(descriptor, 0400) == 0, "cannot mark text-sample sidecar read-only");
        require(fsync(descriptor) == 0, "cannot sync paired-index sidecar");
    } catch (...) {
        close(descriptor);
        unlink(temporary.c_str());
        throw;
    }
    if (close(descriptor) != 0 || rename(temporary.c_str(), path.c_str()) != 0) {
        unlink(temporary.c_str());
        throw std::runtime_error("cannot publish paired-index sidecar");
    }
}

template<class T>
void read_section(std::istream &in, const Section &section, std::vector<T> &out,
                  TextSampleLoadTimes *times = nullptr)
{
    const auto read_start = Clock::now();
    out.resize(section.length / sizeof(T));
    if (section.length) {
        in.seekg(section.offset);
        require(bool(in.read(reinterpret_cast<char *>(out.data()), section.length)),
                "cannot read index sidecar section");
    }
    const auto crc_start = Clock::now();
    require(checksum(out.data(), section.length) == section.crc, "incorrect index sidecar section checksum");
    if (times) {
        times->payload_seconds += std::chrono::duration<double>(crc_start - read_start).count();
        times->checksum_seconds += std::chrono::duration<double>(Clock::now() - crc_start).count();
    }
}

FileStamp stamp(const struct stat &st)
{
    require(S_ISREG(st.st_mode) && st.st_size >= 0, "reference component is not a regular file");
    return {static_cast<Row>(st.st_dev), static_cast<Row>(st.st_ino), static_cast<Row>(st.st_size),
            static_cast<Row>(st.st_mtim.tv_sec), static_cast<Row>(st.st_mtim.tv_nsec),
            static_cast<Row>(st.st_ctim.tv_sec), static_cast<Row>(st.st_ctim.tv_nsec)};
}

} // namespace

struct Index::DiskHeader {
    std::array<char, 8> magic;
    uint32_t version, endian, bytes, flags;
    uint64_t rows, sentinel, before_sentinel, legacy_cutoff;
    uint32_t first_at_one, tile_rows, directory_rows, sample_stride;
    std::array<Row, 5> first;
    std::array<Row, 16> pair_start, terminal;
    std::array<uint64_t, 5> source_sizes;
    std::array<uint32_t, 5> source_crcs;
    uint32_t reserved;
    std::array<Section, 6> sections;
    uint32_t header_crc, reserved_tail;
};

struct TextSamples::DiskHeader {
    std::array<char, 8> magic;
    uint32_t version, endian, bytes, flags;
    uint64_t rows, sentinel, before_sentinel, legacy_cutoff;
    uint32_t first_at_one, tile_rows, directory_rows, sample_stride;
    ReferenceStamps stamps;
    std::array<uint64_t, 5> source_sizes;
    std::array<uint32_t, 5> source_crcs;
    uint32_t reserved;
    std::array<Section, 4> sections;
    uint32_t header_crc, reserved_tail;
};

const char *text_sample_io_name(TextSampleIOMode mode)
{
    switch (mode) {
    case TextSampleIOMode::Stream: return "stream";
    case TextSampleIOMode::Pread: return "pread";
    case TextSampleIOMode::Mmap: return "mmap";
    }
    return "unknown";
}

TextSampleIO text_sample_io_from_env()
{
    TextSampleIO io;
    if (const char *mode = getenv("BWAOPT_TEXT_SA_IO")) {
        if (std::strcmp(mode, "pread") == 0)
            io.mode = TextSampleIOMode::Pread;
        else if (std::strcmp(mode, "mmap") == 0)
            io.mode = TextSampleIOMode::Mmap;
        else
            require(std::strcmp(mode, "stream") == 0, "unsupported text-sample I/O mode");
    }
    if (const char *workers = getenv("BWAOPT_TEXT_SA_IO_THREADS")) {
        require(workers[0] >= '1' && workers[0] <= '8' && workers[1] == '\0',
                "text-sample I/O worker count must be 1 to 8");
        io.workers = workers[0] - '0';
    }
    io.parallel_verify = env_default_on("BWAOPT_TEXT_SA_PARALLEL_VERIFY");
    if (io.mode == TextSampleIOMode::Stream)
        io.workers = 1;
    return io;
}

ReferenceStamps reference_stamps(const std::string &prefix)
{
    ReferenceStamps stamps;
    for (size_t i = 0; i < source_suffixes.size(); ++i) {
        struct stat st;
        require(fstatat(AT_FDCWD, (prefix + source_suffixes[i]).c_str(), &st, 0) == 0,
                "cannot stat reference component");
        stamps[i] = stamp(st);
    }
    return stamps;
}

FileStamp reference_file_stamp(int descriptor)
{
    struct stat st;
    require(fstat(descriptor, &st) == 0, "cannot stat opened reference component");
    return stamp(st);
}

ReferenceFingerprint fingerprint_reference(const std::string &prefix, int threads, const ReferenceStamps *expected)
{
    ReferenceFingerprint id;
    for (size_t f = 0; f < source_suffixes.size(); ++f) {
        const std::string path = prefix + source_suffixes[f];
        index_binding::Stamp seen{};
        index_binding::Content content{};
        const int fd = open(path.c_str(), O_RDONLY | O_CLOEXEC);
        require(fd >= 0, "cannot open reference component for sidecar verification");
        const bool good = index_binding::measure(fd, threads, seen, content) && (!expected || seen == (*expected)[f]);
        close(fd);
        require(good, "cannot read reference component for sidecar verification");
        id.sizes[f] = content.bytes;
        id.checksums[f] = content.crc;
    }
    return id;
}

bool reference_binding_matches(const char *sidecar, const std::string &prefix, const ReferenceStamps &recorded,
                               const ReferenceStamps &current, const ReferenceFingerprint &content, int threads)
{
    std::vector<std::string> paths(source_suffixes.size());
    std::vector<index_binding::File> files(source_suffixes.size());
    for (size_t f = 0; f < source_suffixes.size(); ++f) {
        paths[f] = prefix + source_suffixes[f];
        files[f].path = paths[f].c_str();
        files[f].current = current[f];
        files[f].recorded = recorded[f];
        files[f].bytes = content.sizes[f];
        files[f].crc = content.checksums[f];
    }
    return index_binding::verify(sidecar, files, threads);
}

void Index::write_sidecar(const std::string &path, const ReferenceFingerprint &source) const
{
    static_assert(std::is_trivially_copyable<DiskHeader>::value, "fixed sidecar header");
    static_assert(sizeof(DiskHeader) == 584 && sizeof(Section) == 24, "fixed sidecar geometry");
    static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__, "sidecar byte order");
    require(rows_ > 0 && source_sizes_match(source, rows_), "reference sizes disagree with paired index");
    DiskHeader header{};
    header.magic = magic;
    header.version = version;
    header.endian = endian;
    header.bytes = sizeof(header);
    header.flags = (wide_samples() ? wide_samples_flag : 0) |
                   (sample_directory_.empty() ? 0 : relative_ranks_flag);
    header.rows = rows_;
    header.sentinel = sentinel_;
    header.before_sentinel = before_sentinel_;
    header.legacy_cutoff = legacy_cutoff_;
    header.first_at_one = first_at_one_;
    header.tile_rows = 1u << tile_shift;
    header.directory_rows = 1u << directory_shift;
    header.sample_stride = 4;
    header.first = first_;
    header.pair_start = pair_start_;
    header.terminal = end_.pair;
    header.source_sizes = source.sizes;
    header.source_crcs = source.checksums;

    const std::array<const void *, 6> data = {
        tiles_.data(), directory_.data(), residues_.data(), sample_ranks_.data(),
        sample_directory_.data(), wide_samples() ? static_cast<const void *>(samples_wide_.data())
                                                   : static_cast<const void *>(samples_.data())
    };
    const std::array<uint64_t, 6> lengths = {
        tiles_.size() * sizeof(Tile), directory_.size() * sizeof(RankDirectory),
        residues_.size() * sizeof(ResidueTile), sample_ranks_.size() * sizeof(uint32_t),
        sample_directory_.size() * sizeof(Row),
        wide_samples() ? samples_wide_.size() * sizeof(Row) : samples_.size() * sizeof(uint32_t)
    };
    publish(path, header, data, lengths);
}

Index Index::read_sidecar(const std::string &path, const ReferenceFingerprint &expected, Row max_rows)
{
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    require(bool(in), "cannot open paired-index sidecar");
    const auto file_bytes = in.tellg();
    in.seekg(0);
    DiskHeader header{};
    require(bool(in.read(reinterpret_cast<char *>(&header), sizeof(header))), "truncated paired-index header");
    require(header.magic == magic && header.version == version && header.endian == endian &&
            header.bytes == sizeof(header) && header.tile_rows == (1u << tile_shift) &&
            header.directory_rows == (1u << directory_shift) && header.sample_stride == 4 &&
            (header.flags & ~(wide_samples_flag | relative_ranks_flag)) == 0 &&
            header.reserved == 0 && header.reserved_tail == 0, "unsupported paired-index format");
    require(header.header_crc == checksum(&header, offsetof(DiskHeader, header_crc)),
            "incorrect paired-index header checksum");
    require(ReferenceFingerprint{header.source_sizes, header.source_crcs} == expected,
            "paired-index sidecar belongs to a different reference");
    const Row rows = header.rows;
    require(rows > 0 && rows <= max_legacy_rows && rows <= max_rows,
            "unsupported paired-index row count");
    require(source_sizes_match(expected, rows), "reference sizes disagree with paired index");
    require(header.sentinel < rows && header.legacy_cutoff < rows &&
            (rows == 1 ? header.before_sentinel == rows :
                header.before_sentinel < rows && header.before_sentinel != header.sentinel) &&
            header.first_at_one < 4 && header.first[0] == 1 && header.first[4] == rows &&
            std::is_sorted(header.first.begin(), header.first.end()), "invalid paired-index bounds");

    const bool wide = header.flags & wide_samples_flag;
    const bool relative = header.flags & relative_ranks_flag;
    require((wide || !needs_wide_samples(rows)) && (relative || !needs_relative_sample_ranks(rows)),
            "paired-index sample width is insufficient");
    const Row tiles = (rows - 1) / header.tile_rows + 1;
    const Row blocks = (rows - 1) / header.directory_rows + 1;
    const Row samples = (rows - 1) / header.sample_stride + 1;
    const std::array<uint64_t, 6> lengths = {
        tiles * sizeof(Tile), blocks * sizeof(RankDirectory),
        tiles * sizeof(ResidueTile), tiles * sizeof(uint32_t),
        (relative ? blocks : 0) * sizeof(Row), samples * (wide ? sizeof(Row) : sizeof(uint32_t))
    };
    uint64_t cursor = sizeof(header);
    for (size_t i = 0; i < lengths.size(); ++i) {
        const auto &section = header.sections[i];
        require(section.offset == align_section(cursor) && section.length == lengths[i] &&
                section.reserved == 0, "invalid paired-index section geometry");
        cursor = section.offset + lengths[i];
    }
    require(file_bytes == static_cast<std::streamoff>(cursor), "incorrect paired-index file length");

    Index index;
    read_section(in, header.sections[0], index.tiles_);
    read_section(in, header.sections[1], index.directory_);
    read_section(in, header.sections[2], index.residues_);
    read_section(in, header.sections[3], index.sample_ranks_);
    read_section(in, header.sections[4], index.sample_directory_);
    if (wide)
        read_section(in, header.sections[5], index.samples_wide_);
    else
        read_section(in, header.sections[5], index.samples_);
    index.rows_ = rows;
    index.sentinel_ = header.sentinel;
    index.before_sentinel_ = header.before_sentinel;
    index.legacy_cutoff_ = header.legacy_cutoff;
    index.first_at_one_ = header.first_at_one;
    index.first_ = header.first;
    index.pair_start_ = header.pair_start;
    Row remaining = rows;
    for (Row count : header.terminal) {
        require(count <= remaining, "invalid terminal pair ranks");
        remaining -= count;
    }
    require(remaining == 0, "invalid terminal pair ranks");
    index.end_ = summarize(header.terminal);
    index.bind_owned_samples();
    index.validate_sidecar();
    return index;
}

void Index::validate_sidecar() const
{
    std::array<Row, 16> counts{};
    RankDirectory block{};
    validate_sample_directory();
    for (Row t = 0; t < tiles_.size(); ++t) {
        const Row begin = t << tile_shift;
        const Row count = std::min<Row>(1u << tile_shift, rows_ - begin);
        const uint64_t used = count == 64 ? UINT64_MAX : (uint64_t{1} << count) - 1;
        const auto &tile = tiles_[t];
        if (begin % (1u << directory_shift) == 0) {
            block = summarize(counts);
            const auto &disk = directory_[begin >> directory_shift];
            require(disk.pair == block.pair && disk.pair_greater == block.pair_greater &&
                    disk.first == block.first && disk.first_greater == block.first_greater,
                    "invalid paired-index rank directory");

        }
        for (Base a = 0; a < 4; ++a) {
            for (Base b = 0; b < 4; ++b) {
                const unsigned code = a * 4 + b;
                require(tile.local[code] == counts[code] - block.pair[code],
                        "invalid paired-index relative rank");
                uint64_t hits = used;
                for (unsigned bit = 0; bit < 4; ++bit)
                    hits &= code & (1u << bit) ? tile.planes[bit] : ~tile.planes[bit];
                counts[code] += __builtin_popcountll(hits);
            }
        }
    }
    require(counts == end_.pair, "incorrect paired-index terminal directory");
    for (Row row : {sentinel_, before_sentinel_}) {
        if (row < rows_) {
            for (uint64_t bits : tiles_[row >> tile_shift].planes)
                require(((bits >> (row & 63)) & 1) == 0, "invalid paired-index unpaired code");
        }
    }
    for (Base a = 0; a < 4; ++a) {
        require(rank(rows_, a) == first_[a + 1] - first_[a], "incorrect paired-index marginal count");
        for (Base b = 0; b < 4; ++b)
            require(pair_start(a, b) == first_[b] + rank(first_[a], b), "incorrect paired-index pair start");
    }

    // The checked reader verifies the LF cycle before exposing a locator.
    // The paired LF destinations must match the preceding two single steps.
    const Row samples = (rows_ - 1) / 4 + 1;
    Row row = 0, next_row = 0, cutoff = rows_;
    for (Row p = rows_; p-- > 0; ) {
        require(row < rows_ && ((p == 0) == (row == sentinel_)) &&
                (p != 1 || row == before_sentinel_) && residue(row) == p % 4,
                "invalid paired-index LF cycle");
        if (!(row & SA_COMPX_MASK))
            cutoff = p;
        if (p % 4 == 0) {
            const Row slot = sample_index(row);
            require(slot < samples, "invalid paired-index sample slot");
            const Row q = quotient(slot);
            require(q == p / 4, "paired-index sample disagrees with LF cycle");
        }
        next_row = p ? lf(row) : 0;
        require(next_row < rows_ && (!p || next_row != row), "invalid paired-index LF destination");
        if (p >= 2) {
            require(next_row != sentinel_, "paired-index LF cycle reached sentinel early");
            require(lf_two(row) == lf(next_row), "invalid paired-index double LF");
        }
        row = next_row;
    }
    require(cutoff == legacy_cutoff_ && (rows_ == 1 ||
            first_[first_at_one_] + rank(before_sentinel_, first_at_one_) == sentinel_),
            "invalid paired-index legacy cutoff or predecessor");
}

void TextSamples::validate_sample_directory() const
{
    const bool membership = stride_ == 8;
    Row samples = 0, sample_base = 0;
    const bool relative = sections_[2].bytes != 0;
    for (Row t = 0; t < sections_[1].bytes / sizeof(uint32_t); ++t) {
        const Row begin = t << tile_shift;
        const Row count = std::min<Row>(1u << tile_shift, rows_ - begin);
        const uint64_t used = count == 64 ? UINT64_MAX : (uint64_t{1} << count) - 1;
        if (relative && begin % (1u << directory_shift) == 0) {
            sample_base = samples;
            require(sections_[2].load<Row>(begin >> directory_shift) == sample_base, "invalid text sample directory");
        }
        require(sections_[1].load<uint32_t>(t) == samples - sample_base, "invalid text sample rank");
        if (membership) {
            const uint64_t bits = sections_[0].load<uint64_t>(t);
            require((bits & ~used) == 0, "invalid text sample membership padding");
            samples += __builtin_popcountll(bits);
        } else {
            const auto tile = sections_[0].load<ResidueTile>(t);
            require(((tile.low | tile.high) & ~used) == 0, "invalid text sample residue padding");
            samples += __builtin_popcountll(~(tile.low | tile.high) & used);
        }
    }
    require(samples == sections_[3].bytes / (wide_samples() ? sizeof(Row) : sizeof(uint32_t)), "incorrect text sample count");
    if (membership) {
        require(sampled_eight(sentinel_) && (rows_ == 1 || !sampled_eight(before_sentinel_)),
                "invalid text sample sentinel membership");
    } else {
        require(residue(sentinel_) == 0 && (rows_ == 1 || residue(before_sentinel_) == 1),
                "invalid text sample sentinel residues");
    }
    const Row max_sample = (rows_ - 1) / stride_;
    Row largest = 0;
    if (wide_samples()) {
        for (Row i = 0; i < samples; ++i)
            largest = std::max(largest, sections_[3].load<Row>(i));
    } else {
        uint32_t largest_narrow = 0;
        for (Row i = 0; i < samples; ++i)
            largest_narrow = std::max(largest_narrow, sections_[3].load<uint32_t>(i));
        largest = largest_narrow;
    }
    require(largest <= max_sample, "incorrect text sample quotient");
}

bool TextSamples::try_verify_narrow_samples(const DiskHeader &header, unsigned workers) const
{
    struct Piece {
        std::array<uLong, 4> crc{};
        std::array<size_t, 4> bytes{};
        Row rank_errors = 0;
        uint32_t largest_quotient = 0;
    };
    std::array<Piece, max_text_io_workers> pieces{};
    const auto &membership = sections_[0];
    const auto &ranks = sections_[1];
    const auto &quotients = sections_[3];
    const Row tiles = ranks.bytes / sizeof(uint32_t);
    const Row samples = quotients.bytes / sizeof(uint32_t);
    const size_t parts = std::min<Row>(tiles, workers);
    constexpr Row window_tiles = 16384;

    try {
        parallel_chunks(parts, workers, [&](size_t part) {
            const Row tile_first = tiles * part / parts;
            const Row tile_last = tiles * (part + 1) / parts;
            const Row quotient_first = samples * part / parts;
            const Row quotient_last = samples * (part + 1) / parts;
            const Row windows = (tile_last - tile_first - 1) / window_tiles + 1;
            Piece piece;
            piece.bytes[0] = (tile_last - tile_first) * sizeof(uint64_t);
            piece.bytes[1] = (tile_last - tile_first) * sizeof(uint32_t);
            piece.bytes[3] = (quotient_last - quotient_first) * sizeof(uint32_t);
            for (Row window = 0; window < windows; ++window) {
                const Row tile_from = tile_first + (tile_last - tile_first) * window / windows;
                const Row tile_to = tile_first + (tile_last - tile_first) * (window + 1) / windows;
                piece.crc[0] = crc32_z(piece.crc[0], membership.address<uint64_t>(tile_from),
                                      (tile_to - tile_from) * sizeof(uint64_t));
                piece.crc[1] = crc32_z(piece.crc[1], ranks.address<uint32_t>(tile_from),
                                      (tile_to - tile_from) * sizeof(uint32_t));
                // Each part checks the next rank at its seam. Check the terminal count below.
                const Row adjacent_end = std::min(tile_to, tiles - 1);
                for (Row tile = tile_from; tile < adjacent_end; ++tile) {
                    const Row next = Row{ranks.load<uint32_t>(tile)} +
                                     __builtin_popcountll(membership.load<uint64_t>(tile));
                    piece.rank_errors |= next ^ ranks.load<uint32_t>(tile + 1);
                }

                const Row quotient_from = quotient_first + (quotient_last - quotient_first) * window / windows;
                const Row quotient_to = quotient_first + (quotient_last - quotient_first) * (window + 1) / windows;
                piece.crc[3] = crc32_z(piece.crc[3], quotients.address<uint32_t>(quotient_from),
                                      (quotient_to - quotient_from) * sizeof(uint32_t));
                for (Row q = quotient_from; q < quotient_to; ++q)
                    piece.largest_quotient = std::max(piece.largest_quotient, quotients.load<uint32_t>(q));
            }
            pieces[part] = piece;
        });
    } catch (...) {
        // The dispatcher has joined any workers it started. Recheck with the original serial path.
        return false;
    }

    for (size_t section = 0; section < header.sections.size(); ++section) {
        uLong crc = 0;
        for (size_t part = 0; part < parts; ++part) {
            const auto &piece = pieces[part];
            if (piece.bytes[section])
                crc = crc32_combine(crc, piece.crc[section], piece.bytes[section]);
        }
        require(crc == header.sections[section].crc, "incorrect index sidecar section checksum");
    }

    const uint64_t last_membership = membership.load<uint64_t>(tiles - 1);
    const Row used = rows_ & 63;
    const Row max_quotient = (rows_ - 1) / stride_;
    const bool valid = ranks.load<uint32_t>(0) == 0 &&
                       Row{ranks.load<uint32_t>(tiles - 1)} + __builtin_popcountll(last_membership) == samples &&
                       (used == 0 || (last_membership >> used) == 0) &&
                       sampled_eight(sentinel_) && (rows_ == 1 || !sampled_eight(before_sentinel_)) &&
                       std::all_of(pieces.begin(), pieces.begin() + parts, [max_quotient](const Piece &piece) {
                           return piece.rank_errors == 0 && piece.largest_quotient <= max_quotient;
                       });
    if (!valid)
        // Preserve the original order and diagnostics for malformed semantic data.
        validate_sample_directory();
    return true;
}

void TextSamples::write_sidecar(const std::string &path, const ReferenceStamps &stamps,
                               const ReferenceFingerprint &source) const
{
    static_assert(std::is_trivially_copyable<DiskHeader>::value && sizeof(DiskHeader) == 520,
                  "fixed sample sidecar header");
    require(rows_ > 0 && source_sizes_match(source, rows_), "reference sizes disagree with text samples");
    DiskHeader header{};
    header.magic = text_magic;
    header.version = version;
    header.endian = endian;
    header.bytes = sizeof(header);
    header.flags = (wide_samples() ? wide_samples_flag : 0) |
                   (sections_[2].bytes ? relative_ranks_flag : 0);
    header.rows = rows_;
    header.sentinel = sentinel_;
    header.before_sentinel = before_sentinel_;
    header.legacy_cutoff = legacy_cutoff_;
    header.first_at_one = first_at_one_;
    header.tile_rows = 1u << tile_shift;
    header.directory_rows = 1u << directory_shift;
    header.sample_stride = stride_;
    header.stamps = stamps;
    header.source_sizes = source.sizes;
    header.source_crcs = source.checksums;
    std::array<const void *, 4> data;
    std::array<uint64_t, 4> lengths;
    for (size_t i = 0; i < sections_.size(); ++i) {
        data[i] = sections_[i].data;
        lengths[i] = sections_[i].bytes;
    }
    publish(path, header, data, lengths, true);
}

TextSamples TextSamples::read_sidecar(const std::string &path, const ReferenceStamps &stamps,
                                      Row rows, Row sentinel, TextSampleLoadTimes &times,
                                      const ReferenceFingerprint *full_source, TextSampleIO io,
                                      const std::string *prefix, int threads)
{
    require(io.workers >= 1 && io.workers <= max_text_io_workers, "text-sample I/O worker count must be 1 to 8");
    OpenFile file(path);
    const int fd = file.get();
    struct stat metadata;
    require(fstat(fd, &metadata) == 0, "cannot stat opened text-sample sidecar");
    const FileStamp opened_stamp = stamp(metadata);
    const auto file_bytes = metadata.st_size;
    DiskHeader header{};
    pread_exact(fd, &header, sizeof(header), 0);
    require(header.magic == text_magic && header.version == version && header.endian == endian &&
            header.bytes == sizeof(header) && header.tile_rows == (1u << tile_shift) &&
            header.directory_rows == (1u << directory_shift) &&
            (header.sample_stride == 4 || header.sample_stride == 8) &&
            (header.flags & ~(wide_samples_flag | relative_ranks_flag)) == 0 &&
            header.reserved == 0 && header.reserved_tail == 0, "unsupported text-sample format");
    require(header.header_crc == checksum(&header, offsetof(DiskHeader, header_crc)),
            "incorrect text-sample header checksum");
    const ReferenceFingerprint source{header.source_sizes, header.source_crcs};
    // The identity of each index file, or else its size and CRC-32 (after a copy, or on another node).
    require(header.stamps == stamps ||
            (prefix && reference_binding_matches("text-sa", *prefix, header.stamps, stamps, source, threads)),
            "text-sample sidecar belongs to a different reference file set");
    require(!full_source || source == *full_source, "text-sample source checksum mismatch");
    require(rows > 0 && rows <= max_legacy_rows && rows == header.rows && sentinel < rows &&
            header.sentinel == sentinel && header.legacy_cutoff < rows &&
            (rows == 1 ? header.before_sentinel == rows :
                header.before_sentinel < rows && header.before_sentinel != sentinel) &&
            header.first_at_one < 4 && source_sizes_match(source, rows), "invalid text-sample bounds");
    for (size_t i = 0; i < stamps.size(); ++i)
        require(stamps[i][2] == source.sizes[i], "text-sample source sizes disagree");

    const bool wide = header.flags & wide_samples_flag;
    const bool relative = header.flags & relative_ranks_flag;
    const Row max_sample = (rows - 1) / header.sample_stride;
    require((wide || max_sample <= UINT32_MAX) && (relative || max_sample < UINT32_MAX),
            "text-sample width is insufficient");
    const Row tiles = (rows - 1) / header.tile_rows + 1;
    const Row blocks = (rows - 1) / header.directory_rows + 1;
    const Row samples = (rows - 1) / header.sample_stride + 1;
    const std::array<uint64_t, 4> lengths = {
        tiles * (header.sample_stride == 8 ? sizeof(uint64_t) : sizeof(ResidueTile)), tiles * sizeof(uint32_t),
        (relative ? blocks : 0) * sizeof(Row), samples * (wide ? sizeof(Row) : sizeof(uint32_t))
    };
    uint64_t cursor = sizeof(header);
    for (size_t i = 0; i < lengths.size(); ++i) {
        const auto &section = header.sections[i];
        require(section.offset == align_section(cursor) && section.length == lengths[i] &&
                section.reserved == 0, "invalid text-sample section geometry");
        cursor = section.offset + lengths[i];
    }
    require(file_bytes == static_cast<std::streamoff>(cursor), "incorrect text-sample file length");

    TextSamples text;
    text.stride_ = header.sample_stride;
    text.rows_ = rows;
    text.sentinel_ = sentinel;
    text.before_sentinel_ = header.before_sentinel;
    text.legacy_cutoff_ = header.legacy_cutoff;
    text.first_at_one_ = header.first_at_one;
    bool verified = false;
    // A published read-only sidecar is mapped shared, with huge-page advice; otherwise it is copied.
    const bool map_file = io.mode == TextSampleIOMode::Mmap && (metadata.st_mode & 0222) == 0;
    if (io.mode == TextSampleIOMode::Stream) {
        if (text.stride_ == 8)
            read_text_section(fd, header.sections[0], text.sampled_rows_, times);
        else
            read_text_section(fd, header.sections[0], text.residues_, times);
        read_text_section(fd, header.sections[1], text.sample_ranks_, times);
        read_text_section(fd, header.sections[2], text.sample_directory_, times);
        if (wide)
            read_text_section(fd, header.sections[3], text.samples_wide_, times);
        else
            read_text_section(fd, header.sections[3], text.samples_, times);
        text.bind_owned_samples();
    } else if (!map_file && index_thp::requested(index_thp::tsa)) {
        // Huge-page copy: the same bytes as the mapped file, in anonymous memory.
        const size_t bytes = static_cast<size_t>(file_bytes);
        const auto mapping_start = Clock::now();
        auto *data = static_cast<uint8_t *>(index_thp::allocate(index_thp::tsa, bytes));
        text.payload_ = std::shared_ptr<const uint8_t>(data, [](const uint8_t *memory) {
            index_thp::release(const_cast<uint8_t *>(memory));
        });
        times.mapping_seconds = std::chrono::duration<double>(Clock::now() - mapping_start).count();
        auto started = Clock::now();
        require(index_thp::load(fd, 0, data, bytes, static_cast<int>(io.workers)), "truncated or unreadable text-sample sidecar");
        times.payload_seconds = std::chrono::duration<double>(Clock::now() - started).count();
        text.wide_ = wide;
        for (size_t i = 0; i < header.sections.size(); ++i)
            text.sections_[i] = {data + header.sections[i].offset, static_cast<size_t>(header.sections[i].length)};
        const bool joint = io.parallel_verify && io.workers > 1 && header.sample_stride == 8 && header.flags == 0;
        if (joint) {
            started = Clock::now();
            verified = text.try_verify_narrow_samples(header, io.workers);
            times.parallel_verify_seconds = std::chrono::duration<double>(Clock::now() - started).count();
            times.verification = verified ? TextSampleLoadTimes::Verification::Parallel
                                          : TextSampleLoadTimes::Verification::ParallelFallback;
        }
        if (!verified) {
            started = Clock::now();
            checksum_chunks(data, bytes, 2u << 20, joint ? 1 : io.workers, header.sections);
            times.checksum_seconds = std::chrono::duration<double>(Clock::now() - started).count();
        }
        require(index_thp::seal(data, bytes), "cannot freeze text-sample payload");
    } else {
        const size_t bytes = static_cast<size_t>(file_bytes);
        const auto mapping_start = Clock::now();
        if (map_file) {
            require(flock(fd, LOCK_SH | LOCK_NB) == 0, "cannot lock text-sample sidecar for mmap");
            require(reference_file_stamp(fd) == opened_stamp, "text-sample sidecar changed before mmap");
        }
        void *base = MAP_FAILED;
        if (map_file) {
            const auto shared = index_shared::map(fd, 0, bytes, index_shared::huge_advice());
            if (shared.base) base = shared.base;
        } else {
            base = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        }
        require(base != MAP_FAILED, "cannot map text-sample payload");
        const int mapped_fd = map_file ? file.release() : -1;
        auto *data = static_cast<uint8_t *>(base);
        text.payload_ = std::shared_ptr<const uint8_t>(data, [bytes, mapped_fd](const uint8_t *memory) {
            munmap(const_cast<uint8_t *>(memory), bytes);
            if (mapped_fd >= 0)
                close(mapped_fd);
        });
        times.mapping_seconds = std::chrono::duration<double>(Clock::now() - mapping_start).count();

        const auto page_size = sysconf(_SC_PAGESIZE);
        constexpr size_t chunk_bytes = 2u << 20;
        require(page_size > 0 && chunk_bytes % page_size == 0, "unsupported host page size");
        const size_t chunks = (bytes - 1) / chunk_bytes + 1;
        auto started = Clock::now();
        parallel_chunks(chunks, io.workers, [&](size_t chunk) {
            index_shared::Interleave interleave;
            const size_t from = chunk * chunk_bytes;
            const size_t to = std::min(from + chunk_bytes, bytes);
            auto *pages = static_cast<volatile uint8_t *>(base);
            for (size_t at = from; at < to; at += page_size) {
                if (map_file)
                    static_cast<void>(pages[at]);
                else
                    pages[at] = 0;
            }
        });
        times.first_touch_seconds = std::chrono::duration<double>(Clock::now() - started).count();

        if (!map_file) {
            started = Clock::now();
            parallel_chunks(chunks, io.workers, [&](size_t chunk) {
                const size_t from = chunk * chunk_bytes;
                pread_exact(fd, data + from, std::min(chunk_bytes, bytes - from), from);
            });
            require(mprotect(base, bytes, PROT_READ) == 0, "cannot freeze text-sample payload");
            times.payload_seconds = std::chrono::duration<double>(Clock::now() - started).count();
        }
        text.wide_ = wide;
        for (size_t i = 0; i < header.sections.size(); ++i)
            text.sections_[i] = {data + header.sections[i].offset, static_cast<size_t>(header.sections[i].length)};
        const bool joint = io.parallel_verify && map_file && io.workers > 1 &&
                           header.sample_stride == 8 && header.flags == 0;
        if (joint) {
            started = Clock::now();
            verified = text.try_verify_narrow_samples(header, io.workers);
            times.parallel_verify_seconds = std::chrono::duration<double>(Clock::now() - started).count();
            times.verification = verified ? TextSampleLoadTimes::Verification::Parallel
                                          : TextSampleLoadTimes::Verification::ParallelFallback;
        }
        if (!verified) {
            started = Clock::now();
            checksum_chunks(data, bytes, chunk_bytes, joint ? 1 : io.workers, header.sections);
            times.checksum_seconds = std::chrono::duration<double>(Clock::now() - started).count();
        }
    }
    const auto validation_start = Clock::now();
    if (!verified)
        text.validate_sample_directory();
    require(reference_file_stamp(fd) == opened_stamp, "text-sample sidecar changed while loading");
    times.validation_seconds = std::chrono::duration<double>(Clock::now() - validation_start).count();
    return text;
}

} // namespace paired_fm
