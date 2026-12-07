#ifndef BWAOPT_PAIRED_FM_INDEX_H
#define BWAOPT_PAIRED_FM_INDEX_H

#include <array>
#include <cstdint>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "FMI_search.h"

namespace paired_fm {

using Row = uint64_t;
using Base = unsigned;

struct Interval {
    Row k, l, size;
};

struct Extension {
    Interval first, second;
};

struct LegacyView {
    Row rows, sentinel;
    std::array<Row, 5> first;
    const CP_OCC *occ;
    const uint32_t *sa_low;
    const int8_t *sa_high;

    Row rank(Row row, Base a) const;
    Base symbol(Row row) const;
    Row lf(Row row) const;
    Row sample(Row row) const;
    Row locate(Row row) const;
    Interval extend(Interval interval, Base a) const;
};

struct ReferenceFingerprint {
    std::array<uint64_t, 5> sizes{};
    std::array<uint32_t, 5> checksums{};

    bool operator==(const ReferenceFingerprint &other) const
    {
        return sizes == other.sizes && checksums == other.checksums;
    }
};

using FileStamp = std::array<uint64_t, 7>;
using ReferenceStamps = std::array<FileStamp, 5>;

// Size and CRC-32 of the five reference components, read on up to `threads` workers (src/index_binding.h).
// With `expected`, each component must have that identity while it is read.
ReferenceFingerprint fingerprint_reference(const std::string &prefix, int threads = 1,
                                           const ReferenceStamps *expected = nullptr);

// True when a sidecar that recorded `recorded` identities and `content` sizes and CRC-32s at build time binds
// to the reference components at prefix, whose identities are now `current`: each component has its recorded
// identity, or else its recorded size and CRC-32 (src/index_binding.h). `sidecar` names it in the log.
bool reference_binding_matches(const char *sidecar, const std::string &prefix, const ReferenceStamps &recorded,
                               const ReferenceStamps &current, const ReferenceFingerprint &content, int threads);

enum class TextSampleIOMode { Stream, Pread, Mmap };

struct TextSampleIO {
    TextSampleIOMode mode = TextSampleIOMode::Mmap;
    unsigned workers = 8;
    bool parallel_verify = true;
};

TextSampleIO text_sample_io_from_env();
const char *text_sample_io_name(TextSampleIOMode mode);

struct TextSampleLoadTimes {
    enum class Verification { Serial, Parallel, ParallelFallback };

    double mapping_seconds = 0;
    double first_touch_seconds = 0;
    double payload_seconds = 0;
    double checksum_seconds = 0;
    double validation_seconds = 0;
    double parallel_verify_seconds = 0;
    Verification verification = Verification::Serial;
};

ReferenceStamps reference_stamps(const std::string &prefix);
FileStamp reference_file_stamp(int descriptor);

class TextSamples {
public:
    TextSamples() = default;
    TextSamples(TextSamples &&) noexcept = default;
    TextSamples &operator=(TextSamples &&) noexcept = default;
    TextSamples(const TextSamples &) = delete;
    TextSamples &operator=(const TextSamples &) = delete;

    struct SegmentBuild {
        unsigned workers = 1;
        Row max_length = 0;
        double mark_seconds = 0;
        double pack_seconds = 0;
        double fill_seconds = 0;
    };

    static TextSamples build(LegacyView legacy, bool force_wide_samples = false);
    static TextSamples build_stride_eight(LegacyView legacy, bool force_wide_samples, SegmentBuild &stats);
    static TextSamples read_sidecar(const std::string &path, const ReferenceStamps &stamps,
                                    Row rows, Row sentinel, TextSampleLoadTimes &times,
                                    const ReferenceFingerprint *full_source = nullptr,
                                    TextSampleIO io = {}, const std::string *prefix = nullptr,
                                    int threads = 1);
    void write_sidecar(const std::string &path, const ReferenceStamps &stamps,
                       const ReferenceFingerprint &source) const;

    static constexpr bool needs_wide_samples(Row rows)
    {
        return rows != 0 && (rows - 1) / 4 > UINT32_MAX;
    }

    static constexpr bool needs_relative_sample_ranks(Row rows)
    {
        return rows != 0 && (rows - 1) / 4 >= UINT32_MAX;
    }

    Row rows() const { return rows_; }
    Row sentinel() const { return sentinel_; }
    Row predecessor_of_sentinel() const { return before_sentinel_; }
    Row legacy_cutoff() const { return legacy_cutoff_; }
    bool wide_samples() const { return wide_; }
    unsigned stride() const { return stride_; }
    size_t locate_bytes() const;
    unsigned residue(Row row) const;
    Row true_position(LegacyView legacy, Row row) const;
#ifdef BWAOPT_REPEAT_PREFIX
    void start_true_position(const LegacyView &legacy, repeat_prefix::TruePositionWalk &walk) const;
    repeat_prefix::LocateResult step_true_position(const LegacyView &legacy,
        repeat_prefix::TruePositionWalk &walk, Row &position) const;
#endif
    Row locate(LegacyView legacy, Row row) const;
    void locate_grouped(LegacyView legacy, const int64_t *rows, const int64_t *slots,
                        size_t count, int64_t *output) const;
    TextSamples stride_eight_ablation(bool force_wide_samples = false) const;

protected:
    struct ResidueTile {
        uint64_t low, high;
    };

    static constexpr unsigned tile_shift = 6;
    static constexpr unsigned directory_shift = 16;

    Row sample_index(Row row) const;
    Row sample_position(Row row, unsigned delta) const;
    Row quotient(Row slot) const;
    void validate_sample_directory() const;
    void bind_owned_samples();

    struct SectionView {
        const uint8_t *data = nullptr;
        size_t bytes = 0;

        template<class T> T load(Row index) const
        {
            T value;
            std::memcpy(&value, data + index * sizeof(T), sizeof(T));
            return value;
        }

        template<class T> const uint8_t *address(Row index) const { return data + index * sizeof(T); }
    };

    std::array<SectionView, 4> sections_;
    std::shared_ptr<const uint8_t> payload_;
    bool wide_ = false;

private:
    struct DiskHeader;
    bool try_verify_narrow_samples(const DiskHeader &header, unsigned workers) const;

protected:

    Row rows_ = 0, sentinel_ = 0, before_sentinel_ = 0, legacy_cutoff_ = 0;
    Base first_at_one_ = 0;
    unsigned stride_ = 4;
    std::vector<ResidueTile> residues_;
    // Relative entries use a separate absolute checkpoint per superblock.
    std::vector<uint32_t> sample_ranks_;
    std::vector<Row> sample_directory_;
    std::vector<uint32_t> samples_;
    std::vector<Row> samples_wide_;
    std::vector<uint64_t> sampled_rows_;
    bool sampled_eight(Row row) const;
    Row slot_eight(Row row) const;
    void locate_grouped_eight(LegacyView legacy, const int64_t *rows, const int64_t *slots,
                              size_t count, int64_t *output) const;
};


class Index : private TextSamples {
public:
    static Index build(LegacyView legacy, bool force_wide_samples = false);
    static Index read_sidecar(const std::string &path, const ReferenceFingerprint &expected, Row max_rows);
    void write_sidecar(const std::string &path, const ReferenceFingerprint &source) const;

    using TextSamples::needs_wide_samples;
    using TextSamples::needs_relative_sample_ranks;
    using TextSamples::rows;
    using TextSamples::sentinel;
    using TextSamples::predecessor_of_sentinel;
    using TextSamples::legacy_cutoff;
    using TextSamples::wide_samples;
    using TextSamples::locate_bytes;
    using TextSamples::residue;

    size_t rank_bytes() const;

    Row rank(Row row, Base a) const;
    Row pair_rank(Row row, Base a, Base b) const;
    Row pair_start(Base a, Base b) const { return pair_start_[a * 4 + b]; }
    Base symbol(Row row) const;
    Row true_position(Row row) const;
    Row locate(Row row) const;
    Row locate_single_lf(Row row) const;

    Interval extend(Interval interval, Base a) const;
    Extension extend_two(Interval interval, Base a, Base b) const;
    Extension extend_two_forward(Interval interval, Base a, Base b) const;

private:
    struct alignas(64) Tile {
        std::array<uint16_t, 16> local;
        std::array<uint64_t, 4> planes;
    };
    static_assert(sizeof(Tile) == 64 && alignof(Tile) == 64, "one cache line");

    struct RankDirectory {
        std::array<Row, 16> pair;
        std::array<Row, 16> pair_greater;
        std::array<Row, 4> first;
        std::array<Row, 4> first_greater;
    };

    struct DiskHeader;
    static RankDirectory summarize(const std::array<Row, 16> &pairs);
    void validate_sidecar() const;

    struct Endpoint {
        Row first, first_greater, pair, pair_greater;
    };

    Endpoint endpoint(Row row, Base a, Base b, bool two) const;
    Row lf(Row row) const;
    Row lf_two(Row row) const;
    std::array<Row, 5> first_{};
    std::array<Row, 16> pair_start_{};
    RankDirectory end_{};
    std::vector<Tile> tiles_;
    std::vector<RankDirectory> directory_;
};

} // namespace paired_fm

#endif
