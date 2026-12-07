#include "packed_locate.h"

#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <utility>

namespace packed_locate {
paired_fm::TextSamples Carrier::bind(const std::shared_ptr<const paired_fm::FullIndex> &owner)
{
    Carrier staging;
    staging.stride_ = packed_positions_backend;
    staging.rows_ = owner->rows();
    staging.sentinel_ = owner->sentinel();
    staging.before_sentinel_ = owner->predecessor_of_sentinel();
    staging.legacy_cutoff_ = owner->legacy_cutoff();
    // The alias points to the actual FullIndex object owned by this control
    // block. FullIndex in turn owns the reviewed read-only mapped section.
    staging.payload_ = Owner(owner, reinterpret_cast<const uint8_t *>(owner.get()));
    return paired_fm::TextSamples(std::move(static_cast<paired_fm::TextSamples &>(staging)));
}

bool requested()
{
    const char *path = std::getenv("BWAOPT_FULL_INDEX");
    return path && *path && std::strcmp(path, "0") != 0;
}

std::unique_ptr<paired_fm::TextSamples> read(FILE *legacy_file, const char *reference, paired_fm::Row rows,
                                            int threads)
{
    const char *path = std::getenv("BWAOPT_FULL_INDEX");
    if (!path || !*path || std::strcmp(path, "0") == 0)
        throw std::runtime_error("mapped packed locate requires a BWAOPT_FULL_INDEX path");
    const std::string prefix(reference);
    const auto stamps = paired_fm::reference_stamps(reference);
    const int fd = fileno(legacy_file);
    if (paired_fm::reference_file_stamp(fd) != stamps[0])
        throw std::runtime_error("reference BWT changed while loading");
    int64_t sentinel = -1;
    const auto bytes = stamps[0][2];
    if (bytes < sizeof(sentinel) ||
        pread(fd, &sentinel, sizeof(sentinel), static_cast<off_t>(bytes - sizeof(sentinel))) != sizeof(sentinel) ||
        sentinel < 0 || static_cast<paired_fm::Row>(sentinel) >= rows)
        throw std::runtime_error("invalid legacy sentinel");
    auto owner = std::make_shared<const paired_fm::FullIndex>(
        paired_fm::FullIndex::map_packed_sidecar(path, stamps, rows, sentinel, threads, &prefix));
    if (paired_fm::reference_stamps(reference) != stamps || paired_fm::reference_file_stamp(fd) != stamps[0])
        throw std::runtime_error("reference changed while loading full index");
    return std::make_unique<paired_fm::TextSamples>(Carrier::bind(owner));
}
} // namespace packed_locate
