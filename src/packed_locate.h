#pragma once

#include "full_fm_index.h"
#include <cstdio>
#include <memory>

namespace packed_locate {
// The sampled file readers admit only their real sample strides. This tag
// belongs to an internal, owned TextSamples object, never to an input file.
constexpr unsigned packed_positions_backend = 0;

inline bool is_packed(const paired_fm::TextSamples *samples)
{
    return samples && samples->stride() == packed_positions_backend;
}

inline bool supports_witness(const paired_fm::TextSamples *samples)
{
    return is_packed(samples) || (samples && samples->stride() == 8);
}

// Access the original protected owner as a member of its declared base type.
// Only a real TextSamples value survives construction; no derived object is
// retained behind a pointer to a nonvirtual base.
class Carrier final : public paired_fm::TextSamples {
    using Owner = std::shared_ptr<const uint8_t>;
    static constexpr Owner paired_fm::TextSamples::* owner_member()
    {
        return &Carrier::payload_;
    }

public:
    static paired_fm::TextSamples bind(const std::shared_ptr<const paired_fm::FullIndex> &owner);
    static const paired_fm::FullIndex *view(const paired_fm::TextSamples &base)
    {
        return reinterpret_cast<const paired_fm::FullIndex *>((base.*owner_member()).get());
    }
};

inline const paired_fm::FullIndex *index(const paired_fm::TextSamples *samples)
{
    return is_packed(samples) ? Carrier::view(*samples) : nullptr;
}

bool requested();
std::unique_ptr<paired_fm::TextSamples> read(FILE *legacy_file, const char *reference, paired_fm::Row rows,
                                            int threads);
} // namespace packed_locate
