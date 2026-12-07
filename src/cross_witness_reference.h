#ifndef BWAOPT_CROSS_WITNESS_REFERENCE_H
#define BWAOPT_CROSS_WITNESS_REFERENCE_H
#include <atomic>
#include <cstdint>

class FMI_search;

namespace cross_witness {

struct Reference {
    const FMI_search *owner;
    const uint8_t *text;
    uint64_t length;
    const uint8_t *packed;
};
inline std::atomic<const Reference *> active_reference{nullptr};

inline const Reference *reference(const FMI_search *owner)
{
    const auto *view = active_reference.load(std::memory_order_acquire);
    return view && view->owner == owner ? view : nullptr;
}

} // namespace cross_witness
#endif
