#pragma once
#include <stdint.h>

// Internal phase-one byte entry for the producer's linked phase-1 descriptors.
enum class ReverseBandStatus { empty, applied, guard_fallback, stop_fallback, invalid_input };

struct ReverseBandResult {
    ReverseBandStatus status;
    uint64_t vector_cells = 0;
    int packed_groups = 0;
};
