#ifndef BWAOPT_RESCUE_ORIENTATION_SCAN_H
#define BWAOPT_RESCUE_ORIENTATION_SCAN_H

#include <climits>
#include <cstdint>
#include "bwamem.h"

// Return true when no native scan is needed. The caller initializes all four
// skip bits from PES and uses the native scan on a false return.
static inline bool rescue_orientation_scan(int64_t l_pac, int64_t anchor,
                                           const mem_pestat_t pes[4], const mem_alnreg_v *ma,
                                           int skip[4])
{
    const unsigned active = (1u ^ skip[0]) | ((1u ^ skip[1]) << 1)
                          | ((1u ^ skip[2]) << 2) | ((1u ^ skip[3]) << 3);
    if (active == 0) return true;
    if (active & (active - 1)) return false;

    // Keep both distance endpoints and their reflection in signed range.
    if (l_pac <= 0 || l_pac > (INT64_MAX - INT_MAX) / 2) return false;
    const int64_t mirror = 2 * l_pac - 1;
    if (anchor < 0 || anchor > mirror) return false;

    const int r = __builtin_ctz(active);
    const bool increasing = r < 2;
    const int floor = increasing ? 1 : 0;
    const int low = pes[r].low < floor ? floor : pes[r].low;
    const int high = pes[r].high;
    if (high < low) return true;

    int64_t first = increasing ? anchor + low : anchor - high;
    int64_t last = increasing ? anchor + high : anchor - low;
    // Native strand classification uses only the split at l_pac. The same
    // projected half-line also applies after reflecting the opposite strand.
    // Retain native matches for unusual raw coordinates outside [0, 2*l_pac).
    if (anchor < l_pac) {
        if (last >= l_pac) last = l_pac - 1;
    } else if (first < l_pac) {
        first = l_pac;
    }
    if (first > last) return true;

    const bool opposite = r == 1 || r == 2;
    const uint64_t raw_first = opposite ? mirror - last : first;
    const uint64_t span = last - first;
    for (size_t i = 0; i < ma->n; ++i) {
        // Unsigned difference checks the inclusive interval, even across zero.
        if (static_cast<uint64_t>(ma->a[i].rb) - raw_first <= span) {
            skip[r] = 1;
            break;
        }
    }
    return true;
}

#endif
