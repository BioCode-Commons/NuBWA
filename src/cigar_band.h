#pragma once

#include <algorithm>
#include <cstdint>
#include <cstring>

namespace cigar_band {

struct Width {
    int band;
    bool eligible;
};

inline Width narrow(const int8_t *mat, int o_del, int e_del, int o_ins, int e_ins,
                    int qlen, const uint8_t *query, int64_t tlen, const uint8_t *target,
                    int band, bool traceback)
{
    constexpr int limit = 32767;
    static constexpr int8_t default_matrix[] = {
         1, -4, -4, -4, -1,
        -4,  1, -4, -4, -1,
        -4, -4,  1, -4, -1,
        -4, -4, -4,  1, -1,
        -1, -1, -1, -1, -1,
    };
    if (!traceback || o_del != 6 || e_del != 1 || o_ins != 6 || e_ins != 1 ||
        qlen <= 0 || qlen > limit || tlen <= 0 || tlen > limit || band < 0 || band > limit)
        return {band, false};

    const int shortest = std::min(qlen, int(tlen));
    const int difference = std::max(qlen, int(tlen)) - shortest;
    if (band < difference || std::memcmp(mat, default_matrix, sizeof(default_matrix)))
        return {band, false};

    const uint8_t *a = qlen <= tlen ? query : target;
    const uint8_t *b = qlen <= tlen ? target : query;
    int64_t witness = 0;
    if (difference == 0) {
        for (int i = 0; i < shortest; ++i) {
            if (a[i] >= 5 || b[i] >= 5) return {band, false};
            witness += default_matrix[5 * a[i] + b[i]];
        }
    } else {
        for (int i = shortest; i < difference; ++i)
            if (b[i] >= 5) return {band, false};

        // One gap of the necessary length, moved through all possible placements.
        // Start with a gap at the left edge. Each step replaces one paired base.
        int64_t gain = 0, best_gain = 0;
        for (int i = 0; i < shortest; ++i) {
            if (a[i] >= 5 || b[i] >= 5 || b[i + difference] >= 5) return {band, false};
            const int shifted = default_matrix[5 * a[i] + b[i + difference]];
            witness += shifted;
            gain += default_matrix[5 * a[i] + b[i]] - shifted;
            best_gain = std::max(best_gain, gain);
        }
        witness += best_gain - 6 - difference;
    }

    // A path with g gaps of the less common direction and g > 0 has at
    // most shortest-g matches, difference+2*g gap bases and two opens.
    // Every optimal path scores at least witness, including ties.
    const int64_t allowance = std::max<int64_t>(0, (shortest - difference - 12 - witness) / 3);
    return {int(std::min<int64_t>(band, difference + allowance)), true};
}

}
