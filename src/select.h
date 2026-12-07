#pragma once
#include <climits>
#include "utils.h"

namespace pair_selection {
struct Result {
    pair64_t best;
    int sub, n_sub;
};

inline bool less(pair64_t a, pair64_t b)
{
    return a.x < b.x || (a.x == b.x && a.y < b.y);
}

inline int score(pair64_t c) { return static_cast<int>(c.x >> 32); }

// Called on a nonempty original candidate vector, whose scores came from
// nonnegative int q. The runner-up contributes only its score.
inline Result choose(const pair64_t *candidates, size_t count, int tolerance)
{
    Result result{candidates[0],0,0};
    if (count == 1) return result;
    for (size_t i = 1; i < count; ++i) {
        const pair64_t candidate = candidates[i];
        if (less(result.best, candidate)) {
            result.sub = score(result.best);
            result.best = candidate;
        } else {
            const int q = score(candidate);
            if (q > result.sub) result.sub = q;
        }
    }
    // Skip exactly one best occurrence, even with fully duplicate records.
    int close = -(result.sub - score(result.best) <= tolerance);
    for (size_t i = 0; i < count; ++i)
        close += result.sub - score(candidates[i]) <= tolerance;
    result.n_sub = close;
    return result;
}
} // namespace pair_selection
