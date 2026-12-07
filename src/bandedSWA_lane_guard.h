#pragma once

// Lane-independence certificate for stock bwa-mem2's banded extension. Under
// default scoring, a lane for which lane_guard() returns true gets the same six
// outputs in every SIMD group of the stock K-bit kernels (with F[ncol] zeroed),
// whatever its co-lanes, slot, padding and buffer history. Sequences hold
// symbols 0..4.
#include <algorithm>
#include <cstdint>
#include <vector>

namespace lane_x {

inline int wrapk(int bits, long v) { return bits == 8 ? int(int8_t(v)) : int(int16_t(v)); }

struct LaneGuardScratch {
    std::vector<int32_t> h, e;
};

inline bool lane_guard(int bits, int w, int zdrop, int R, int Q, int h0, const uint8_t *ref, const uint8_t *qry,
                    LaneGuardScratch &s)
{
    const int T = bits == 8 ? 127 : 32767;
    const long umax = bits == 8 ? 255 : 65535;
    if (w < 1) return false;   // the theorem's band domain, before any early success
    if (zdrop < 1 || zdrop > T) return false;
    if (R < 0 || Q < 0 || R > T || Q > T || h0 < 0 || h0 > T) return false;
    if (R == 0) return true;
    if (Q < 1 || h0 + std::min(R, Q) > T) return false;
    const int kf = std::min(R - 1, w + 1);
    if (kf >= 1 && h0 - 6 - kf < -T - 1) return false;
    const int b = std::min(w, Q);   // band_ksw == band_vector at default scoring for Q >= 1
    if (Q + b > umax || R + b > umax || b > T + 1) return false;
    if (h0 <= w + 8) return true;                 // not sensitive
    if (Q >= w + 3) return false;
    if (bits == 8 && Q <= w + 1) return true;
    const int last_row = std::min(R - 2, Q + b - 2);
    // S2'
    {
        const int n = std::min(R, Q);
        long M = h0;
        bool ok = true;
        for (int t = 0; t < n && ok; ++t) {
            const int r = ref[t], q = qry[t];
            M += (r == 4 || q == 4) ? -1 : r == q ? 1 : -4;
            if (M <= 0) ok = false;
            else if (t <= last_row && t < Q - 1) {
                const int col = (t == 0 && Q == w + 2) ? Q - 2 : Q - 1;
                if (col > t && M - 7 - (col - 1 - t) <= 0) ok = false;
            }
        }
        if (ok && last_row >= Q && n == Q && M - 7 - (last_row - Q) <= 0) ok = false;
        if (ok) return true;
    }
    // probe: R_K with the narrowing rows checked for RN as they occur
    if (int(s.h.size()) < Q + 1) s.h.resize(Q + 1), s.e.resize(Q + 1);
    int32_t *eh_h = s.h.data(), *eh_e = s.e.data();
    eh_h[0] = h0;
    eh_e[0] = 0;
    for (int j = 1; j <= Q; ++j) eh_h[j] = std::max(eh_h[j - 1] - (j == 1 ? 7 : 1), 0), eh_e[j] = 0;
    int max = h0, max_i = -1, max_j = -1, gscore = -1;
    int beg = 0, end = Q;
    int pending = -1;   // p of a narrowing at the previous row, else -1
    for (int i = 0; i < R; ++i) {
        int f = 0, h1, m = 0, mj = -1, j;
        if (beg < i - b) beg = i - b;
        if (end > i + b + 1) end = i + b + 1;
        if (end > Q) end = Q;
        const int Bi = beg, Ei = end;
        h1 = beg == 0 ? std::max(h0 - (7 + i), 0) : 0;
        const int rr = ref[i];
        for (j = beg; j < end; ++j) {
            int h, M = eh_h[j], e = eh_e[j];
            eh_h[j] = h1;
            const int q = qry[j];
            M = M ? M + ((rr == 4 || q == 4) ? -1 : rr == q ? 1 : -4) : 0;
            h = M > e ? M : e;
            h = h > f ? h : f;
            h1 = h;
            mj = m > h ? mj : j;
            m = m > h ? m : h;
            int t = M - 7;
            t = t > 0 ? t : 0;
            e -= 1;
            e = e > t ? e : t;
            eh_e[j] = e;
            f -= 1;
            f = f > t ? f : t;
        }
        eh_h[end] = h1;
        eh_e[end] = 0;
        if (j == Q) gscore = gscore > h1 ? gscore : h1;
        if (pending >= 0) {   // RN: H(i, p+1) <= 1, the last cell of this row when its range is [beg, p+2)
            const int c = (end == pending + 2 && beg <= pending + 1) ? h1 : 0;
            if (c > 1) return false;
            pending = -1;
        }
        if (m == 0) break;
        if (m > max) {
            max = m, max_i = i, max_j = mj;
        } else {
            const int ti = wrapk(bits, (i + 1) - (max_i + 1)), tj = wrapk(bits, (mj + 1) - (max_j + 1));
            const int d = ti > tj ? wrapk(bits, ti - tj) : wrapk(bits, tj - ti);
            if (wrapk(bits, wrapk(bits, max - m) - d) > wrapk(bits, zdrop)) break;
        }
        for (j = beg; j < end && eh_h[j] == 0 && eh_e[j] == 0; ++j)
            ;
        beg = j;
        for (j = end; j >= beg && eh_h[j] == 0 && eh_e[j] == 0; --j)
            ;
        const int p = j;
        end = j + 2 < Q ? j + 2 : Q;
        if (i <= last_row && end < std::min(Q, i + 2 + b)) {
            if (gscore < 1) return false;
            pending = p;
        }
        if (pending < 0) {
            // No later row can narrow: none has a successor, or the vertical gap
            // down column Q-1 keeps H(r, Q-1) > 0 for every r <= last_row (Lemma 10's argument).
            if (i >= last_row) return true;
            if (Ei == Q && Bi <= Q - 1 && eh_e[Q - 1] - (last_row - i - 1) > 0) return true;
        }
    }
    return true;
}

}  // namespace lane_x
