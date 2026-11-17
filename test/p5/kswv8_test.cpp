// kswv512_u8 (p6 fast DP: 4 rows per pass, int8 G domain, column-mask qe) vs
// stock kswv (upstream 97978f9, renamed kswv_stock) on random batches:
// several scoring/gap settings, including ones whose scores reach stock's
// 8-bit ceiling 255 - shift (the fast DP must then recompute the block with
// the exact kernel) and gap penalties too large for the fast DP (exact path
// only); both phases; mixed lengths 0-1500 x 1-249, N bases, dummy/padding
// lanes, empty windows; one persistent object per setting across changing
// batch sizes against a fresh stock object per batch. Every kswr_t field of
// every lane must match. A third of the batches run the mem_sam_pe_batch flow
// (phase 0, real reversal, phase 1 on the phase-0 results), and every setting
// must fill tb/qb in phase 1 (settings that reach the 8-bit ceiling: also at
// scores >= 200). Deterministic cases: fallback threshold boundaries, phase 1
// at the ceiling (score 252, XSTOP|252), XSTOP exits and a ceiling crossing
// in speculative rows at every position within a 4-row pass, and the uint8
// wrap of the qe column counter. Also checks the transposed SoA fill
// (kswv_soa::fill64) byte for byte against the scalar fill.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <random>
#include <vector>
#include <memory>
#include <algorithm>
#include "kswv.h"
#include "kswv_stock_decl.h"
uint64_t prof[10][112];

struct Batch { std::vector<SeqPair> sp; std::vector<uint8_t> ref, qer; int maxR, maxQ; };

static void mk(Batch &B, std::mt19937_64 &g, int n, int shape, int phase1, int ma) {
    B.sp.assign(n + 1024, SeqPair()); B.ref.clear(); B.qer.clear(); B.maxR = B.maxQ = 0;
    for (int i = 0; i < n; ++i) {
        int l2, l1;
        switch (shape) {
        case 0: l2 = 151; l1 = 1362; break;                                 // rescue window shape
        // empty windows (len1 0) only next to a non-empty lane of the same 64-lane
        // block: a block whose longest window is 0 makes stock store rowMax[-1]
        // (heap UB; kswv_test runs that case on the new code only, under ASan)
        case 1: l2 = 1 + g() % 249; l1 = (i % 64 && g() % 50 == 0) ? 0 : 1 + g() % 1500; break;
        case 2: l2 = 1 + g() % 249; l1 = 1 + g() % 40; break;              // short windows
        default: l2 = 200 + g() % 50; l1 = 300 + g() % 600; break;         // long queries (8-bit ceiling)
        }
        std::vector<uint8_t> q(l2), r(l1);
        int nq = g() % 3 == 0 ? 30 : 400, nr = g() % 3 == 0 ? 40 : 600;
        for (auto &x : q) x = (g() % nq == 0) ? 4 : g() % 4;
        for (auto &x : r) x = (g() % nr == 0) ? 4 : g() % 4;
        if (l1 > 0 && g() % 4) {   // plant a (mostly) matching copy of the query
            int off = l1 > l2 ? (int)(g() % (l1 - l2 + 1)) : 0, err = g() % 3 ? 20 : 1000000;
            for (int k = 0; k < l2 && off + k < l1; ++k) r[off + k] = (g() % err == 0) ? g() % 4 : q[k];
        }
        SeqPair &s = B.sp[i]; memset(&s, 0, sizeof s);
        s.idr = B.ref.size(); s.idq = B.qer.size(); s.len1 = l1; s.len2 = l2; s.regid = s.id = i;
        int minsc = g() % 2 ? 19 : (int)(g() % (l2 * ma + 40));
        s.h0 = KSW_XSUBO | KSW_XSTART | KSW_XBYTE | minsc;
        if (g() % 8 == 0) s.h0 = KSW_XSTART | KSW_XBYTE;                   // no minsc
        if (phase1) s.h0 = KSW_XSTOP | (int)(g() % (l2 * ma + 20));
        B.ref.insert(B.ref.end(), r.begin(), r.end()); B.qer.insert(B.qer.end(), q.begin(), q.end());
        B.maxR = std::max(B.maxR, l1); B.maxQ = std::max(B.maxQ, l2);
    }
    // padding-lane garbage that the wrappers do not reset (h0 of lanes >= n)
    for (int i = n; i < n + 64; ++i) B.sp[i].h0 = (int)g();
    B.ref.resize(B.ref.size() + 4096); B.qer.resize(B.qer.size() + 4096);
}

// kswv_soa::fill64 (register-transposed SoA fill) vs the scalar fill it replaces
static int test_fill(std::mt19937_64 &g, int iters) {
    long bytes = 0;
    for (int it = 0; it < iters; ++it) {
        int maxl = (it % 3 == 0) ? 1 + g() % 70 : 1 + g() % 1500;
        std::vector<std::vector<uint8_t>> seq(64);
        const uint8_t *src[64]; int32_t len[64], dend[64];
        int mapN = g() % 2, useD = g() % 2, maxend = 0;
        for (int j = 0; j < 64; ++j) {
            len[j] = (g() % 9 == 0) ? 0 : (int)(g() % (maxl + 1));
            dend[j] = (len[j] + 15) / 16 * 16 + (g() % 4 == 0 ? (int)(g() % 40) : 0);
            maxend = std::max(maxend, useD ? dend[j] : len[j]);
            seq[j].resize(len[j]);                       // exact size: any overread is out of bounds
            for (auto &x : seq[j]) x = (g() % 7 == 0) ? 4 : (uint8_t)(g() % 6 == 0 ? g() : g() % 4);
            src[j] = len[j] ? seq[j].data() : NULL;
        }
        int nrows = maxend + (int)(g() % 5);
        if (it % 5 == 0) nrows = (int)(g() % (maxend + 2));   // truncated
        size_t cap = (size_t)(nrows + 70) * 64;
        uint8_t *a = (uint8_t *)_mm_malloc(cap, 64), *b = (uint8_t *)_mm_malloc(cap, 64);
        memset(a, 0xA5, cap); memset(b, 0xA5, cap);
        for (int k = 0; k < nrows; ++k) for (int j = 0; j < 64; ++j) {
            uint8_t c = 0xFF;
            if (k < len[j]) { c = src[j][k]; if (mapN && c == 4) c = 8; }
            else if (useD && k < dend[j]) c = 5;
            a[(size_t)k * 64 + j] = c;
        }
        kswv_soa::fill64(b, nrows, src, len, useD ? dend : NULL, mapN, 8);
        if (memcmp(a, b, cap)) {
            for (size_t x = 0; x < cap; ++x) if (a[x] != b[x]) {
                printf("FAIL fill64 it %d: row %zu lane %zu: scalar %d transposed %d (nrows %d)\n", it, x / 64, x % 64, a[x], b[x], nrows);
                break;
            }
            return 1;
        }
        bytes += (long)nrows * 64;
        _mm_free(a); _mm_free(b);
    }
    printf("  SoA fill (64x64 register transpose) identical to the scalar fill (%d batches, %ld bytes)\n", iters, bytes);
    return 0;
}

struct Set { int od, ed, oi, ei, ma, mm; int expect; };   // expect: 0 no reruns, 1 reruns, 2 fast DP off

static void revseq(int l, uint8_t *s) { for (int i = 0; i < l >> 1; ++i) std::swap(s[i], s[l - 1 - i]); }

static int cmp_lanes(const char *what, const Set &S, int it, int ph, int n, const std::vector<kswr_t> &a1, const std::vector<kswr_t> &a2) {
    for (int i = 0; i < n; ++i) if (memcmp(&a1[i], &a2[i], sizeof(kswr_t))) {
        printf("FAIL %s set {%d,%d,%d,%d,%d,%d} it %d lane %d phase %d: stock %d %d %d %d %d %d %d / new %d %d %d %d %d %d %d\n",
               what, S.od, S.ed, S.oi, S.ei, S.ma, S.mm, it, i, ph,
               a1[i].score, a1[i].te, a1[i].qe, a1[i].score2, a1[i].te2, a1[i].tb, a1[i].qb,
               a2[i].score, a2[i].te, a2[i].qe, a2[i].score2, a2[i].te2, a2[i].tb, a2[i].qb);
        return 1;
    }
    return 0;
}

/* mem_sam_pe_batch() for the 8-bit lanes: phase 0, then for every lane that
 * passes the minsc test h0 = XSTOP | score, len2 = qe + 1, the first qe + 1
 * query and te + 1 reference bases reversed in place, then phase 1 on the
 * same aln entries (fills tb/qb where the phase-1 score equals the incoming
 * one). Stock: a fresh object per call; new: the persistent object. */
static int flow8(const Set &S, kswv &N, Batch &B, int n, int it, long &tbUpd, long &tbUpdHi) {
    int R = std::max(B.maxR, MAX_SEQ_LEN_REF_SAM), Q = std::max(B.maxQ, MAX_SEQ_LEN_QER_SAM);
    std::vector<kswr_t> a1(n + 64), a2;
    for (auto &x : a1) { x = g_defr; x.tb = x.qb = -1; }
    a2 = a1;
    std::vector<SeqPair> p1 = B.sp, p2 = B.sp;
    { kswv_stock K(S.od, S.ed, S.oi, S.ei, S.ma, S.mm, 1, R, Q);
      K.getScores8(p1.data(), B.ref.data(), B.qer.data(), a1.data(), n, 1, 0); }
    N.getScores8(p2.data(), B.ref.data(), B.qer.data(), a2.data(), n, 1, 0);
    if (cmp_lanes("flow phase 0", S, it, 0, n, a1, a2)) return 1;
    std::vector<SeqPair> q(n + 1024, SeqPair());
    int pos = 0;
    for (int i = 0; i < n; ++i) {
        SeqPair sp = B.sp[i]; const kswr_t &r = a2[sp.regid]; int xtra = sp.h0;
        if ((xtra & KSW_XSTART) == 0 || ((xtra & KSW_XSUBO) && r.score < (xtra & 0xffff))) continue;
        sp.h0 = KSW_XSTOP | r.score; sp.len2 = r.qe + 1;
        revseq(r.qe + 1, B.qer.data() + sp.idq); revseq(r.te + 1, B.ref.data() + sp.idr);
        q[pos++] = sp;
    }
    for (int i = pos; i < pos + 64; ++i) q[i].h0 = B.sp[n + (i - pos)].h0;   // keep padding garbage
    if (pos == 0) return 0;
    int maxQ = 0; for (int i = 0; i < pos; ++i) maxQ = std::max(maxQ, q[i].len2);
    Q = std::max(Q, maxQ);
    std::vector<SeqPair> q1 = q, q2 = q;
    { kswv_stock K(S.od, S.ed, S.oi, S.ei, S.ma, S.mm, 1, R, Q);
      K.getScores8(q1.data(), B.ref.data(), B.qer.data(), a1.data(), pos, 1, 1); }
    N.getScores8(q2.data(), B.ref.data(), B.qer.data(), a2.data(), pos, 1, 1);
    if (cmp_lanes("flow phase 1", S, it, 1, n, a1, a2)) return 1;
    for (int i = 0; i < n; ++i) if (a2[i].tb != -1) { tbUpd++; if (a2[i].score >= 200) tbUpdHi++; }
    return 0;
}

/* Deterministic single batches: lanes given explicitly, padding lanes exit at
 * row 0 (XSTOP | 0), so the block breaks exactly when the real lanes exit. */
struct DL { std::vector<uint8_t> ref, q; int h0; kswr_t a; };
static int det(const char *what, const Set &S, std::vector<DL> &L, int ph, std::vector<kswr_t> &out, long &reruns) {
    Batch B; int n = L.size(); B.sp.assign(n + 1024, SeqPair()); B.maxR = B.maxQ = 0;
    for (int i = 0; i < n; ++i) {
        SeqPair &s = B.sp[i]; memset(&s, 0, sizeof s);
        s.idr = B.ref.size(); s.idq = B.qer.size(); s.len1 = L[i].ref.size(); s.len2 = L[i].q.size(); s.h0 = L[i].h0; s.regid = s.id = i;
        B.ref.insert(B.ref.end(), L[i].ref.begin(), L[i].ref.end()); B.qer.insert(B.qer.end(), L[i].q.begin(), L[i].q.end());
        B.maxR = std::max(B.maxR, s.len1); B.maxQ = std::max(B.maxQ, s.len2);
    }
    for (int i = n; i < n + 64; ++i) B.sp[i].h0 = KSW_XSTOP | 0;
    B.ref.resize(B.ref.size() + 4096); B.qer.resize(B.qer.size() + 4096);
    int R = std::max(B.maxR, MAX_SEQ_LEN_REF_SAM), Q = std::max(B.maxQ, MAX_SEQ_LEN_QER_SAM);
    std::vector<kswr_t> a1(n + 64), a2;
    for (int i = 0; i < n + 64; ++i) { a1[i] = i < n ? L[i].a : g_defr; }
    a2 = a1;
    std::vector<SeqPair> p1 = B.sp, p2 = B.sp;
    kswv_stock K(S.od, S.ed, S.oi, S.ei, S.ma, S.mm, 1, R, Q);
    kswv N(S.od, S.ed, S.oi, S.ei, S.ma, S.mm, 1, R, Q);
    K.getScores8(p1.data(), B.ref.data(), B.qer.data(), a1.data(), n, 1, ph);
    N.getScores8(p2.data(), B.ref.data(), B.qer.data(), a2.data(), n, 1, ph);
    if (cmp_lanes(what, S, 0, ph, n, a1, a2)) return 1;
    out = a2; reruns = N.exactReruns8;
    return 0;
}
static std::vector<uint8_t> rnd(std::mt19937_64 &g, int l) { std::vector<uint8_t> v(l); for (auto &x : v) x = g() % 4; return v; }
// reference = pre random bases, a mismatch guard, the query segment q[b, e), a guard, random tail;
// the guards (base != the neighbouring query base) stop the alignment from extending
static std::vector<uint8_t> plant(std::mt19937_64 &g, const std::vector<uint8_t> &q, int b, int e, int pre, int tail) {
    std::vector<uint8_t> r = rnd(g, pre);
    if (b > 0) for (int k = 1; k <= 8 && b - k >= 0; ++k) r.push_back((q[b - k] + 1 + g() % 3) % 4);
    std::reverse(r.end() - std::min(b, 8), r.end());
    r.insert(r.end(), q.begin() + b, q.begin() + e);
    for (int k = 0; k < 8; ++k) r.push_back(((e + k < (int)q.size() ? q[e + k] : 0) + 1 + g() % 3) % 4);
    std::vector<uint8_t> t = rnd(g, tail); r.insert(r.end(), t.begin(), t.end());
    return r;
}
static DL lane(std::vector<uint8_t> r, std::vector<uint8_t> q, int h0, int score = 0, int te = -1, int qe = -1) {
    DL d; d.ref = r; d.q = q; d.h0 = h0; d.a = g_defr; d.a.tb = d.a.qb = -1;
    d.a.score = score; d.a.te = te; d.a.qe = qe; return d;
}

static int test_det(std::mt19937_64 &g) {
    std::vector<kswr_t> o; long rr;
    const Set D = {6, 1, 6, 1, 1, -4, 0};      // shift 4: ceiling 251
    const Set M2 = {6, 1, 6, 1, 2, -3, 0};     // shift 3: ceiling 252
    const Set M5 = {6, 1, 6, 1, 1, -5, 0};     // shift 5: ceiling 250
    const int P0 = KSW_XSUBO | KSW_XSTART | 19;
    // 1) fallback threshold boundaries: score ceiling-1 (fast DP kept) and ceiling (exact rerun)
    struct { const Set *S; int len, score; long reruns; } tb[] = {
        {&D, 250, 250, 0}, {&D, 251, 251, 1}, {&M5, 249, 249, 0}, {&M5, 250, 250, 1},
        {&M2, 125, 250, 0}, {&M2, 126, 252, 1}, {&M2, 127, 252, 1} };
    for (auto &c : tb) for (int off = 0; off < 4; ++off) {
        std::vector<uint8_t> q = rnd(g, c.len);
        std::vector<DL> L = { lane(plant(g, q, 0, c.len, 40 + off, 30), q, P0) };
        if (det("threshold", *c.S, L, 0, o, rr)) return 1;
        const int want = c.reruns > 0 ? 255 : c.score;   // at the ceiling stock reports 255
        if (o[0].score != want || rr != c.reruns) {
            printf("FAIL threshold case len %d off %d: score %d reruns %ld (expected %d / %ld)\n", c.len, off, o[0].score, rr, want, c.reruns);
            return 1;
        }
    }
    printf("  fallback threshold boundaries OK (ceiling - 1: fast DP; ceiling: exact rerun; 3 shifts, 4 row phases)\n");
    // 2) phase 1 at the ceiling: match 2, mismatch -3, 126 matching bases, incoming
    //    score 252 with XSTOP | 252: exit (endsc and 8-bit overflow) and fallback at
    //    every position within a 4-row pass; tb/qb must be filled
    for (int off = 0; off < 8; ++off) {
        std::vector<uint8_t> q = rnd(g, 126);
        std::vector<DL> L = { lane(plant(g, q, 0, 126, 0, 200), q, KSW_XSTOP | 252, 252, 700, 125) };
        // alignment at the start of the reversed window, shifted by off rows
        std::vector<uint8_t> pre(off); for (int k = 0; k < off; ++k) pre[k] = (q[0] + 1 + k % 3) % 4;
        L[0].ref.insert(L[0].ref.begin(), pre.begin(), pre.end());
        if (det("phase-1 ceiling", M2, L, 1, o, rr)) return 1;
        if (o[0].tb != 700 - (off + 125) || o[0].qb != 0 || rr != 1) {
            printf("FAIL phase-1 ceiling off %d: tb %d qb %d reruns %ld\n", off, o[0].tb, o[0].qb, rr); return 1;
        }
    }
    printf("  phase 1 at the ceiling (score 252, XSTOP|252): tb/qb filled, exact rerun, exit at rows 125..132\n");
    // 3) early exit (XSTOP) below the ceiling at every position within a pass; phase 0 and phase 1
    for (int ph = 0; ph < 2; ++ph) for (int off = 0; off < 8; ++off) for (int k = 60; k < 64; ++k) {
        std::vector<uint8_t> q = rnd(g, 100);
        std::vector<uint8_t> r = plant(g, q, 0, 100, 0, 300);
        std::vector<uint8_t> pre(off); for (int x = 0; x < off; ++x) pre[x] = (q[0] + 1) % 4;
        r.insert(r.begin(), pre.begin(), pre.end());
        std::vector<DL> L = { lane(r, q, KSW_XSTOP | k, k, 900, 99) };
        if (det("early exit", D, L, ph, o, rr)) return 1;
        if (rr != 0 || (ph == 1 && (o[0].tb != 900 - (off + k - 1) || o[0].qb != 99 - (k - 1)))) {
            printf("FAIL early exit ph %d off %d k %d: tb %d qb %d reruns %ld\n", ph, off, k, o[0].tb, o[0].qb, rr); return 1;
        }
    }
    printf("  XSTOP exits at every position within a 4-row pass OK (phase 0 and 1, tb/qb checked)\n");
    // 4) speculative-only ceiling crossing: the lane exits at score 249 (row 248 + off);
    //    later rows of the same pass would reach 250/251 (the ceiling) but are never
    //    processed: no rerun, results as stock
    for (int ph = 0; ph < 2; ++ph) for (int off = 0; off < 4; ++off) {
        std::vector<uint8_t> q = rnd(g, 251);
        std::vector<uint8_t> r = plant(g, q, 0, 251, 0, 100);
        std::vector<uint8_t> pre(off); for (int x = 0; x < off; ++x) pre[x] = (q[0] + 1) % 4;
        r.insert(r.begin(), pre.begin(), pre.end());
        std::vector<DL> L = { lane(r, q, KSW_XSTOP | 249, 249, 1000, 250) };
        if (det("speculative crossing", D, L, ph, o, rr)) return 1;
        if (rr != 0 || (ph == 1 && o[0].tb != 1000 - (off + 248))) {
            printf("FAIL speculative crossing ph %d off %d: tb %d reruns %ld\n", ph, off, o[0].tb, rr); return 1;
        }
    }
    printf("  ceiling reached only in speculative rows past the exit: no rerun, identical\n");
    // 5) qe column counter wrap (uint8): 8-bit lanes with queries over 256 bases,
    //    best alignment ending at query columns 250..270
    {
        std::vector<DL> L;
        for (int e = 250; e <= 270; ++e) {
            std::vector<uint8_t> q = rnd(g, 300);
            L.push_back(lane(plant(g, q, e - 90, e + 1, 50, 50), q, P0));
        }
        if (det("qe wrap", D, L, 0, o, rr)) return 1;
        for (int k = 0; k < (int)L.size(); ++k) if (o[k].qe != ((250 + k) & 255) || o[k].score != 91) {
            printf("FAIL qe wrap lane %d: qe %d score %d (expected %d, 91)\n", k, o[k].qe, o[k].score, (250 + k) & 255); return 1;
        }
    }
    printf("  qe counter wrap OK (query columns 250..270 -> qe 250..255, 0..14, as stock)\n");
    return 0;
}

int main(int argc, char **argv) {
    int iters = argc > 1 ? atoi(argv[1]) : 12000;
    const Set sets[] = {
        {6, 1, 6, 1, 1, -4, 0},      // bwa-mem defaults (o_del+e_del == o_ins+e_ins)
        {5, 2, 7, 1, 1, -4, 0},      // different gap terms
        {20, 1, 5, 3, 1, -4, 0},
        {0, 0, 0, 0, 1, -4, 0},      // zero penalties
        {60, 30, 60, 30, 1, -4, 0},  // o+e = 90, fast DP
        {4, 3, 6, 1, 2, -3, 1},      // match 2: long queries reach 255 - shift
        {6, 1, 6, 1, 3, -1, 1},      // shift 1 (ambig -1 is the minimum)
        {6, 1, 6, 1, 5, -20, 1},     // shift 20, ceiling 235
        {1, 1, 1, 1, 127, -128, 1},  // extremes: shift 128, table entry 255
        {100, 40, 100, 40, 1, -4, 2},// o+e = 140: uint8 penalty, exact DP only
        {100, 30, 6, 1, 1, -4, 2},   // o+e = 130 on the deletion side only
    };
    std::mt19937_64 g(20261117);
    if (test_fill(g, iters / 4 + 1)) return 1;
    if (test_det(g)) return 1;
    long lanes = 0;
    for (const Set &S : sets) {
        std::unique_ptr<kswv> N;
        long setLanes = 0, tbUpd = 0, tbUpdHi = 0;
        for (int it = 0; it < iters / 11 + 1; ++it) {
            int n = 1 + g() % (it % 5 == 0 ? 300 : 140), shape = it % 4, ph = (it / 4) % 2;
            bool flow = it % 3 == 0;   // phase 0 -> reversal -> phase 1, as mem_sam_pe_batch
            if (S.expect == 1 && it % 2) shape = 3;
            Batch B; mk(B, g, n, shape, flow ? 0 : ph, S.ma);
            if (!N || !N->fits(B.maxR, B.maxQ + 16))
                N.reset(new kswv(S.od, S.ed, S.oi, S.ei, S.ma, S.mm, 1, std::max(B.maxR, MAX_SEQ_LEN_REF_SAM), MAX_SEQ_LEN_QER_SAM));
            setLanes += n;
            if (flow) { if (flow8(S, *N, B, n, it, tbUpd, tbUpdHi)) return 1; continue; }
            // direct call with random incoming aln entries (phase 1: any score 0..255)
            std::vector<kswr_t> a1(n + 64), a2;
            for (int i = 0; i < n + 64; ++i) {
                a1[i] = g_defr; a1[i].score = g() % 256; a1[i].te = g() % 1500; a1[i].qe = g() % 250;
            }
            a2 = a1;
            std::vector<SeqPair> p1 = B.sp, p2 = B.sp;
            kswv_stock K(S.od, S.ed, S.oi, S.ei, S.ma, S.mm, 1, B.maxR, B.maxQ);
            K.getScores8(p1.data(), B.ref.data(), B.qer.data(), a1.data(), n, 1, ph);
            N->getScores8(p2.data(), B.ref.data(), B.qer.data(), a2.data(), n, 1, ph);
            if (cmp_lanes("direct", S, it, ph, n, a1, a2)) return 1;
        }
        bool ok = S.expect == 0 ? (N->fast8 && N->exactReruns8 == 0) :
                  S.expect == 1 ? (N->fast8 && N->exactReruns8 > 0) : !N->fast8;
        printf("  set {%d,%d,%d,%d,%d,%d}: %ld lanes identical, fast DP %s, exact reruns %lu, phase-1 tb/qb fills %ld (score >= 200: %ld)\n",
               S.od, S.ed, S.oi, S.ei, S.ma, S.mm, setLanes, N->fast8 ? "on" : "off", (unsigned long)N->exactReruns8, tbUpd, tbUpdHi);
        if (!ok) { printf("FAIL: unexpected fast-DP/rerun state for this setting\n"); return 1; }
        // match 127: every match saturates (score 255), so phase 1 never fills tb/qb (stock too);
        // high-score fills are required where they are common (match 2 and match 5)
        if ((S.ma != 127 && tbUpd == 0) || ((S.ma == 2 || S.ma == 5) && tbUpdHi == 0)) { printf("FAIL: phase-1 tb/qb fills not exercised for this setting\n"); return 1; }
        lanes += setLanes;
    }
    printf("kswv8_test OK (%ld lanes)\n", lanes);
    return 0;
}
