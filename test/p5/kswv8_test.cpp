// kswv512_u8 (p6 fast DP: 4 rows per pass, int8 G domain, column-mask qe) vs
// stock kswv (upstream 97978f9, renamed kswv_stock) on random batches:
// several scoring/gap settings, including ones whose scores reach stock's
// 8-bit ceiling 255 - shift (the fast DP must then recompute the block with
// the exact kernel) and gap penalties too large for the fast DP (exact path
// only); both phases; mixed lengths 0-1500 x 1-249, N bases, dummy/padding
// lanes, empty windows; one persistent object per setting across changing
// batch sizes against a fresh stock object per batch. Every kswr_t field of
// every lane must match. Also checks the transposed SoA fill (kswv_soa::fill64)
// byte for byte against the scalar fill.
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
    long lanes = 0;
    for (const Set &S : sets) {
        std::unique_ptr<kswv> N;
        long setLanes = 0;
        for (int it = 0; it < iters / 11 + 1; ++it) {
            int n = 1 + g() % (it % 5 == 0 ? 300 : 140), shape = it % 4, ph = (it / 4) % 2;
            if (S.expect == 1 && it % 2) shape = 3;
            Batch B; mk(B, g, n, shape, ph, S.ma);
            std::vector<kswr_t> a1(n + 64), a2;
            for (int i = 0; i < n + 64; ++i) {
                a1[i] = g_defr; a1[i].score = g() % 200; a1[i].te = g() % 1500; a1[i].qe = g() % 250;
            }
            a2 = a1;
            std::vector<SeqPair> p1 = B.sp, p2 = B.sp;
            if (!N || !N->fits(B.maxR, B.maxQ))
                N.reset(new kswv(S.od, S.ed, S.oi, S.ei, S.ma, S.mm, 1, std::max(B.maxR, MAX_SEQ_LEN_REF_SAM), MAX_SEQ_LEN_QER_SAM));
            kswv_stock K(S.od, S.ed, S.oi, S.ei, S.ma, S.mm, 1, B.maxR, B.maxQ);
            K.getScores8(p1.data(), B.ref.data(), B.qer.data(), a1.data(), n, 1, ph);
            N->getScores8(p2.data(), B.ref.data(), B.qer.data(), a2.data(), n, 1, ph);
            for (int i = 0; i < n; ++i) if (memcmp(&a1[i], &a2[i], sizeof(kswr_t))) {
                printf("FAIL set {%d,%d,%d,%d,%d,%d} it %d lane %d phase %d: stock %d %d %d %d %d %d %d / new %d %d %d %d %d %d %d\n",
                       S.od, S.ed, S.oi, S.ei, S.ma, S.mm, it, i, ph,
                       a1[i].score, a1[i].te, a1[i].qe, a1[i].score2, a1[i].te2, a1[i].tb, a1[i].qb,
                       a2[i].score, a2[i].te, a2[i].qe, a2[i].score2, a2[i].te2, a2[i].tb, a2[i].qb);
                return 1;
            }
            setLanes += n;
        }
        bool ok = S.expect == 0 ? (N->fast8 && N->exactReruns8 == 0) :
                  S.expect == 1 ? (N->fast8 && N->exactReruns8 > 0) : !N->fast8;
        printf("  set {%d,%d,%d,%d,%d,%d}: %ld lanes identical, fast DP %s, exact reruns %lu\n", S.od, S.ed, S.oi, S.ei, S.ma, S.mm,
               setLanes, N->fast8 ? "on" : "off", (unsigned long)N->exactReruns8);
        if (!ok) { printf("FAIL: unexpected fast-DP/rerun state for this setting\n"); return 1; }
        lanes += setLanes;
    }
    printf("kswv8_test OK (%ld lanes)\n", lanes);
    return 0;
}
