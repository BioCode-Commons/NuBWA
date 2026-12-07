// Batched mate-rescue SW: NuBWA kswv (src/kswv.cpp) vs stock kswv (upstream 97978f9,
// compiled from `git show 97978f9:src/kswv.cpp` with the class renamed kswv_stock).
// The flow mirrors mem_sam_pe_batch(): 8-bit and 16-bit phase 0, phase-1 inputs
// derived from the phase-0 results (XSTOP, reversed sequences), one persistent NuBWA
// object reused across batches of changing sizes (re-created only when it does
// not fit, as in bwamem_pair.cpp) against a fresh stock object per batch.
// Boundary windows: reference lengths around 32767/65536, where stock narrows
// nrow to int16_t. Where stock stays in bounds the results must match; where
// stock is out of bounds (nrow <= 0, wrapped score2 bound) only NuBWA is run (build
// this test with -fsanitize=address to check those).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <random>
#include <vector>
#include <memory>
#include "kswv.h"
#include "kswv_stock_decl.h"
uint64_t prof[10][112];

struct Pair { std::vector<uint8_t> ref, qer; int h0; };
struct Batch { std::vector<SeqPair> sp; std::vector<uint8_t> ref, qer; int pcnt, pcnt8, maxR, maxQ; };

static void revseq(int l, uint8_t *s) { for (int i = 0; i < l>>1; ++i) { uint8_t t = s[i]; s[i] = s[l-1-i]; s[l-1-i] = t; } }

static Batch build(const std::vector<Pair> &P) {
    Batch B; int n = (int)P.size();
    B.sp.assign(n + MAX_LINE_LEN + 1024, SeqPair()); B.maxR = B.maxQ = 0;
    // sort_classify(): 8-bit pairs first, then 16-bit, each in input order
    std::vector<int> ord; for (int k = 0; k < 2; ++k) for (int i = 0; i < n; ++i) if (((P[i].h0 & KSW_XBYTE) != 0) == (k == 0)) ord.push_back(i);
    B.pcnt = n; B.pcnt8 = 0;
    for (int t = 0; t < n; ++t) {
        const Pair &p = P[ord[t]]; SeqPair &s = B.sp[t]; memset(&s, 0, sizeof s);
        s.idr = B.ref.size(); s.idq = B.qer.size(); s.len1 = p.ref.size(); s.len2 = p.qer.size(); s.h0 = p.h0;
        s.regid = t; s.id = s.score = s.seqid = s.gtle = s.tle = s.qle = s.max_off = s.gscore = -1; s.regid = t;
        B.ref.insert(B.ref.end(), p.ref.begin(), p.ref.end()); B.qer.insert(B.qer.end(), p.qer.begin(), p.qer.end());
        if (p.h0 & KSW_XBYTE) B.pcnt8++;
        B.maxR = std::max(B.maxR, (int)p.ref.size()); B.maxQ = std::max(B.maxQ, (int)p.qer.size());
    }
    B.ref.resize(B.ref.size() + 4096); B.qer.resize(B.qer.size() + 4096);
    return B;
}

// mem_sam_pe_batch() (bwamem_pair.cpp), parameterised on the kswv class
template <class K> static void flow(K &w, Batch &B, std::vector<kswr_t> &aln) {
    int64_t pcnt = B.pcnt, pcnt8 = B.pcnt8;
    SeqPair *a = B.sp.data(); uint8_t *ref = B.ref.data(), *qer = B.qer.data();
    aln.assign(pcnt + 64, kswr_t());
    for (int i = 0; i < pcnt; ++i) aln[i].tb = aln[i].qb = -1;
    for (int i = 0; i < pcnt - pcnt8; ++i) a[pcnt + MAX_LINE_LEN - 1 - i] = a[pcnt - i - 1];
    w.getScores8(a, ref, qer, aln.data(), pcnt8, 1, 0);
    w.getScores16(a + pcnt8 + MAX_LINE_LEN, ref, qer, aln.data(), pcnt - pcnt8, 1, 0);
    int pos = 0, pos8 = 0, pos16 = 0;
    for (int i = 0; i < pcnt8; ++i) {
        SeqPair sp = a[i]; kswr_t r = aln[sp.regid]; int xtra = sp.h0;
        if ((xtra & KSW_XSTART) == 0 || ((xtra & KSW_XSUBO) && r.score < (xtra & 0xffff))) continue;
        sp.h0 = KSW_XSTOP | r.score; sp.len2 = r.qe + 1;
        revseq(r.qe + 1, qer + sp.idq); revseq(r.te + 1, ref + sp.idr);
        a[pos++] = sp; pos8++;
    }
    int id = pcnt8 + MAX_LINE_LEN;
    for (int i = 0; i < pcnt - pcnt8; ++i) {
        SeqPair sp = a[i + id]; kswr_t r = aln[sp.regid]; int xtra = sp.h0;
        if ((xtra & KSW_XSTART) == 0 || ((xtra & KSW_XSUBO) && r.score < (xtra & 0xffff))) continue;
        sp.h0 = KSW_XSTOP | r.score; sp.len2 = r.qe + 1;
        revseq(r.qe + 1, qer + sp.idq); revseq(r.te + 1, ref + sp.idr);
        a[pos++] = sp; pos16++;
    }
    w.getScores16(a + pos8, ref, qer, aln.data(), pos16, 1, 1);
    w.getScores8(a, ref, qer, aln.data(), pos8, 1, 1);
}

static Pair mkpair(std::mt19937_64 &g, int l1, int l2, int plant /* -1 none, else ref offset */, int minsc) {
    Pair p; p.qer.resize(l2); p.ref.resize(l1);
    for (auto &x : p.qer) x = (g() % 60 == 0) ? 4 : g() % 4;
    for (auto &x : p.ref) x = (g() % 90 == 0) ? 4 : g() % 4;
    if (plant >= 0) for (int k = 0; k < l2 && plant + k < l1; ++k) p.ref[plant + k] = (g() % 25 == 0) ? g() % 4 : p.qer[k];
    p.h0 = KSW_XSUBO | KSW_XSTART | (l2 < 250 ? KSW_XBYTE : 0) | minsc;
    return p;
}

static int g_lanes = 0;
// persistent NuBWA object, re-created only when it does not fit (bwamem_pair.cpp)
static std::unique_ptr<kswv> nubwa_kswv;
static kswv &nubwa_obj(int maxR, int maxQ) {
    if (!nubwa_kswv || !nubwa_kswv->fits(maxR, maxQ))
        nubwa_kswv.reset(new kswv(6, 1, 6, 1, 1, -4, 1, std::max(maxR, MAX_SEQ_LEN_REF_SAM), std::max(maxQ, MAX_SEQ_LEN_QER_SAM)));
    return *nubwa_kswv;
}

static std::vector<kswr_t> g_last;
static int compare(const std::vector<Pair> &P, const char *what, int stock_too) {
    Batch B1 = build(P), B2 = B1;
    std::vector<kswr_t> a1, a2;
    flow(nubwa_obj(B2.maxR, B2.maxQ), B2, a2);
    g_last = a2;
    g_lanes += B1.pcnt;
    if (!stock_too) return 0;
    kswv_stock S(6, 1, 6, 1, 1, -4, 1, B1.maxR, B1.maxQ);
    flow(S, B1, a1);
    if (memcmp(a1.data(), a2.data(), B1.pcnt * sizeof(kswr_t)) || B1.ref != B2.ref || B1.qer != B2.qer) {
        for (int i = 0; i < B1.pcnt; ++i) if (memcmp(&a1[i], &a2[i], sizeof(kswr_t))) {
            printf("FAIL %s lane %d: stock %d %d %d %d %d %d %d / NuBWA %d %d %d %d %d %d %d\n", what, i,
                   a1[i].score, a1[i].te, a1[i].qe, a1[i].score2, a1[i].te2, a1[i].tb, a1[i].qb,
                   a2[i].score, a2[i].te, a2[i].qe, a2[i].score2, a2[i].te2, a2[i].tb, a2[i].qb);
            return 1;
        }
        printf("FAIL %s: sequence buffers differ\n", what); return 1;
    }
    return 0;
}

int main() {
    std::mt19937_64 g(99);
    long batches = 0;
    // 1) random mixed batches: 8-bit and 16-bit, changing sizes (persistent NuBWA object)
    for (int it = 0; it < 600; ++it) {
        int n = 1 + g() % (it % 5 == 0 ? 400 : 140);
        std::vector<Pair> P;
        for (int i = 0; i < n; ++i) {
            int l2 = (g() % 4 == 0) ? 250 + g() % 350 : 15 + g() % 235;
            int l1 = (it % 7 == 0) ? 1 + g() % 60 : 1 + g() % (it % 3 == 0 ? 3000 : 1400);
            int plant = (g() % 3 && l1 > 10) ? (int)(g() % l1) : -1;
            P.push_back(mkpair(g, l1, l2, plant, g() % 2 ? 19 : 30 + g() % 100));
        }
        if (compare(P, "random", 1)) return 1;
        ++batches;
    }
    printf("  random 8/16-bit batches OK (%ld batches, %d lanes, persistent object)\n", batches, g_lanes);

    // 2) boundary reference lengths where stock stays in bounds:
    //    32767 (nrow 32767), 32766, 65535+20 (nrow 20 after narrowing), 98303 (nrow 32767),
    //    alignment planted early so the score2 bound te+val does not wrap.
    int inb[] = {32766, 32767, 65556, 65537, 98303};
    for (int L : inb) for (int l2 : {100, 300}) {
        std::vector<Pair> P;
        P.push_back(mkpair(g, L, l2, 5, 19));
        for (int i = 0; i < 9; ++i) P.push_back(mkpair(g, 200 + g() % 1000, l2 == 100 ? 151 : 300, 50, 19));
        char what[64]; snprintf(what, sizeof what, "boundary L=%d l2=%d", L, l2);
        if (compare(P, what, 1)) return 1;
    }
    printf("  boundary windows where stock is in bounds OK (32766/32767/65537/65556/98303)\n");

    // 3) boundary windows where stock is out of bounds: NuBWA only (run under ASan)
    //    nrow <= 0: 32768 (-32768), 65536 (0), 50000 (negative);
    //    wrapped score2 bound: 32767 window, alignment at the end, 300-base mate.
    int oob[] = {32768, 65536, 50000};
    for (int L : oob) for (int l2 : {100, 300}) {
        std::vector<Pair> P; P.push_back(mkpair(g, L, l2, L - l2 - 1, 19));
        for (int i = 0; i < 5; ++i) P.push_back(mkpair(g, 500, l2, 100, 19));
        if (compare(P, "oob", 0)) return 1;
    }
    // the wrap cases must really wrap: te + ceil(score/1) > 32767 for the lane (phase-0 te/score;
    // phase 1 keeps score and te, only fills tb/qb)
    { std::vector<Pair> P; P.push_back(mkpair(g, 32767, 300, 32767 - 300, 19)); if (compare(P, "wrap16", 0)) return 1;
      if (!(g_last[0].te + g_last[0].score > 32767)) { printf("FAIL wrap16 case does not wrap (te %d score %d)\n", g_last[0].te, g_last[0].score); return 1; } }
    { std::vector<Pair> P; P.push_back(mkpair(g, 32767, 240, 32767 - 240, 19)); if (compare(P, "wrap8", 0)) return 1;
      if (!(g_last[0].te + g_last[0].score > 32767)) { printf("FAIL wrap8 case does not wrap (te %d score %d)\n", g_last[0].te, g_last[0].score); return 1; } }
    printf("  stock out-of-bounds boundary windows run safely in NuBWA\n");
    printf("kswv_test OK\n");
    return 0;
}
