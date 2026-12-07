// rescue_clip()/rescue_get_seq() (src/rescue_util.h) vs bns_fetch_seq()/bns_get_seq()
// on synthetic multi-contig references: same clipped window, rid and bytes,
// both strands, windows crossing contig ends and the strand boundary.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <random>
#include <vector>
#include "common.h"
#include "rescue_util.h"

#define _get_pac(pac, l) ((pac)[(l)>>2]>>((~(l)&3)<<1)&3)
static uint8_t *ref_get(int64_t l_pac, const uint8_t *pac, int64_t beg, int64_t end, int64_t *len) {
    uint8_t *seq = 0;
    if (end < beg) end ^= beg, beg ^= end, end ^= beg;
    if (end > l_pac<<1) end = l_pac<<1;
    if (beg < 0) beg = 0;
    if (beg >= l_pac || end <= l_pac) {
        int64_t k, l = 0; *len = end - beg; seq = (uint8_t*) malloc(end - beg + 64);
        if (beg >= l_pac) { int64_t beg_f = (l_pac<<1) - 1 - end, end_f = (l_pac<<1) - 1 - beg;
            for (k = end_f; k > beg_f; --k) seq[l++] = 3 - _get_pac(pac, k);
        } else for (k = beg; k < end; ++k) seq[l++] = _get_pac(pac, k);
    } else *len = 0;
    return seq;
}

int main() {
    std::mt19937_64 g(5);
    static uint8_t dst[1 << 20];
    long n_get = 0, n_clip = 0;
    // 1) decoder on arbitrary intervals (incl. reversed, out of range, bridging, empty)
    for (int t = 0; t < 200; ++t) {
        int64_t l_pac = 1 + g() % 5000;
        std::vector<uint8_t> pac(l_pac/4 + 2); for (auto &b : pac) b = g();
        for (int it = 0; it < 3000; ++it) {
            int64_t b = (int64_t)(g() % (2*l_pac + 20)) - 10, e = (int64_t)(g() % (2*l_pac + 20)) - 10;
            int64_t len; uint8_t *r = ref_get(l_pac, pac.data(), b, e, &len);
            int64_t got = rescue_get_seq(l_pac, pac.data(), b, e, dst);
            if (!r) { if (got != INT64_MIN) { printf("FAIL bridge\n"); return 1; } continue; }
            if (got != len || (len > 0 && memcmp(r, dst, len))) { printf("FAIL get l_pac=%ld b=%ld e=%ld\n", (long)l_pac, (long)b, (long)e); return 1; }
            free(r); ++n_get;
        }
    }
    // 2) clipping on multi-contig references, as used by the rescue windows
    for (int t = 0; t < 300; ++t) {
        int nseq = 1 + g() % 6;
        bntseq_t bns; memset(&bns, 0, sizeof bns);
        std::vector<bntann1_t> anns(nseq); memset(anns.data(), 0, nseq * sizeof(bntann1_t));
        int64_t off = 0;
        for (int i = 0; i < nseq; ++i) { anns[i].offset = off; anns[i].len = (g() % 4 == 0) ? 1 + g() % 30 : 50 + g() % 3000; off += anns[i].len; }
        bns.l_pac = off; bns.n_seqs = nseq; bns.anns = anns.data();
        std::vector<uint8_t> pac(off/4 + 2); for (auto &b : pac) b = g();
        for (int it = 0; it < 2000; ++it) {
            // window like mem_matesw_batch_pre: [rb, re) inside [0, 2*l_pac), rb < re
            int64_t rb = g() % (2*off), re = rb + 1 + g() % 1500;
            if (g() % 8 == 0) rb = (g() % 2) ? 0 : rb;
            if (re > off<<1) re = off<<1;
            if (!(rb < re)) continue;
            int64_t mid = (rb + re) >> 1;
            int64_t b1 = rb, e1 = re, b2 = rb, e2 = re; int rid1 = -7, rid2 = -7;
            uint8_t *s1 = bns_fetch_seq(&bns, pac.data(), &b1, mid, &e1, &rid1);
            rescue_clip(&bns, &b2, mid, &e2, &rid2);
            if (b1 != b2 || e1 != e2 || rid1 != rid2) { printf("FAIL clip t=%d it=%d\n", t, it); return 1; }
            int64_t got = rescue_get_seq(bns.l_pac, pac.data(), b2, e2, dst);
            if (got != e1 - b1 || memcmp(s1, dst, got)) { printf("FAIL clip-seq t=%d it=%d\n", t, it); return 1; }
            free(s1); ++n_clip;
        }
    }
    printf("rescue_util_test OK (%ld decodes, %ld clipped windows)\n", n_get, n_clip);
    return 0;
}
