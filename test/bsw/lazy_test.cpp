// Scheduler test for the experimental lazy extension (BWAOPT_BSW_LAZY):
// mem_chain2aln_across_reads_V2 is run on synthetic chains, once on the
// default path and once per number of decision waves, and the alignment
// regions it returns (including which ones the stock purge loop dropped)
// must be identical.  (The kernel zeroes F[ncol], so extension results do not
// depend on how the tasks are batched.)
//
// Chains are built to stress the purge decisions: seeds along a true
// diagonal and on shifted diagonals (overlap test), equal seed scores (ties),
// overlapping chains at nearby positions, distant and reverse-strand chains,
// chains marked ALT, and long chains that leave seeds undecided after the
// decision waves (fallback wave).
//
// Build: test/bsw/build_lazy.sh (needs a -DBWAOPT_EXPERIMENTAL libbwa.a)
// Usage: lazy_test <index prefix> <seed> <batches>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <random>
#include <vector>
#include "bwamem.h"
#include "bntseq.h"
#include "mech_scratch.h"
#include "bwa.h"

uint64_t proc_freq, prof[LIM_R];
tprof_row tprof[LIM_R];
extern int bsw_lazy_test_waves;
extern int bsw_regroup_test;
extern int bsw_sort_stock_order;
#include <atomic>
extern std::atomic<long> bsw_second_try_tasks;

int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: lazy_test <index prefix> <seed> <batches>\n"); return 2; }
    const char *prefix = argv[1];
    std::mt19937_64 rng(strtoull(argv[2], 0, 10));
    long nbatches = atol(argv[3]);

    bntseq_t *bns = bns_restore(prefix);
    std::string f0123 = std::string(prefix) + ".0123";
    FILE *fr = fopen(f0123.c_str(), "rb");
    if (!fr) { perror(f0123.c_str()); return 2; }
    fseek(fr, 0, SEEK_END); int64_t rlen = ftell(fr); rewind(fr);
    uint8_t *ref = (uint8_t *)_mm_malloc(rlen, 64);
    if (fread(ref, 1, rlen, fr) != (size_t)rlen) { fprintf(stderr, "short read\n"); return 2; }
    fclose(fr);
    const int64_t l_pac = bns->l_pac;

    bsw_regroup_test = 1;   // opt-in regrouping (BWAOPT_BSW_REGROUP) under test
    static mem_cache mmc;   // zeroed: mmc.bsw[0] == NULL
    mmc.scratch[0] = new mech_scratch;
    int64_t wsize = BATCH_SIZE * SEEDS_PER_READ;
    mmc.seqBufLeftRef[0]  = (uint8_t *)_mm_malloc(wsize * MAX_SEQ_LEN_REF + MAX_LINE_LEN, 64);
    mmc.seqBufLeftQer[0]  = (uint8_t *)_mm_malloc(wsize * MAX_SEQ_LEN_QER + MAX_LINE_LEN, 64);
    mmc.seqBufRightRef[0] = (uint8_t *)_mm_malloc(wsize * MAX_SEQ_LEN_REF + MAX_LINE_LEN, 64);
    mmc.seqBufRightQer[0] = (uint8_t *)_mm_malloc(wsize * MAX_SEQ_LEN_QER + MAX_LINE_LEN, 64);
    mmc.wsize_buf_ref[0] = wsize * MAX_SEQ_LEN_REF;
    mmc.wsize_buf_qer[0] = wsize * MAX_SEQ_LEN_QER;
    mmc.seqPairArrayAux[0]      = (SeqPair *)malloc((wsize + MAX_LINE_LEN) * sizeof(SeqPair));
    mmc.seqPairArrayLeft128[0]  = (SeqPair *)malloc((wsize + MAX_LINE_LEN) * sizeof(SeqPair));
    mmc.seqPairArrayRight128[0] = (SeqPair *)malloc((wsize + MAX_LINE_LEN) * sizeof(SeqPair));
    mmc.wsize[0] = wsize;
    mmc.lim[0] = (int32_t *)_mm_malloc((BATCH_SIZE + 32) * sizeof(int32_t), 64);

    // mode 0: stock schedule and stock task order (the reference);
    // modes 1..5: (len2/4, len1) task order with 0, 1, 2, 3, 5 lazy waves
    const int waves[] = {0, 0, 1, 2, 3, 5};
    long nreads = 0, nseeds = 0, npurged = 0, bad = 0, nregs = 0;
    // Parameter sets: default; other wrap-free ones; and wrapping ones (review
    // counterexample regime), for which the run must fall back to the stock
    // schedule and order.  Every batch gets a freshly allocated mem_opt_t
    // (the previous one is freed), so the BSW object cache in mmc must notice
    // new contents and must not keep pointers into a freed matrix.
    struct P { int a, b, o, e; } sets[] = {{1, 4, 6, 1}, {2, 6, 8, 2}, {1, 3, 5, 1}, {1, 100, 100, 1}, {1, 9, 120, 1}};
    long nindep[2] = {0, 0};
    // Run-level decision: default and {1,3,5,1} may regroup; the review
    // counterexample regime {1,100,100,1}, {1,9,120,1} (m11 - (o+e) can wrap)
    // and {2,6,8,2} (the stock first-column values can wrap) may not.
    {
        const int expect[5] = {1, 0, 1, 0, 0};
        for (int k = 0; k < 5; k++) {
            mem_opt_t *o = mem_opt_init();
            o->a = sets[k].a; o->b = sets[k].b; o->o_del = o->o_ins = sets[k].o; o->e_del = o->e_ins = sets[k].e;
            bwa_fill_scmat(o->a, o->b, o->mat);
            int got = bsw_params_batch_independent(o);
            if (got != expect[k]) {
                fprintf(stderr, "bsw_params_batch_independent(a=%d b=%d o=%d e=%d) = %d, expected %d\n",
                        sets[k].a, sets[k].b, sets[k].o, sets[k].e, got, expect[k]);
                bad++;
            }
            free(o);
        }
    }
    mem_opt_t *opt = NULL;
    for (long bi = 0; bi < nbatches; bi++) {
        mem_opt_t *nopt = mem_opt_init();
        const P &ps = sets[rng() % 5 == 0 ? 1 + rng() % 4 : 0];
        nopt->a = ps.a; nopt->b = ps.b; nopt->o_del = nopt->o_ins = ps.o; nopt->e_del = nopt->e_ins = ps.e;
        bwa_fill_scmat(nopt->a, nopt->b, nopt->mat);
        free(opt);
        opt = nopt;
        nindep[bsw_params_batch_independent(opt) != 0]++;
        int nseq = 1 + rng() % 200;
        std::vector<std::string> qs(nseq);
        std::vector<bseq1_t> seqs(nseq);
        // chains, as built once; every run gets its own copy (seeds get .aln)
        std::vector<std::vector<mem_chain_t>> chains(nseq);
        std::vector<std::vector<std::vector<mem_seed_t>>> seeds(nseq);
        for (int l = 0; l < nseq; l++) {
            int L = (int[]){100, 151, 151, 250}[rng() % 4];
            int64_t pos;
            do { pos = 1000 + rng() % (l_pac - 2000); } while (0);
            std::string q(L, 0);
            // some reads carry a large deletion / insertion (alignments then
            // move far off the diagonal: second band try with w = 200)
            int gap = rng() % 4 == 0 ? 60 + rng() % 70 : 0, gpos = L / 3 + rng() % (L / 3);
            bool ins = rng() & 1;
            for (int i = 0, r = 0; i < L; i++, r++) {
                if (gap && i == gpos) { if (ins) { for (int g = 0; g < gap && i < L; g++, i++) q[i] = rng() % 4; if (i >= L) break; } else r += gap; }
                int b = ref[pos + r];
                if (b > 3 || rng() % 25 == 0) b = rng() % 4;
                q[i] = b;
            }
            qs[l] = q;
            memset(&seqs[l], 0, sizeof(bseq1_t));
            seqs[l].l_seq = L; seqs[l].seq = &qs[l][0];
            int nch = 1 + rng() % 6;
            for (int j = 0; j < nch; j++) {
                int kind = j == 0 ? 0 : rng() % 4;
                int64_t base;
                if (kind == 0) base = pos;                                   // true locus
                else if (kind == 1) base = pos + (int64_t)(rng() % 101) - 50; // overlapping chain
                else if (kind == 2) base = 1000 + rng() % (l_pac - 2000 - L); // distant
                else base = (l_pac << 1) - (1000 + rng() % (l_pac - 2000 - L)) - L;  // reverse strand
                int ns = 1 + rng() % (rng() % 8 == 0 ? 40 : 8);
                std::vector<mem_seed_t> sv;
                for (int k = 0; k < ns; k++) {
                    mem_seed_t s;
                    s.len = 15 + rng() % (rng() % 3 == 0 ? 80 : 30);
                    if (s.len > L) s.len = L;
                    s.qbeg = rng() % (L - s.len + 1);
                    if (rng() % 5 == 0) s.qbeg = 0;
                    if (rng() % 5 == 0) s.qbeg = L - s.len;
                    int shift = rng() % 3 == 0 ? (int)(rng() % 7) - 3 : 0;   // other diagonal
                    s.rbeg = base + s.qbeg + shift;
                    if (base >= l_pac) { if (s.rbeg < l_pac) s.rbeg = l_pac; if (s.rbeg + s.len > (l_pac << 1)) s.rbeg = (l_pac << 1) - s.len; }
                    else { if (s.rbeg < 0) s.rbeg = 0; if (s.rbeg + s.len > l_pac) s.rbeg = l_pac - s.len; }
                    s.score = rng() % 3 == 0 ? 30 : s.len;                    // ties
                    s.done = 0; s.aln = 0;
                    sv.push_back(s);
                }
                seeds[l].push_back(sv);
                mem_chain_t c;
                memset(&c, 0, sizeof(c));
                c.seqid = l; c.n = c.m = ns; c.w = 0; c.kept = 3; c.is_alt = rng() % 6 == 0;
                c.frac_rep = 0; c.pos = sv[0].rbeg;
                int is_rev;
                c.rid = bns_pos2rid(bns, bns_depos(bns, sv[0].rbeg, &is_rev));
                chains[l].push_back(c);
            }
        }
        // one run per mode; results as (purged flag, region) per read
        std::vector<std::vector<mem_alnreg_t>> base;
        for (int wi = 0; wi < (int)(sizeof(waves) / sizeof(waves[0])); wi++) {
            bsw_lazy_test_waves = waves[wi];
            bsw_sort_stock_order = wi == 0;
            std::vector<std::vector<std::vector<mem_seed_t>>> sd = seeds;
            std::vector<mem_chain_v> cv(nseq);
            std::vector<std::vector<mem_chain_t>> cc = chains;
            for (int l = 0; l < nseq; l++) {
                for (size_t j = 0; j < cc[l].size(); j++) cc[l][j].seeds = sd[l][j].data();
                cv[l].n = cv[l].m = cc[l].size(); cv[l].a = cc[l].data();
            }
            std::vector<mem_alnreg_v> av(nseq);
            mem_chain2aln_across_reads_V2(opt, bns, NULL, seqs.data(), nseq, cv.data(), av.data(), &mmc, ref, 0);
            std::vector<std::vector<mem_alnreg_t>> res(nseq);
            for (int l = 0; l < nseq; l++) {
                for (size_t i = 0; i < av[l].n; i++) {
                    mem_alnreg_t a = av[l].a[i];
                    a.c = NULL;
                    if (a.qb == -1 && a.qe == -1) { mem_alnreg_t z; memset(&z, 0, sizeof(z)); z.qb = z.qe = -1; a = z; }
                    res[l].push_back(a);
                }
                free(av[l].a);
            }
            if (wi == 0) {
                base = res;
                for (int l = 0; l < nseq; l++) {
                    nreads++;
                    for (auto &a : res[l]) { nseeds++; nregs++; if (a.qb == -1 && a.qe == -1) npurged++; }
                }
            } else {
                for (int l = 0; l < nseq; l++) {
                    if (res[l].size() != base[l].size() ||
                        memcmp(res[l].data(), base[l].data(), res[l].size() * sizeof(mem_alnreg_t))) {
                        if (bad++ < 10) fprintf(stderr, "DIFF batch %ld read %d waves %d\n", bi, l, waves[wi]);
                    }
                }
            }
        }
    }
    printf("lazy_test: batches with batch-independent parameters %ld, with stock fallback %ld\n", nindep[1], nindep[0]);
    printf("lazy_test: %ld batches, %ld reads, %ld seeds, %ld purged, %ld second band tries; "
           "new task order with 0/1/2/3/5 lazy waves vs stock order and schedule: %ld differing reads\n",
           nbatches, nreads, nseeds, npurged, (long)bsw_second_try_tasks, bad);
    printf("%s\n", bad ? "LAZY TEST FAILED" : "LAZY TEST OK");
    return bad ? 1 : 0;
}
