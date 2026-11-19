// Differential test and micro-benchmark for the banded Smith-Waterman (BSW)
// extension kernels.  Two builds of BandedPairWiseSW are linked in: the stock
// one (stock_run, sources taken from git by build.sh) and the one in src/
// (new_run).  Inputs come from BWAOPT_BSW_DUMP files written by bwa-mem2
// (src/bwamem.cpp: bsw_dump) or from a synthetic generator.
//
//   bsw_test verify <dump> [indep]   replay every batch through stock and new;
//                                    both must reproduce the dumped outputs.
//                                    indep: also re-batch every task (alone, and
//                                    in shuffled batches) with the stock kernel.
//   bsw_test bench <dump> <stock|new> [reps]
//                                    time the 8/16-bit kernel calls.
//   bsw_test synth <seed> <batches>  random edge-case batches, new vs stock.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <vector>
#include <string>
#include <array>
#include <random>
#include <algorithm>
#include <string>
#include <chrono>
#include "bandedSWA.h"

uint64_t prof[10][112];
extern uint64_t bsw16_stat[16] __attribute__((weak));

extern "C" void stock_run(const int *par, int bits, int w, SeqPair *p, int n, uint8_t *ref, uint8_t *qer);
extern "C" void new_run(const int *par, int bits, int w, SeqPair *p, int n, uint8_t *ref, uint8_t *qer);
extern "C" size_t stock_run_bufs(int bits, const void **f, const void **h, const void **hv);
extern "C" size_t new_run_bufs(int bits, const void **f, const void **h, const void **hv);
void bsw16_stat_flush() __attribute__((weak));
typedef void (*run_fn)(const int *, int, int, SeqPair *, int, uint8_t *, uint8_t *);

struct Task { int len1, len2, h0; int out[6]; std::vector<uint8_t> ref, qer; };
struct Batch { int side, bits, w; std::vector<Task> t; };

static int hdr[11];  // version o_del e_del o_ins e_ins zdrop clip5 clip3 a b w

static void params(int side, int *par)
{
    par[0] = hdr[1]; par[1] = hdr[2]; par[2] = hdr[3]; par[3] = hdr[4]; par[4] = hdr[5];
    par[5] = side == 0 ? hdr[6] : hdr[7]; par[6] = hdr[8]; par[7] = hdr[9];
}

static FILE *open_dump(const char *path)
{
    FILE *f = fopen(path, "rb");
    if (!f) { perror(path); exit(2); }
    char m[4];
    if (fread(m, 1, 4, f) != 4 || memcmp(m, "BSWD", 4) || fread(hdr, 4, 11, f) != 11 || hdr[0] != 1) {
        fprintf(stderr, "bad dump header\n"); exit(2);
    }
    return f;
}

static bool read_batch(FILE *f, Batch &b)
{
    char m[4]; int h[4];
    if (fread(m, 1, 4, f) != 4) return false;
    if (memcmp(m, "BSWB", 4) || fread(h, 4, 4, f) != 4) { fprintf(stderr, "bad batch\n"); exit(2); }
    b.side = h[0]; b.bits = h[1]; b.w = h[2];
    b.t.resize(h[3]);
    for (auto &t : b.t) {
        int r[9];
        if (fread(r, 4, 9, f) != 9) { fprintf(stderr, "truncated\n"); exit(2); }
        t.len1 = r[0]; t.len2 = r[1]; t.h0 = r[2];
        for (int k = 0; k < 6; k++) t.out[k] = r[3 + k];
    }
    for (auto &t : b.t) {
        t.ref.resize(t.len1); t.qer.resize(t.len2);
        if (fread(t.ref.data(), 1, t.len1, f) != (size_t)t.len1 ||
            fread(t.qer.data(), 1, t.len2, f) != (size_t)t.len2) { fprintf(stderr, "truncated\n"); exit(2); }
    }
    return true;
}

// Packed copy of a batch, laid out as bwamem.cpp does (one buffer per side).
struct Packed {
    std::vector<SeqPair> p; std::vector<uint8_t> ref, qer; int n;
    void build(const std::vector<const Task *> &ts) {
        n = ts.size();
        p.assign(n + 256, SeqPair());
        memset(p.data(), 0, p.size() * sizeof(SeqPair));
        size_t rr = 0, qq = 0;
        for (auto t : ts) { rr += t->len1; qq += t->len2; }
        ref.assign(rr + 4096, 0); qer.assign(qq + 4096, 0);
        rr = qq = 0;
        for (int i = 0; i < n; i++) {
            const Task *t = ts[i];
            SeqPair &s = p[i];
            s.idr = rr; s.idq = qq; s.id = i; s.len1 = t->len1; s.len2 = t->len2; s.h0 = t->h0;
            s.seqid = s.regid = 0;
            memcpy(&ref[rr], t->ref.data(), t->len1); rr += t->len1;
            memcpy(&qer[qq], t->qer.data(), t->len2); qq += t->len2;
        }
    }
    void out(int i, int *o) const {
        const SeqPair &s = p[i];
        o[0] = s.score; o[1] = s.tle; o[2] = s.gtle; o[3] = s.qle; o[4] = s.gscore; o[5] = s.max_off;
    }
};

static const char *FN[6] = {"score", "tle", "gtle", "qle", "gscore", "max_off"};

// Replay mismatches (against the dumped outputs) that the stale F[ncol] read
// of the stock 16-bit kernel cannot explain: it needs a 16-bit group whose
// longest query exceeds w + 1 (see smithWaterman512_16).
static long unexplained = 0;

// Complete DP-buffer state (F, H_h, H_v) of the last stock and new objects.
static long bad_state = 0;
static void compare_state(int bits, const char *where, long id)
{
    if (bits == 0) return;
#if __AVX512BW__ && !SORT_PAIRS && __has_include("bandedSWA_pair8.h")
    // Paired groups use the SoA slots, leaving the legacy 16-bit DP buffers alone.
    static const bool fallback_only = getenv("BSW_TEST_FALLBACK_ONLY") && atoi(getenv("BSW_TEST_FALLBACK_ONLY"));
    if (bits == 16 && !fallback_only) return;
#endif
    const void *f[2], *h[2], *v[2];
    size_t na = stock_run_bufs(bits, &f[0], &h[0], &v[0]);
    size_t nb = new_run_bufs(bits, &f[1], &h[1], &v[1]);
    const char *what = NULL;
    if (na != nb) what = "size";
    else if (memcmp(f[0], f[1], na)) what = "F";
    else if (memcmp(h[0], h[1], na)) what = "H_h";
    else if (memcmp(v[0], v[1], na)) what = "H_v";
    if (what && bad_state++ < 5) fprintf(stderr, "STATE %s buffer differs after %s %ld (bits %d)\n", what, where, id, bits);
}

static long run_check(run_fn fn, const char *name, int side, int bits, int w,
                      const std::vector<const Task *> &ts, long &bad, bool verbose)
{
    int par[8]; params(side, par);
    Packed pk; pk.build(ts);
    fn(par, bits, w, pk.p.data(), pk.n, pk.ref.data(), pk.qer.data());
    long nbad = 0;
    const int W = bits == 8 ? 64 : 32;
    for (int i = 0; i < pk.n; i++) {
        int o[6]; pk.out(i, o);
        if (memcmp(o, ts[i]->out, sizeof(o))) {
            nbad++;
            int ncol = 0;
            for (int k = i / W * W; k < pk.n && k < (i / W + 1) * W; k++) ncol = std::max(ncol, ts[k]->len2);
            if (!(bits == 16 && ncol > w + 1)) unexplained++;
            if (verbose && bad + nbad <= 20) {
                fprintf(stderr, "MISMATCH %s side=%d bits=%d w=%d n=%d lane=%d len1=%d len2=%d h0=%d:",
                        name, side, bits, w, pk.n, i, ts[i]->len1, ts[i]->len2, ts[i]->h0);
                for (int k = 0; k < 6; k++)
                    if (o[k] != ts[i]->out[k]) fprintf(stderr, " %s %d!=%d", FN[k], o[k], ts[i]->out[k]);
                fprintf(stderr, "\n");
            }
        }
    }
    bad += nbad;
    return pk.n;
}

// Run reference (stock-z) and new on the same batch (same buffer fill when BSW_TEST_FILL is
// set) and compare all outputs and the F buffer left behind.
static long bad_direct = 0, nbatch_direct = 0;
static void run_direct(int side, int bits, int w, const std::vector<const Task *> &ts)
{
    if (bits == 0) return;
    int par[8]; params(side, par);
    Packed a, b; a.build(ts); b.build(ts);
    stock_run(par, bits, w, a.p.data(), a.n, a.ref.data(), a.qer.data());
    new_run(par, bits, w, b.p.data(), b.n, b.ref.data(), b.qer.data());
    for (int i = 0; i < a.n; i++) {
        int oa[6], ob[6]; a.out(i, oa); b.out(i, ob);
        if (memcmp(oa, ob, sizeof(oa))) {
            if (bad_direct++ < 20) {
                fprintf(stderr, "DIRECT side=%d bits=%d w=%d n=%d lane=%d len1=%d len2=%d h0=%d:",
                        side, bits, w, a.n, i, ts[i]->len1, ts[i]->len2, ts[i]->h0);
                for (int k = 0; k < 6; k++) if (oa[k] != ob[k]) fprintf(stderr, " %s stock %d new %d", FN[k], oa[k], ob[k]);
                fprintf(stderr, "\n");
            }
        }
    }
    compare_state(bits, "dumped batch", nbatch_direct++);
}

static int verify(const char *path, bool indep)
{
    // BSW_TEST_INDEP=stock: run the re-batching checks with the reference kernel.
    run_fn indep_fn = (getenv("BSW_TEST_INDEP") && !strcmp(getenv("BSW_TEST_INDEP"), "stock")) ? stock_run : new_run;
    FILE *f = open_dump(path);
    Batch b;
    long nb = 0, nt[3] = {0, 0, 0}, bad_stock = 0, bad_new = 0, bad_single = 0, bad_shuf = 0, nsingle = 0, nshuf = 0;
    std::mt19937_64 rng(12345);
    // pools for shuffled re-batching: key = side*2 + (bits==16), per w
    std::vector<Task> pool[4];
    int poolw[4] = {0, 0, 0, 0};
    auto flush = [&](int k) {
        if (pool[k].empty()) return;
        std::vector<const Task *> v;
        for (auto &t : pool[k]) v.push_back(&t);
        std::shuffle(v.begin(), v.end(), rng);
        // sort by len1 like bwamem.cpp does, but on the shuffled order (different neighbours)
        if (rng() & 1) std::stable_sort(v.begin(), v.end(), [](const Task *a, const Task *b) { return a->len1 < b->len1; });
        size_t i = 0;
        while (i < v.size()) {
            size_t m = 1 + rng() % 200;
            if (i + m > v.size()) m = v.size() - i;
            std::vector<const Task *> sub(v.begin() + i, v.begin() + i + m);
            nshuf += run_check(indep_fn, "shuffled", k >> 1, (k & 1) ? 16 : 8, poolw[k], sub, bad_shuf, true);
            i += m;
        }
        pool[k].clear();
    };
    while (read_batch(f, b)) {
        nb++;
        std::vector<const Task *> v;
        for (auto &t : b.t) v.push_back(&t);
        int ci = b.bits == 8 ? 0 : b.bits == 16 ? 1 : 2;
        nt[ci] += v.size();
        run_check(stock_run, "stock", b.side, b.bits, b.w, v, bad_stock, true);
        run_check(new_run, "new", b.side, b.bits, b.w, v, bad_new, true);
        if (!indep) run_direct(b.side, b.bits, b.w, v);   // (re-batching runs change one object's history)
        if (indep && b.bits != 0) {
            // reference: the in-batch outputs of the kernel under test (with
            // F[ncol] = 0 they can differ from the dumped stock outputs)
            {
                int par[8]; params(b.side, par);
                Packed pk; pk.build(v);
                indep_fn(par, b.bits, b.w, pk.p.data(), pk.n, pk.ref.data(), pk.qer.data());
                for (int i = 0; i < pk.n; i++) pk.out(i, b.t[i].out);
            }
            for (auto t : v) {
                std::vector<const Task *> one(1, t);
                nsingle += run_check(indep_fn, "single", b.side, b.bits, b.w, one, bad_single, true);
            }
            int k = b.side * 2 + (b.bits == 16);
            if (poolw[k] != b.w || pool[k].size() > 20000) flush(k);
            poolw[k] = b.w;
            for (auto &t : b.t) pool[k].push_back(t);
        }
    }
    for (int k = 0; k < 4; k++) flush(k);
    fclose(f);
    printf("batches %ld tasks8 %ld tasks16 %ld scalar %ld\n", nb, nt[0], nt[1], nt[2]);
    bool allow = getenv("BSW_TEST_ALLOW_STALE") && atoi(getenv("BSW_TEST_ALLOW_STALE"));
    printf("replay vs dumped outputs: stock %ld, new %ld mismatches (%ld not explained by the stale F[ncol] read)%s\n",
           bad_stock, bad_new, unexplained,
           (bad_stock || bad_new) && allow && !unexplained ? " [allowed: BSW_TEST_ALLOW_STALE]" : "");
    if (!indep)
        printf("direct new-vs-stock: output mismatches %ld, DP-state (F, H_h, H_v) mismatches %ld\n", bad_direct, bad_state);
    if (indep) printf("%s single-lane mismatches %ld / %ld\n%s shuffled mismatches %ld / %ld\n",
                      indep_fn == new_run ? "new" : "stock", bad_single, nsingle,
                      indep_fn == new_run ? "new" : "stock", bad_shuf, nshuf);
    bool fail = bad_direct || bad_state || bad_single || bad_shuf || unexplained ||
                ((bad_stock || bad_new) && !allow);
    printf("%s\n", fail ? "VERIFY FAILED" : "VERIFY OK");
    return fail ? 1 : 0;
}

static int bench(const char *path, const char *impl, int reps, long maxtasks)
{
    run_fn fn = strcmp(impl, "stock") == 0 ? stock_run : new_run;
    FILE *f = open_dump(path);
    std::vector<Batch> bs;
    Batch b;
    long n = 0;
    while (read_batch(f, b) && n < maxtasks) { if (b.bits) { n += b.t.size(); bs.push_back(b); } }
    fclose(f);
    std::vector<Packed> pk(bs.size());
    for (size_t i = 0; i < bs.size(); i++) {
        std::vector<const Task *> v;
        for (auto &t : bs[i].t) v.push_back(&t);
        pk[i].build(v);
    }
    double tt[2] = {0, 0}; long cnt[2] = {0, 0};
    for (int r = 0; r < reps; r++) {
        for (size_t i = 0; i < bs.size(); i++) {
            int par[8]; params(bs[i].side, par);
            auto t0 = std::chrono::steady_clock::now();
            fn(par, bs[i].bits, bs[i].w, pk[i].p.data(), pk[i].n, pk[i].ref.data(), pk[i].qer.data());
            auto t1 = std::chrono::steady_clock::now();
            int k = bs[i].bits == 16;
            tt[k] += std::chrono::duration<double>(t1 - t0).count();
            cnt[k] += pk[i].n;
        }
    }
    printf("%s: 8-bit %.3f s (%ld tasks)  16-bit %.3f s (%ld tasks)  total %.3f s\n",
           impl, tt[0], cnt[0], tt[1], cnt[1], tt[0] + tt[1]);
    if (bsw16_stat_flush) bsw16_stat_flush();
    if (fn == new_run && bsw16_stat) {
        const char *nm[] = {"groups", "rows", "rows_all_lanes_exited", "col_iters", "col_iters_all_exited",
                            "trim_iters", "narrow_iters", "headtail_iters", "live_lane_cells", "rows_max(nrow)"};
        for (int k = 0; k < 10; k++) printf("  bsw16 %-24s %lu\n", nm[k], (unsigned long)bsw16_stat[k]);
        printf("  live lane-cells / (col_iters*32) = %.3f\n", bsw16_stat[8] / (32.0 * bsw16_stat[3]));
    }
    return 0;
}

// Interleaved A/B timing: every batch runs through stock and new back to back
// (order alternating), so host noise hits both alike.  Reports per-kernel
// sums and the new/stock ratio.
static int abbench(const char *path, int reps, long maxtasks)
{
    FILE *f = open_dump(path);
    std::vector<Batch> bs;
    Batch b;
    long n = 0;
    while (read_batch(f, b) && n < maxtasks) { if (b.bits) { n += b.t.size(); bs.push_back(b); } }
    fclose(f);
    std::vector<Packed> pk(bs.size());
    for (size_t i = 0; i < bs.size(); i++) {
        std::vector<const Task *> v;
        for (auto &t : bs[i].t) v.push_back(&t);
        pk[i].build(v);
    }
    double tt[2][2] = {{0, 0}, {0, 0}};  // [impl][bits16]
    for (int r = -1; r < reps; r++) {
        double pass[2][2] = {};
        for (size_t i = 0; i < bs.size(); i++) {
            int par[8]; params(bs[i].side, par);
            int k = bs[i].bits == 16;
            for (int q = 0; q < 2; q++) {
                int impl = (q + i + r) & 1;
                run_fn fn = impl ? new_run : stock_run;
                auto t0 = std::chrono::steady_clock::now();
                fn(par, bs[i].bits, bs[i].w, pk[i].p.data(), pk[i].n, pk[i].ref.data(), pk[i].qer.data());
                pass[impl][k] += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            }
        }
        if (r < 0) continue;
        for (int impl = 0; impl < 2; ++impl)
            for (int k = 0; k < 2; ++k) tt[impl][k] += pass[impl][k];
        printf("pass %d control8 %.6f control16 %.6f pilot8 %.6f pilot16 %.6f 16bit_ratio %.6f total_ratio %.6f\n",
               r + 1, pass[0][0], pass[0][1], pass[1][0], pass[1][1], pass[1][1] / pass[0][1],
               (pass[1][0] + pass[1][1]) / (pass[0][0] + pass[0][1]));
        fflush(stdout);
    }
    printf("stock: 8-bit %.3f s 16-bit %.3f s | new: 8-bit %.3f s 16-bit %.3f s | new/stock 8-bit %.3f 16-bit %.3f total %.3f\n",
           tt[0][0], tt[0][1], tt[1][0], tt[1][1], tt[1][0] / tt[0][0], tt[1][1] / tt[0][1],
           (tt[1][0] + tt[1][1]) / (tt[0][0] + tt[0][1]));
    return 0;
}

// Synthetic edge cases: random/related sequences, N bases, indels, long
// sequences, h0 near the 8/16-bit routing limits, mixed lengths per batch.
// Same conditions as bsw_params_no_wrap (src/bwamem.cpp) for the
// current synthetic parameters (min_seed_len 19); checked for both widths.
static bool synth_wrap_free(int)
{
    long a = hdr[8], b = hdr[9], od = hdr[1], ed = hdr[2], oi = hdr[3], ei = hdr[4];
    if (a < 0 || b < 0 || oi < 0 || od < 0 || ei < 1 || ed < 1) return false;
    long hmin = 19 * a, T[2] = {127, 32767}, B[2] = {-128, -32768};
    for (int k = 0; k < 2; k++) {
        if (a > T[k] || b > T[k] || oi + ei > T[k] || od + ed > T[k]) return false;
        if (1 - b - (oi + ei) < B[k] || 1 - b - (od + ed) < B[k]) return false;
        if (1 - 1 - (oi + ei) < B[k] || 1 - 1 - (od + ed) < B[k]) return false;
        if (hmin - od - (T[k] - 1) * ed < B[k]) return false;
    }
    return true;
}
static long nindep = 0, bad_indep = 0;

static int synth(uint64_t seed, long nbatches)
{
    std::mt19937_64 rng(seed);
    hdr[1] = 6; hdr[2] = 1; hdr[3] = 6; hdr[4] = 1; hdr[5] = 100; hdr[6] = 5; hdr[7] = 5; hdr[8] = 1; hdr[9] = 4; hdr[10] = 100;
    long bad = 0, tot = 0;
    for (long bi = 0; bi < nbatches; bi++) {
        int bits = (rng() % 3 == 0) ? 8 : 16;
        int side = rng() & 1;
        // occasionally vary scoring parameters; sometimes out of the range of
        // the kernels' fast paths (generic mode), e.g. a positive mismatch
        // score, zero or large penalties
        if (rng() % 32 == 0) {   // signed-wrap regime: large mismatch and gap open
            hdr[1] = 60 + rng() % 140; hdr[2] = 1 + rng() % 3; hdr[3] = 60 + rng() % 140; hdr[4] = 1 + rng() % 3;
            hdr[5] = rng() % 150; hdr[6] = rng() % 10; hdr[7] = rng() % 10;
            hdr[8] = 1 + rng() % 2; hdr[9] = 40 + rng() % 100;
        } else if (rng() % 16 == 0) {
            hdr[1] = rng() % 200; hdr[2] = 1 + rng() % 3; hdr[3] = rng() % 200; hdr[4] = 1 + rng() % 3;  // (e = 0 divides by zero in the stock wrappers)
            hdr[5] = rng() % 150; hdr[6] = rng() % 10; hdr[7] = rng() % 10;
            hdr[8] = 1 + rng() % 2; hdr[9] = (int)(rng() % 7) - 2;
        } else if (rng() % 8 == 0) {
            hdr[1] = 1 + rng() % 10; hdr[2] = 1 + rng() % 3; hdr[3] = 1 + rng() % 10; hdr[4] = 1 + rng() % 3;
            hdr[5] = (rng() % 4 == 0) ? 0 : 1 + rng() % 200; hdr[6] = rng() % 10; hdr[7] = rng() % 10;
            hdr[8] = 1 + rng() % 2; hdr[9] = 1 + rng() % 6;
        } else {
            hdr[1] = 6; hdr[2] = 1; hdr[3] = 6; hdr[4] = 1; hdr[5] = 100; hdr[6] = 5; hdr[7] = 5; hdr[8] = 1; hdr[9] = 4;
        }
        int w = (rng() % 4 == 0) ? 1 + rng() % 400 : (100 << (rng() % 3));
        int n = 1 + rng() % (rng() % 4 == 0 ? 3 : 150);
        int mode = rng() % 6;
        // up to the longest 16-bit sequence the routing admits (32767), rarely
        bool huge = bits == 16 && rng() % 400 == 0;
        int maxlen = bits == 8 ? 127 : huge ? 32767 : (mode == 5 ? 3000 : 400);
        if (huge) n = 1 + rng() % 3;
        bool exact = rng() % 6 == 0;   // reference = query: scores reach the routing bound
        std::vector<Task> ts(n);
        for (auto &t : ts) {
            int lq, lr;
            for (;;) {
                lq = rng() % (maxlen + 1); lr = rng() % (maxlen + 1);
                if (huge && rng() % 2) lq = maxlen - rng() % 3;
                if (rng() % 4 == 0) lq = rng() % 20;
                if (rng() % 8 == 0) lq = 0;
                if (rng() % 8 == 0) lr = 0;
                if (rng() % 3 == 0) lr = std::min(maxlen, lq + (int)(rng() % 120));
                int h0;
                // routing: h0 + min(len1, len2) * a < 128 (8-bit) / 32768 (16-bit)
                int cap = bits == 8 ? 128 : 32768;
                int mn = std::min(lr, lq) * hdr[8];
                if (cap - mn <= 0) continue;
                switch (rng() % 4) {
                    case 0: h0 = rng() % (cap - mn); break;            // anything that fits
                    case 1: h0 = std::max(0, cap - mn - 1 - (int)(rng() % 3)); break;  // at / near the limit (127, 32767)
                    case 2: h0 = 1 + rng() % 60; break;
                    default: h0 = rng() % 200; break;
                }
                if (h0 + mn >= cap) continue;
                if (getenv("BSW_TEST_SYNTH_INDEP") && h0 < 19 * hdr[8]) continue;   // seeds >= min_seed_len
                t.h0 = h0;
                break;
            }
            // query: random; reference: mutated copy of the query (subs, indels) or random
            t.qer.resize(lq);
            int nrate = rng() % 5 == 0 ? 20 : 0;  // percent of N
            for (auto &c : t.qer) c = (int)(rng() % 100) < nrate ? 4 : rng() % 4;
            t.ref.clear();
            if (exact) {
                t.ref.assign(t.qer.begin(), t.qer.begin() + std::min(lq, lr));
                while ((int)t.ref.size() < lr) t.ref.push_back(rng() % 4);
            } else if (rng() % 5 == 0) {
                t.ref.resize(lr);
                for (auto &c : t.ref) c = (int)(rng() % 100) < nrate ? 4 : rng() % 4;
            } else {
                int sub = rng() % 15, ind = rng() % 8;
                size_t qi = 0;
                while ((int)t.ref.size() < lr) {
                    int r = rng() % 100;
                    if (qi < t.qer.size()) {
                        if (r < ind) { int l = 1 + rng() % 10; while (l-- && (int)t.ref.size() < lr) t.ref.push_back(rng() % 4); }
                        else if (r < 2 * ind) { qi += 1 + rng() % 10; }
                        else if (r < 2 * ind + sub) { t.ref.push_back((t.qer[qi++] + 1 + rng() % 3) % 4); }
                        else t.ref.push_back(t.qer[qi++]);
                    } else t.ref.push_back((int)(rng() % 100) < nrate ? 4 : rng() % 4);
                }
            }
            t.len1 = t.ref.size(); t.len2 = t.qer.size();
        }
        std::vector<const Task *> v;
        for (auto &t : ts) v.push_back(&t);
        if (rng() & 1) std::stable_sort(v.begin(), v.end(), [](const Task *a, const Task *b) { return a->len1 < b->len1; });
        // reference result from the stock kernel
        {
            int par[8]; params(side, par);
            Packed pk; pk.build(v);
            stock_run(par, bits, w, pk.p.data(), pk.n, pk.ref.data(), pk.qer.data());
            for (int i = 0; i < pk.n; i++) pk.out(i, const_cast<Task *>(v[i])->out);
        }
        tot += run_check(new_run, "new-synth", side, bits, w, v, bad, true);
        // (the extra runs below change the new object's history; state is
        // compared in normal synth runs)
        if (!getenv("BSW_TEST_SYNTH_INDEP")) compare_state(bits, "synthetic batch", bi);
        // BSW_TEST_SYNTH_INDEP=1: for batches whose parameters and h0 satisfy
        // the run-level wrap-free conditions (bsw_params_no_wrap,
        // h0 >= 19 * a), probe grouping dependence by running each task alone
        // and shuffled. Known differences are documented in P5_BSW_REPORT.md.
        static const bool sindep = getenv("BSW_TEST_SYNTH_INDEP") && atoi(getenv("BSW_TEST_SYNTH_INDEP"));
        if (sindep && synth_wrap_free(bits)) {
            bool hok = true;
            for (auto t : v) if (t->h0 < 19 * hdr[8]) hok = false;
            // BSW_TEST_INDEP=stock: the same check with the reference (stock-z) kernel
            run_fn ifn = (getenv("BSW_TEST_INDEP") && !strcmp(getenv("BSW_TEST_INDEP"), "stock")) ? stock_run : new_run;
            if (hok && ifn == stock_run) {   // reference in-batch results of the stock-z kernel
                int par[8]; params(side, par);
                Packed pk; pk.build(v);
                stock_run(par, bits, w, pk.p.data(), pk.n, pk.ref.data(), pk.qer.data());
                for (int i = 0; i < pk.n; i++) pk.out(i, const_cast<Task *>(v[i])->out);
            }
            if (hok) {
                for (auto t : v) {
                    std::vector<const Task *> one(1, t);
                    nindep += run_check(ifn, "synth-alone", side, bits, w, one, bad_indep, true);
                }
                std::vector<const Task *> sh = v;
                std::shuffle(sh.begin(), sh.end(), rng);
                if (rng() & 1) std::stable_sort(sh.begin(), sh.end(), [](const Task *a, const Task *b) {
                    return std::make_pair(a->len2 / 4, a->len1) < std::make_pair(b->len2 / 4, b->len1); });
                nindep += run_check(ifn, "synth-regrouped", side, bits, w, sh, bad_indep, true);
            }
        }
    }
    printf("synthetic tasks %ld, new vs stock output mismatches %ld, DP-state mismatches %ld", tot, bad, bad_state);
    if (nindep) printf("; wrap-free batches alone/regrouped: %ld runs of tasks, %ld mismatches", nindep, bad_indep);
    printf("\n");
    return (bad || bad_state || bad_indep) ? 1 : 0;
}

// Regrouping experiment: run every 8/16-bit batch through the src/ kernel in
// two task orders, the stock one (sorted by len1) and order <key>, timing
// both interleaved and checking that every task gets the same result.
//   key 1: (len2, len1)   key 2: (len2 / 8, len1)   key 3: (len1 / 16, len2)
//   key 4: (len2 / 4, len1)   key 5: (min(len2, len1) / 8, len1)
static bool regroup_less(int key, const Task *a, const Task *b)
{
    auto k = [key](const Task *t) -> std::pair<long, long> {
        switch (key) {
        case 1: return {t->len2, t->len1};
        case 2: return {t->len2 / 8, t->len1};
        case 3: return {t->len1 / 16, t->len2};
        case 4: return {t->len2 / 4, t->len1};
        case 5: return {std::min(t->len2, t->len1) / 8, t->len1};
        case 6: return {t->len2 / 2, t->len1};
        case 7: return {t->len2 / 16, t->len1};
        case 8: return {(long)t->len2 * 1000 / (t->len1 + 1), t->len1};  // query/reference ratio
        default: return {t->len1, 0};
        }
    };
    return k(a) < k(b);
}

static int regroup(const char *path, int key, int bitsel, long maxtasks)
{
    FILE *f = open_dump(path);
    Batch b;
    long n = 0, bad = 0, tot = 0;
    double tt[2] = {0, 0};
    while (read_batch(f, b) && n < maxtasks) {
        if (b.bits == 0 || (bitsel && b.bits != bitsel)) continue;
        n += b.t.size();
        std::vector<const Task *> v0, v1;
        for (auto &t : b.t) v0.push_back(&t);
        v1 = v0;
        std::stable_sort(v1.begin(), v1.end(), [key](const Task *x, const Task *y) { return regroup_less(key, x, y); });
        int par[8]; params(b.side, par);
        Packed p0, p1; p0.build(v0); p1.build(v1);
        for (int q = 0; q < 2; q++) {
            int which = (q + n) & 1;
            Packed &pk = which ? p1 : p0;
            auto t0 = std::chrono::steady_clock::now();
            new_run(par, b.bits, b.w, pk.p.data(), pk.n, pk.ref.data(), pk.qer.data());
            tt[which] += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        }
        // same result per task
        std::vector<std::array<int, 6>> r0(b.t.size());
        for (int i = 0; i < p0.n; i++) p0.out(i, r0[v0[i] - &b.t[0]].data());
        for (int i = 0; i < p1.n; i++) {
            int o[6]; p1.out(i, o);
            if (memcmp(o, r0[v1[i] - &b.t[0]].data(), sizeof(o)) && bad++ < 10)
                fprintf(stderr, "REGROUP differs: len1 %d len2 %d\n", v1[i]->len1, v1[i]->len2);
        }
        tot += p1.n;
    }
    fclose(f);
    printf("regroup key %d bits %d: tasks %ld, len1 order %.3f s, key order %.3f s (%.3f), result mismatches %ld\n",
           key, bitsel, tot, tt[0], tt[1], tt[1] / tt[0], bad);
    if (bsw16_stat_flush) bsw16_stat_flush();
    if (bsw16_stat)   // -DBSW_STATS build: counters of both orders together
        printf("  bsw16 col_iters %lu live_lane_cells %lu\n", (unsigned long)bsw16_stat[3], (unsigned long)bsw16_stat[8]);
    return bad ? 1 : 0;
}

// Deterministic regressions: signed-wrap parameter cases, scores at the
// routing bounds, the longest 16-bit query, F[ncol] = 0 at ncol = 32767.
static int regress()
{
    struct Case { const char *name; int bits, w, o_del, e_del, o_ins, e_ins, a, b, h0; std::string ref, qer; };
    auto seq = [](int n, int seed) { std::string x(n, 0); std::mt19937 r(seed); for (auto &c : x) c = r() % 4; return x; };
    std::string q100 = seq(100, 1), q300 = seq(300, 2), qlong = seq(32767, 3);
    std::vector<Case> cs = {
        {"8-bit wrap (h0 20, mismatch 100, gap open 100)", 8, 100, 100, 1, 100, 1, 1, 100, 20, std::string("\0\1", 2), std::string("\2\3", 2)},
        {"16-bit wrap (o+e = 32767)", 16, 100, 32766, 1, 32766, 1, 1, 4, 100, std::string("\0\1\2", 3), std::string("\3\3\3", 3)},
        {"8-bit score 127", 8, 100, 6, 1, 6, 1, 1, 4, 27, q100, q100},
        {"16-bit score 32767", 16, 100, 6, 1, 6, 1, 1, 4, 32467, q300, q300},
        {"16-bit query length 32767", 16, 100, 6, 1, 6, 1, 1, 4, 30, seq(60, 4), qlong},
        {"16-bit lengths 32767 / 32766, score 32767", 16, 100, 6, 1, 6, 1, 1, 4, 1, qlong, qlong.substr(0, 32766)},
    };
    long bad = 0;
    for (auto &c : cs) {
        hdr[1] = c.o_del; hdr[2] = c.e_del; hdr[3] = c.o_ins; hdr[4] = c.e_ins; hdr[5] = 100;
        hdr[6] = 5; hdr[7] = 5; hdr[8] = c.a; hdr[9] = c.b;
        Task t; t.h0 = c.h0;
        t.ref.assign(c.ref.begin(), c.ref.end()); t.qer.assign(c.qer.begin(), c.qer.end());
        t.len1 = t.ref.size(); t.len2 = t.qer.size();
        std::vector<const Task *> v(1, &t);
        int par[8]; params(0, par);
        Packed a, b; a.build(v); b.build(v);
        stock_run(par, c.bits, c.w, a.p.data(), 1, a.ref.data(), a.qer.data());
        new_run(par, c.bits, c.w, b.p.data(), 1, b.ref.data(), b.qer.data());
        int oa[6], ob[6]; a.out(0, oa); b.out(0, ob);
        long sb = bad_state;
        compare_state(c.bits, c.name, 0);
        bool ok = !memcmp(oa, ob, sizeof(oa)) && sb == bad_state;
        printf("%-44s stock score %d tle %d qle %d gscore %d gtle %d max_off %d | new %s\n", c.name,
               oa[0], oa[1], oa[3], oa[4], oa[2], oa[5], ok ? "identical (outputs and DP state)" : "DIFFERENT");
        if (!ok) bad++;
    }
    // F[ncol] = 0 at ncol = 32767: no overrun, the row is zero afterwards
    // (only the stale cell's row; filled with 0x55 before the call).
    {
        hdr[1] = 6; hdr[2] = 1; hdr[3] = 6; hdr[4] = 1; hdr[8] = 1; hdr[9] = 4;
        Task t; t.h0 = 30;
        std::string r = seq(60, 4);
        t.ref.assign(r.begin(), r.end()); t.qer.assign(qlong.begin(), qlong.end());
        t.len1 = t.ref.size(); t.len2 = t.qer.size();
        std::vector<const Task *> v(1, &t);
        int par[8]; params(0, par);
        Packed a, b; a.build(v); b.build(v);
        const void *f[2], *h[2], *hv[2];
        size_t n = stock_run_bufs(16, &f[0], &h[0], &hv[0]);   // last objects: same parameters as above
        new_run_bufs(16, &f[1], &h[1], &hv[1]);
        memset((void *)f[0], 0x55, n);
        memset((void *)f[1], 0x55, n);
        stock_run(par, 16, 100, a.p.data(), 1, a.ref.data(), a.qer.data());
        new_run(par, 16, 100, b.p.data(), 1, b.ref.data(), b.qer.data());
        int oa[6], ob[6]; a.out(0, oa); b.out(0, ob);
        long sb = bad_state;
        compare_state(16, "F[ncol] at 32767", 0);
        new_run_bufs(16, &f[1], &h[1], &hv[1]);
        const int16_t *F = (const int16_t *)f[1];
        bool ok = !memcmp(oa, ob, sizeof(oa)) && sb == bad_state && F[32767 * 32] == 0 && F[32767 * 32 + 31] == 0;
        printf("%-44s %s\n", "F[ncol] = 0 at ncol 32767", ok ? "ok" : "FAILED");
        if (!ok) bad++;
    }
    // Review counterexample (wrapping parameters): a = 1, mismatch 100, gap
    // opens 100, extensions 1, end bonus 5, zdrop 100, w = 100.  Task A alone
    // vs after 63 B tasks in one 64-lane 8-bit group: the stock(-z) kernel gives
    // A different results (a wrapped m11 - 101 survives in F[4] only in the
    // mixed group), so such runs must keep the stock grouping
    // (bsw_params_no_wrap rejects these parameters; lazy_test checks
    // the run-level fallback end to end).  Here: new == reference for both
    // groupings, and the two groupings indeed differ.
    {
        hdr[1] = 100; hdr[2] = 1; hdr[3] = 100; hdr[4] = 1; hdr[5] = 100; hdr[6] = 5; hdr[7] = 5;
        hdr[8] = 1; hdr[9] = 100;
        Task A, B;
        auto enc = [](const char *x) { std::vector<uint8_t> v; for (; *x; x++) v.push_back(*x == 'A' ? 0 : *x == 'C' ? 1 : *x == 'G' ? 2 : 3); return v; };
        A.ref = enc("GTATT"); A.qer = enc("ACGG"); A.h0 = 19;
        B.ref = enc("A"); B.qer = enc("GAAGTAAA"); B.h0 = 38;
        A.len1 = A.ref.size(); A.len2 = A.qer.size(); B.len1 = B.ref.size(); B.len2 = B.qer.size();
        int resA[2][6];
        for (int g = 0; g < 2; g++) {
            std::vector<const Task *> v;
            if (g == 1) for (int k = 0; k < 63; k++) v.push_back(&B);
            v.push_back(&A);
            int par[8]; params(0, par);
            Packed a, b; a.build(v); b.build(v);
            stock_run(par, 8, 100, a.p.data(), a.n, a.ref.data(), a.qer.data());
            new_run(par, 8, 100, b.p.data(), b.n, b.ref.data(), b.qer.data());
            long sb = bad_state;
            compare_state(8, "review counterexample", g);
            bool ok = sb == bad_state;
            for (int i = 0; i < a.n; i++) {
                int oa[6], ob[6]; a.out(i, oa); b.out(i, ob);
                if (memcmp(oa, ob, sizeof(oa))) ok = false;
                if (i == a.n - 1) memcpy(resA[g], oa, sizeof(oa));
            }
            printf("%-44s A: score %d gscore %d gtle %d | new %s\n", g ? "counterexample, A after 63 x B" : "counterexample, A alone",
                   resA[g][0], resA[g][4], resA[g][2], ok ? "identical (outputs and DP state)" : "DIFFERENT");
            if (!ok) bad++;
        }
        printf("%-44s %s\n", "counterexample: A depends on its group", memcmp(resA[0], resA[1], sizeof(resA[0])) ? "yes (as reported; runs with such parameters keep the stock grouping)" : "no");
    }
    printf("%s\n", bad ? "REGRESS FAILED" : "REGRESS OK");
    return bad ? 1 : 0;
}

// Task statistics: routing between the 8- and 16-bit kernels, band retries,
// and the SIMD padding of the groups as formed by the wrappers.
static int stats(const char *path)
{
    FILE *f = open_dump(path);
    Batch b;
    long cnt[3][2] = {{0}}, retry[3] = {0}, why[4] = {0}, lanes8 = 0, lanes16 = 0, g8 = 0, g16 = 0;
    double rows_used[2] = {0, 0}, rows_alloc[2] = {0, 0}, cols_used[2] = {0, 0}, cols_alloc[2] = {0, 0};
    long fit8 = 0;
    while (read_batch(f, b)) {
        int ci = b.bits == 8 ? 0 : b.bits == 16 ? 1 : 2;
        cnt[ci][b.side] += b.t.size();
        if (b.w != hdr[10]) retry[ci] += b.t.size();
        if (ci == 2) continue;
        int W = ci == 0 ? 64 : 32;
        for (size_t g = 0; g < b.t.size(); g += W) {
            int m1 = 0, m2 = 0; long s1 = 0, s2 = 0;
            for (size_t k = g; k < g + W && k < b.t.size(); k++) {
                m1 = std::max(m1, b.t[k].len1); m2 = std::max(m2, b.t[k].len2);
                s1 += b.t[k].len1; s2 += b.t[k].len2;
            }
            rows_used[ci] += s1; rows_alloc[ci] += (double)m1 * W;
            cols_used[ci] += s2; cols_alloc[ci] += (double)m2 * W;
            if (ci) g16++; else g8++;
        }
        if (ci == 1) for (auto &t : b.t) {
            int mv = t.h0 + std::min(t.len1, t.len2) * hdr[8];
            bool l1 = t.len1 >= 128, l2 = t.len2 >= 128, sc = mv >= 128;
            why[(l1 || l2) ? (sc ? 3 : 1) : (sc ? 2 : 0)]++;
            // could the task have used the 8-bit kernel if only the score bound mattered?
            if (!(l1 || l2) && sc && t.out[0] < 128 && t.out[4] < 128) fit8++;
        }
    }
    printf("tasks 8-bit L/R %ld %ld, 16-bit L/R %ld %ld, scalar L/R %ld %ld\n",
           cnt[0][0], cnt[0][1], cnt[1][0], cnt[1][1], cnt[2][0], cnt[2][1]);
    printf("band retries (w != %d): 8-bit %ld, 16-bit %ld, scalar %ld\n", hdr[10], retry[0], retry[1], retry[2]);
    printf("16-bit routing: neither?? %ld, length only %ld, score bound only %ld, both %ld\n", why[0], why[1], why[2], why[3]);
    printf("16-bit tasks with lengths <128, minval>=128 but final score,gscore <128: %ld\n", fit8);
    for (int k = 0; k < 2; k++)
        printf("%d-bit groups %ld: rows used/alloc %.3f, cols used/alloc %.3f\n", k ? 16 : 8, k ? g16 : g8,
               rows_used[k] / rows_alloc[k], cols_used[k] / cols_alloc[k]);
    return 0;
}

extern "C" void pair8_tail_print_stats() __attribute__((weak));

int main(int argc, char **argv)
{
    if (pair8_tail_print_stats) atexit(pair8_tail_print_stats);

    if (argc >= 3 && !strcmp(argv[1], "stats")) return stats(argv[2]);
    if (argc >= 2 && !strcmp(argv[1], "regress")) return regress();
    if (argc >= 4 && !strcmp(argv[1], "regroup"))
        return regroup(argv[2], atoi(argv[3]), argc > 4 ? atoi(argv[4]) : 0, argc > 5 ? atol(argv[5]) : 1L << 40);
    if (argc >= 3 && !strcmp(argv[1], "verify")) return verify(argv[2], argc > 3 && !strcmp(argv[3], "indep"));
    if (argc >= 4 && !strcmp(argv[1], "bench"))
        return bench(argv[2], argv[3], argc > 4 ? atoi(argv[4]) : 1, argc > 5 ? atol(argv[5]) : 1L << 40);
    if (argc >= 3 && !strcmp(argv[1], "abbench"))
        return abbench(argv[2], argc > 3 ? atoi(argv[3]) : 1, argc > 4 ? atol(argv[4]) : 1L << 40);
    if (argc >= 4 && !strcmp(argv[1], "synth")) return synth(strtoull(argv[2], 0, 10), atol(argv[3]));
    fprintf(stderr, "usage: bsw_test verify <dump> [indep] | bench <dump> <stock|new> [reps] [maxtasks] | synth <seed> <batches> | regress | stats <dump> | abbench <dump> [reps]\n");
    return 2;
}
