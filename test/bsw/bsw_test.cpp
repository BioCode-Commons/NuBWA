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
#include <random>
#include <algorithm>
#include <chrono>
#include "bandedSWA.h"

uint64_t prof[10][112];

extern "C" void stock_run(const int *par, int bits, int w, SeqPair *p, int n, uint8_t *ref, uint8_t *qer);
extern "C" void new_run(const int *par, int bits, int w, SeqPair *p, int n, uint8_t *ref, uint8_t *qer);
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

static long run_check(run_fn fn, const char *name, int side, int bits, int w,
                      const std::vector<const Task *> &ts, long &bad, bool verbose)
{
    int par[8]; params(side, par);
    Packed pk; pk.build(ts);
    fn(par, bits, w, pk.p.data(), pk.n, pk.ref.data(), pk.qer.data());
    long nbad = 0;
    for (int i = 0; i < pk.n; i++) {
        int o[6]; pk.out(i, o);
        if (memcmp(o, ts[i]->out, sizeof(o))) {
            nbad++;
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

static int verify(const char *path, bool indep)
{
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
            nshuf += run_check(stock_run, "stock-shuffled", k >> 1, (k & 1) ? 16 : 8, poolw[k], sub, bad_shuf, true);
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
        if (indep && b.bits != 0) {
            for (auto t : v) {
                std::vector<const Task *> one(1, t);
                nsingle += run_check(stock_run, "stock-single", b.side, b.bits, b.w, one, bad_single, true);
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
    printf("stock-replay mismatches %ld\nnew mismatches %ld\n", bad_stock, bad_new);
    if (indep) printf("stock single-lane mismatches %ld / %ld\nstock shuffled mismatches %ld / %ld\n",
                      bad_single, nsingle, bad_shuf, nshuf);
    return (bad_stock || bad_new || bad_single || bad_shuf) ? 1 : 0;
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
    return 0;
}

// Synthetic edge cases: random/related sequences, N bases, indels, long
// sequences, h0 near the 8/16-bit routing limits, mixed lengths per batch.
static int synth(uint64_t seed, long nbatches)
{
    std::mt19937_64 rng(seed);
    hdr[1] = 6; hdr[2] = 1; hdr[3] = 6; hdr[4] = 1; hdr[5] = 100; hdr[6] = 5; hdr[7] = 5; hdr[8] = 1; hdr[9] = 4; hdr[10] = 100;
    long bad = 0, tot = 0;
    for (long bi = 0; bi < nbatches; bi++) {
        int bits = (rng() % 3 == 0) ? 8 : 16;
        int side = rng() & 1;
        // occasionally vary scoring parameters
        if (rng() % 8 == 0) {
            hdr[1] = 1 + rng() % 10; hdr[2] = 1 + rng() % 3; hdr[3] = 1 + rng() % 10; hdr[4] = 1 + rng() % 3;
            hdr[5] = (rng() % 4 == 0) ? 0 : 1 + rng() % 200; hdr[6] = rng() % 10; hdr[7] = rng() % 10;
            hdr[8] = 1 + rng() % 2; hdr[9] = 1 + rng() % 6;
        } else {
            hdr[1] = 6; hdr[2] = 1; hdr[3] = 6; hdr[4] = 1; hdr[5] = 100; hdr[6] = 5; hdr[7] = 5; hdr[8] = 1; hdr[9] = 4;
        }
        int w = (rng() % 4 == 0) ? 1 + rng() % 400 : (100 << (rng() % 3));
        int n = 1 + rng() % (rng() % 4 == 0 ? 3 : 150);
        int mode = rng() % 6;
        int maxlen = bits == 8 ? 127 : (mode == 5 ? 3000 : 400);
        std::vector<Task> ts(n);
        for (auto &t : ts) {
            int lq, lr;
            for (;;) {
                lq = rng() % (maxlen + 1); lr = rng() % (maxlen + 1);
                if (rng() % 4 == 0) lq = rng() % 20;
                if (rng() % 8 == 0) lq = 0;
                if (rng() % 8 == 0) lr = 0;
                if (rng() % 3 == 0) lr = std::min(maxlen, lq + (int)(rng() % 120));
                int h0;
                int cap = bits == 8 ? 127 : 32767;
                int mn = std::min(lr, lq) * hdr[8];
                if (cap - mn <= 0) continue;
                switch (rng() % 4) {
                    case 0: h0 = rng() % (cap - mn); break;            // anything that fits
                    case 1: h0 = std::max(0, cap - mn - 1 - (int)(rng() % 3)); break;  // near the limit
                    case 2: h0 = 1 + rng() % 60; break;
                    default: h0 = rng() % 200; break;
                }
                if (h0 + mn >= cap) continue;
                t.h0 = h0;
                break;
            }
            // query: random; reference: mutated copy of the query (subs, indels) or random
            t.qer.resize(lq);
            int nrate = rng() % 5 == 0 ? 20 : 0;  // percent of N
            for (auto &c : t.qer) c = (int)(rng() % 100) < nrate ? 4 : rng() % 4;
            t.ref.clear();
            if (rng() % 5 == 0) {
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
    }
    printf("synthetic tasks %ld, new vs stock mismatches %ld\n", tot, bad);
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

int main(int argc, char **argv)
{
    if (argc >= 3 && !strcmp(argv[1], "stats")) return stats(argv[2]);
    if (argc >= 3 && !strcmp(argv[1], "verify")) return verify(argv[2], argc > 3 && !strcmp(argv[3], "indep"));
    if (argc >= 4 && !strcmp(argv[1], "bench"))
        return bench(argv[2], argv[3], argc > 4 ? atoi(argv[4]) : 1, argc > 5 ? atol(argv[5]) : 1L << 40);
    if (argc >= 4 && !strcmp(argv[1], "synth")) return synth(strtoull(argv[2], 0, 10), atol(argv[3]));
    fprintf(stderr, "usage: bsw_test verify <dump> [indep] | bench <dump> <stock|new> [reps] [maxtasks] | synth <seed> <batches>\n");
    return 2;
}
