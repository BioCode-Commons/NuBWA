/*************************************************************************************
                           The MIT License

   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
   Copyright (C) 2019  Intel Corporation, Heng Li.

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.

Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
         Heng Li <hli@jimmy.harvard.edu>
*****************************************************************************************/

#include <iostream>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "kstring.h"
#include "bwamem.h"
#include "kvec.h"
#include "utils.h"
#include "ksw.h"
#include "bandedSWA.h"
#include "kswv.h"
#include "p5_counters.h"
#include "rescue_util.h"
#include "rescue_insert.h"
#include "bsw_buffer.h"
#include <vector>
#include <memory>
#ifdef BWAOPT_PESTAT_HIST
#include <algorithm>
#endif

#if __AVX512BW__ && !MAINY && !SORT_PAIRS && !P5_COUNTERS && !RDT && !defined(BWAOPT_SCALAR_ORACLE)
#include <new>
#define KSWV_LINKED_REVERSE_BAND 1

struct RescueReverseByteProducer {
    static ReverseBandResult run(kswv &sw, SeqPair *pairs, int count,
        const SeqPair *original, int result_count, uint8_t *ref, size_t ref_size,
        uint8_t *query, size_t query_size, kswr_t *aln)
    {
        return sw.getScores8ReverseLinked(pairs, count, original, result_count, ref, ref_size,
                                          query, query_size, aln);
    }
};

static bool rescue_reverse_band_requested()
{
    static const bool on = [] {
        const char *value = getenv("BWAOPT_RESCUE_REVERSE_BAND");
        return value && value[0] == '1' && value[1] == '\0';
    }();
    return on;
}

#ifdef BWAOPT_RESCUE_REVERSE_BAND_AUDIT
static const char *reverse_band_route(ReverseBandStatus status)
{
    switch (status) {
        case ReverseBandStatus::empty: return "empty";
        case ReverseBandStatus::applied: return "applied";
        case ReverseBandStatus::guard_fallback: return "native_guard";
        case ReverseBandStatus::stop_fallback: return "native_stop";
        case ReverseBandStatus::invalid_input: return "invalid_input";
    }
    return "unknown";
}
#endif
#else
#define KSWV_LINKED_REVERSE_BAND 0
#endif


#if KSWV_LINKED_REVERSE_BAND && !MATE_SORT
#include "rescue_orientation_scan.h"

static bool rescue_orientation_requested()
{
    static const bool on = [] {
        const char *value = getenv("BWAOPT_RESCUE_ORIENTATION_SCAN");
        return value && value[0] == '1' && value[1] == '\0';
    }();
    return on;
}
#endif

/* Per-thread mate-rescue scratch state (valid within one read pair).
 * rev[k]  : reverse complement of s[k].seq, built once per pair instead of once
 *           per rescue window (same bytes as the per-window loop).
 * fx_ma   : region list that is known to be a fixed point of the rescue dedup
 *           (output of mem_sort_dedup_patch(opt,0,0,0,...) with nothing
 *           inserted since); see rescue_dedup(). */
struct rescue_tls_t {
    const uint8_t *src[2];
    int len[2];
    std::vector<uint8_t> rev[2];
    const mem_alnreg_v *fx_ma;
    const mem_alnreg_v *ins_ma;  // fixed point + exactly one region inserted at ins_idx
    int ins_idx;
    mem_alnreg_v b[2];
    rescue_tls_t(): src{0,0}, len{0,0}, fx_ma(0), ins_ma(0), ins_idx(-1) { kv_init(b[0]); kv_init(b[1]); }
    ~rescue_tls_t() { free(b[0].a); free(b[1].a); }
};
static inline rescue_tls_t &rescue_tls() { static thread_local rescue_tls_t t; return t; }

#ifdef BWAOPT_RESCUE_INSERT_DIAGNOSTIC
thread_local rescue_insert_metrics *rescue_insert_current;
struct rescue_insert_timings {
    struct totals {
        uint64_t calls, ticks, regions, cord, visited, legacy_cached, old_regions;
        uint64_t legacy_survivor, legacy_survivor_ticks;
    } route[(int)rescue_insert_result::count] = {};
    ~rescue_insert_timings()
    {
        static const char *names[] = {"disabled", "unproven", "no_cache", "unsupported",
            "end_tie", "redundant", "rid_geometry", "score_tie", "survivor"};
        for (int i = 0; i < (int)rescue_insert_result::count; ++i) {
            const totals &r = route[i];
            if (!r.calls) continue;
            fprintf(stderr, "[RESCUE-INSERT] route=%s calls=%llu ticks=%llu old_regions=%llu "
                    "visited=%llu cord_bytes=%llu region_bytes=%llu legacy_cached=%llu "
                    "legacy_survivor=%llu legacy_survivor_ticks=%llu\n",
                    names[i], (unsigned long long)r.calls, (unsigned long long)r.ticks,
                    (unsigned long long)r.old_regions, (unsigned long long)r.visited,
                    (unsigned long long)(r.cord * sizeof(int)),
                    (unsigned long long)(r.regions * sizeof(mem_alnreg_t)),
                    (unsigned long long)r.legacy_cached, (unsigned long long)r.legacy_survivor,
                    (unsigned long long)r.legacy_survivor_ticks);
        }
    }
};
static thread_local rescue_insert_timings insert_timings;
#endif

static void rescue_pair_begin(const bseq1_t s[2])
{
    rescue_tls_t &T = rescue_tls();
    for (int k = 0; k < 2; ++k) {
        const uint8_t *ms = (const uint8_t*) s[k].seq;
        int l_ms = s[k].l_seq;
        if ((int)T.rev[k].size() < l_ms) T.rev[k].resize(l_ms);
        uint8_t *rev = T.rev[k].data();
        for (int i = 0; i < l_ms; ++i) rev[l_ms - 1 - i] = ms[i] < 4? 3 - ms[i] : 4;
        T.src[k] = ms; T.len[k] = l_ms;
    }
    T.fx_ma = 0; T.ins_ma = 0;
    extern void mem_sort_dedup_cache_reset();
    mem_sort_dedup_cache_reset();
}

static inline const uint8_t *rescue_rev(const uint8_t *ms, int l_ms)
{
    rescue_tls_t &T = rescue_tls();
    for (int k = 0; k < 2; ++k)
        if (T.src[k] == ms && T.len[k] == l_ms) return T.rev[k].data();
    assert(0);
    return 0;
}

/* Rescue dedup. mem_sort_dedup_patch with bns == 0 never patches. When its
 * output y passes the test in sort_dedup_impl() (all regions have re > rb and
 * qe > qb, 0 <= mask_level_redun < 1, nothing marked identical, consistent rid
 * layout in end order), every pair of kept regions that could be redundant was
 * compared in that pass (for equal ends the redundancy test is symmetric), so
 * y is pairwise non-redundant and its (score, rb, qb) keys are distinct: a
 * second call removes nothing and its final introsort has a unique result,
 * i.e. f(y) == y. So when nothing was inserted since the previous rescue dedup
 * of the same list, the call is skipped; when exactly one region was inserted,
 * only the comparisons involving it are evaluated (newi). */
static inline void rescue_dedup(const mem_opt_t *opt, mem_alnreg_v *ma)
{
    extern int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                                    const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a);
    extern int mem_sort_dedup_rescue(const mem_opt_t *opt, int n, mem_alnreg_t *a, int newi,
                                     const void *key, int *fixed_point);
    int fxp = 0;
    rescue_tls_t &T = rescue_tls();
    P5C_ADD(P5C_DEDUP_CALLS, 1);
    if (T.fx_ma == ma) { P5C_ADD(P5C_DEDUP_NOINSERT, 1); return; }
#if P5_COUNTERS
    struct p5_dd_t { uint64_t t; ~p5_dd_t() { P5C_ADD(P5C_T_DEDUP, __rdtsc() - t); } } p5_dd = { __rdtsc() };
#endif
    P5C_ADD(P5C_DEDUP_N, ma->n);
    P5C_ONLY(if (ma->n >= 17) P5C_ADD(P5C_DEDUP_N_GE17, 1); int n0 = ma->n;)
#if P5_COUNTERS
    P5C_ADD(P5C_DEDUP_N2, (uint64_t)ma->n * ma->n);
    if (ma->n > p5c_get()->v[P5C_DEDUP_NMAX]) p5c_get()->v[P5C_DEDUP_NMAX] = ma->n;
#endif
    if (T.ins_ma == ma) {
        P5C_ADD(P5C_DEDUP_INSERT1, 1);
        P5C_TICK(p5i);
        ma->n = mem_sort_dedup_rescue(opt, ma->n, ma->a, T.ins_idx, ma, &fxp);
#if P5_COUNTERS
        P5C_ADD(P5C_T_DEDUP_INS1, __rdtsc() - p5i);
#endif
    } else
        ma->n = mem_sort_dedup_rescue(opt, ma->n, ma->a, -1, ma, &fxp);
    T.ins_ma = 0;
    P5C_ADD(P5C_DEDUP_REMOVED, n0 - ma->n);
    T.fx_ma = fxp? ma : 0;
}
#if P5_COUNTERS
#include <vector>
static thread_local std::vector<uint8_t> p5_sw_unc, p5_sw_used;
static thread_local int p5_cur_unc = 0;
void p5_chunk_end(int64_t pcnt)
{
    for (int64_t k = 0; k < pcnt && k < (int64_t)p5_sw_used.size(); ++k)
        if (!p5_sw_used[k]) { P5C_ADD(P5C_SW_WASTED, 1); if (!p5_sw_unc[k]) P5C_ADD(P5C_SW_WASTED_CERTAIN, 1); }
}
#endif

#ifdef USE_MALLOC_WRAPPERS
#  include "malloc_wrap.h"
#endif


#define MIN_RATIO     0.8
#define MIN_DIR_CNT   10
#define MIN_DIR_RATIO 0.05
#define OUTLIER_BOUND 2.0
#define MAPPING_BOUND 3.0
#define MAX_STDDEV    4.0

extern tprof_row tprof[LIM_R];

static inline int mem_infer_dir(int64_t l_pac, int64_t b1, int64_t b2, int64_t *dist)
{
    int64_t p2;
    int r1 = (b1 >= l_pac), r2 = (b2 >= l_pac);
    p2 = r1 == r2? b2 : (l_pac<<1) - 1 - b2; // p2 is the coordinate of read 2 on the read 1 strand
    *dist = p2 > b1? p2 - b1 : b1 - p2;
    return (r1 == r2? 0 : 1) ^ (p2 > b1? 0 : 3);
}


#if KSWV_LINKED_REVERSE_BAND && !MATE_SORT && defined(BWAOPT_RESCUE_ORIENTATION_AUDIT)
static void rescue_orientation_audit(int phase, int64_t l_pac, int64_t anchor,
                                     const mem_pestat_t pes[4], const mem_alnreg_v *ma,
                                     const int observed[4], bool handled)
{
    int expected[4];
    unsigned active = 0;
    for (int r = 0; r < 4; ++r) {
        expected[r] = pes[r].failed ? 1 : 0;
        active += !expected[r];
    }
    for (size_t i = 0; i < ma->n; ++i) {
        int64_t dist;
        const int r = mem_infer_dir(l_pac, anchor, ma->a[i].rb, &dist);
        if (dist >= pes[r].low && dist <= pes[r].high) expected[r] = 1;
    }
    for (int r = 0; r < 4; ++r) assert(expected[r] == observed[r]);

    const bool all_skip = observed[0] + observed[1] + observed[2] + observed[3] == 4;
    const unsigned route = !handled ? 0 : active == 0 ? 1 : all_skip ? 2 : 3;
    static thread_local unsigned reported[2] = {};
    if (!(reported[phase] & (1u << route))) {
        reported[phase] |= 1u << route;
        static const char *const names[] = {"native", "all_failed", "hit", "miss"};
        fprintf(stderr, "[RESCUE-ORIENTATION] phase=%s route=%s\n",
                phase == 0 ? "pre" : "post", names[route]);
    }
}
#endif

static int cal_sub(const mem_opt_t *opt, mem_alnreg_v *r)
{
    int j;
    for (j = 1; j < r->n; ++j) { // choose unique alignment
        int b_max = r->a[j].qb > r->a[0].qb? r->a[j].qb : r->a[0].qb;
        int e_min = r->a[j].qe < r->a[0].qe? r->a[j].qe : r->a[0].qe;
        if (e_min > b_max) { // have overlap
            int min_l = r->a[j].qe - r->a[j].qb < r->a[0].qe - r->a[0].qb? r->a[j].qe - r->a[j].qb : r->a[0].qe - r->a[0].qb;
            if (e_min - b_max >= min_l * opt->mask_level) break; // significant overlap
        }
    }
    return j < r->n? r->a[j].score : opt->min_seed_len * opt->a;
}

void mem_pestat(const mem_opt_t *opt, int64_t l_pac, int n,
                const mem_alnreg_v *regs, mem_pestat_t pes[4])
{
    int i, d, max;
    uint64_v isize[4];
    
    memset(pes, 0, 4 * sizeof(mem_pestat_t));
    // memset(isize, 0, sizeof(kvec_t(int)) * 4);
    memset(isize, 0, sizeof(uint64_v) * 4);
#ifdef BWAOPT_PESTAT_HIST
    constexpr int max_hist_distance = 10000;
    static const bool use_histogram = [] {
        const char *setting = getenv("BWAOPT_PESTAT_HIST");
        return setting && strcmp(setting, "1") == 0;
    }();
    const size_t stride = use_histogram && n > 1 && opt->max_ins > 0 && opt->max_ins <= max_hist_distance
        ? size_t(opt->max_ins) + 1 : 0;
    uint32_t *bins = stride ? static_cast<uint32_t *>(calloc(4 * stride, sizeof(uint32_t))) : nullptr;
    uint64_t *sorted = nullptr;
    // Each bin can receive at most n/2 increments, within uint32_t.
    const auto collect_pairs = [&] {
#endif
    for (i = 0; i < n>>1; ++i) {
        int dir;
        int64_t is;
        mem_alnreg_v *r[2];
        r[0] = (mem_alnreg_v*)&regs[i<<1|0];
        r[1] = (mem_alnreg_v*)&regs[i<<1|1];
        if (r[0]->n == 0 || r[1]->n == 0) continue;
        if (cal_sub(opt, r[0]) > MIN_RATIO * r[0]->a[0].score) continue;
        if (cal_sub(opt, r[1]) > MIN_RATIO * r[1]->a[0].score) continue;
        if (r[0]->a[0].rid != r[1]->a[0].rid) continue; // not on the same chr
        dir = mem_infer_dir(l_pac, r[0]->a[0].rb, r[1]->a[0].rb, &is);
        if (is && is <= opt->max_ins) {
#ifdef BWAOPT_PESTAT_HIST
            if (bins) {
                ++bins[size_t(dir) * stride + is];
                ++isize[dir].n;
                continue;
            }
#endif
            kv_push(uint64_t, isize[dir], is);
        }
    }
#ifdef BWAOPT_PESTAT_HIST
    };
    collect_pairs();
    if (bins) {
        size_t largest = 0;
        for (const auto &q : isize) largest = std::max(largest, q.n);
        if (largest >= MIN_DIR_CNT) {
            if (largest <= SIZE_MAX / sizeof(uint64_t))
                sorted = static_cast<uint64_t *>(malloc(largest * sizeof(uint64_t)));
            if (!sorted) {
                // No diagnostics or output have consumed the counts yet.
                free(bins);
                bins = nullptr;
                memset(isize, 0, sizeof(isize));
                collect_pairs();
            }
        }
    }
#endif
    if (bwa_verbose >= 3) fprintf(stderr, "[0000][PE] # candidate unique pairs for (FF, FR, RF, RR): (%ld, %ld, %ld, %ld)\n", isize[0].n, isize[1].n, isize[2].n, isize[3].n);
    for (d = 0; d < 4; ++d) { // TODO: this block is nearly identical to the one in bwtsw2_pair.c. It would be better to merge these two.
        mem_pestat_t *r = &pes[d];
        uint64_v *q = &isize[d];
        int p25, p50, p75, x;
        if (q->n < MIN_DIR_CNT) {
            fprintf(stderr, "[0000][PE] skip orientation %c%c as there are not enough pairs\n", "FR"[d>>1&1], "FR"[d&1]);
            r->failed = 1;
            free(q->a);
            continue;
        } else fprintf(stderr, "[0000][PE] analyzing insert size distribution for orientation %c%c...\n", "FR"[d>>1&1], "FR"[d&1]);
#ifdef BWAOPT_PESTAT_HIST
        if (bins) {
            const uint32_t *hist = bins + size_t(d) * stride;
            uint64_t *next = sorted;
            for (size_t dist = 1; dist < stride; ++dist)
                next = std::fill_n(next, hist[dist], uint64_t(dist));
            q->a = sorted;
        } else
#endif
        ks_introsort_64(q->n, q->a);
        p25 = q->a[(int)(.25 * q->n + .499)];
        p50 = q->a[(int)(.50 * q->n + .499)];
        p75 = q->a[(int)(.75 * q->n + .499)];
        r->low  = (int)(p25 - OUTLIER_BOUND * (p75 - p25) + .499);
        if (r->low < 1) r->low = 1;
        r->high = (int)(p75 + OUTLIER_BOUND * (p75 - p25) + .499);
        fprintf(stderr, "[0000][PE] (25, 50, 75) percentile: (%d, %d, %d)\n", p25, p50, p75);
        fprintf(stderr, "[0000][PE] low and high boundaries for computing mean and std.dev: (%d, %d)\n", r->low, r->high);
        for (i = x = 0, r->avg = 0; i < q->n; ++i)
            if (q->a[i] >= r->low && q->a[i] <= r->high)
                r->avg += q->a[i], ++x;
        assert(x != 0);
        r->avg /= x;
        for (i = 0, r->std = 0; i < q->n; ++i)
            if (q->a[i] >= r->low && q->a[i] <= r->high)
                r->std += (q->a[i] - r->avg) * (q->a[i] - r->avg);
        r->std = sqrt(r->std / x);
        fprintf(stderr, "[0000][PE] mean and std.dev: (%.2f, %.2f)\n", r->avg, r->std);
        r->low  = (int)(p25 - MAPPING_BOUND * (p75 - p25) + .499);
        r->high = (int)(p75 + MAPPING_BOUND * (p75 - p25) + .499);
        if (r->low  > r->avg - MAX_STDDEV * r->std) r->low  = (int)(r->avg - MAX_STDDEV * r->std + .499);
        if (r->high < r->avg + MAX_STDDEV * r->std) r->high = (int)(r->avg + MAX_STDDEV * r->std + .499);
        if (r->low < 1) r->low = 1;
        fprintf(stderr, "[0000][PE] low and high boundaries for proper pairs: (%d, %d)\n", r->low, r->high);
#ifdef BWAOPT_PESTAT_HIST
        if (!bins)
#endif
        free(q->a);
    }
#ifdef BWAOPT_PESTAT_HIST
    free(sorted);
    free(bins);
#endif
    for (d = 0, max = 0; d < 4; ++d)
        max = max > isize[d].n? max : isize[d].n;
    for (d = 0; d < 4; ++d)
        if (pes[d].failed == 0 && isize[d].n < max * MIN_DIR_RATIO) {
            pes[d].failed = 1;
            fprintf(stderr, "[0000][PE] skip orientation %c%c\n", "FR"[d>>1&1], "FR"[d&1]);
        }
}

int mem_matesw(const mem_opt_t *opt, const bntseq_t *bns,
               const uint8_t *pac, const mem_pestat_t pes[4],
               const mem_alnreg_t *a, int l_ms, const uint8_t *ms,
               mem_alnreg_v *ma, int tid)
{
    extern int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                                    const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a);
    #if MATE_SORT
    extern int mem_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                               const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a);
    extern void sort_alnreg_re(int n, mem_alnreg_t* a);
    extern void sort_alnreg_score(int n, mem_alnreg_t* a);
    #endif
    
    //int tid = omp_get_thread_num();
    int64_t l_pac = bns->l_pac;
    int i, r, skip[4], n = 0, rid = -1;
    for (r = 0; r < 4; ++r)
        skip[r] = pes[r].failed? 1 : 0;


    for (i = 0; i < ma->n; ++i) { // check which orinentation has been found
        int64_t dist;
        r = mem_infer_dir(l_pac, a->rb, ma->a[i].rb, &dist);
        
        if (dist >= pes[r].low && dist <= pes[r].high) {
            skip[r] = 1;
        }
    }

    if (skip[0] + skip[1] + skip[2] + skip[3] == 4) return 0; // consistent pair exist; no need to perform SW

    for (r = 0; r < 4; ++r) {
        int is_rev, is_larger;
        uint8_t *seq, *rev = 0, *ref = 0;
        int64_t rb, re;
        if (skip[r]) continue;
        is_rev = (r>>1 != (r&1)); // whether to reverse complement the mate
        is_larger = !(r>>1); // whether the mate has larger coordinate
        if (is_rev) {
            rev = (uint8_t*) malloc(l_ms); // this is the reverse complement of $ms
            assert(rev != NULL);
            for (i = 0; i < l_ms; ++i) rev[l_ms - 1 - i] = ms[i] < 4? 3 - ms[i] : 4;
            seq = rev;
        } else seq = (uint8_t*)ms;
        if (!is_rev) {
            rb = is_larger? a->rb + pes[r].low : a->rb - pes[r].high;
            re = (is_larger? a->rb + pes[r].high: a->rb - pes[r].low) + l_ms; // if on the same strand, end position should be larger to make room for the seq length
        } else {
            rb = (is_larger? a->rb + pes[r].low : a->rb - pes[r].high) - l_ms; // similarly on opposite strands
            re = is_larger? a->rb + pes[r].high: a->rb - pes[r].low;
        }
        if (rb < 0) rb = 0;
        if (re > l_pac<<1) re = l_pac<<1;
        if (rb < re) ref = bns_fetch_seq(bns, pac, &rb, (rb+re)>>1, &re, &rid);
        if (a->rid == rid && re - rb >= opt->min_seed_len) { // no funny things happening
            kswr_t aln;
            mem_alnreg_t b;
            int tmp, xtra = KSW_XSUBO | KSW_XSTART | (l_ms * opt->a < 250? KSW_XBYTE : 0) | (opt->min_seed_len * opt->a);

            assert(ref !=0 && re - rb >= 0);
            aln = ksw_align2(l_ms, seq, re - rb, ref, 5,
                             opt->mat, opt->o_del, opt->e_del,
                             opt->o_ins, opt->e_ins, xtra, 0);
            
            memset(&b, 0, sizeof(mem_alnreg_t));
            if (aln.score >= opt->min_seed_len && aln.qb >= 0) { // something goes wrong if aln.qb < 0
                b.rid = a->rid;
                b.is_alt = a->is_alt;
                b.qb = is_rev? l_ms - (aln.qe + 1) : aln.qb;                                                                                                                                                                              
                b.qe = is_rev? l_ms - aln.qb : aln.qe + 1; 
                b.rb = is_rev? (l_pac<<1) - (rb + aln.te + 1) : rb + aln.tb;
                b.re = is_rev? (l_pac<<1) - (rb + aln.tb) : rb + aln.te + 1;
                b.score = aln.score;
                b.csub = aln.score2;
                b.secondary = -1;
                b.seedcov = (b.re - b.rb < b.qe - b.qb? b.re - b.rb : b.qe - b.qb) >> 1;

                kv_push(mem_alnreg_t, *ma, b); // make room for a new element
                
                #if !MATE_SORT
                // move b s.t. ma is sorted
                for (i = 0; i < ma->n - 1; ++i) // find the insertion point
                    if (ma->a[i].score < b.score) break;
                tmp = i;
                for (i = ma->n - 1; i > tmp; --i) ma->a[i] = ma->a[i-1];
                ma->a[i] = b;
                
                #else
                
                int resort = 0;
                for (i = 0; i < ma->n - 1; ++i) { // find the insertion point
                    if (ma->a[i].re == b.re) {
                        resort = 1;
                        break;
                    }
                    if (ma->a[i].re > b.re) {
                        break;
                    }
                }
                if (resort) {
                    // Don't know where to put this alignment. So let the scores decide
                    sort_alnreg_score(ma->n - 1, ma->a);
                    for (i = 0; i < ma->n - 1; ++i) { // find the insertion point
                        if (ma->a[i].score < b.score) {
                            break;
                        }
                    }
                    tmp = i;
                    for (i = ma->n - 1; i > tmp; --i) ma->a[i] = ma->a[i-1];
                    ma->a[i] = b;
                    // Now we can sort based on end position
                    sort_alnreg_re(ma->n, ma->a);
                }
                else {
                    tmp = i;
                    for (i = ma->n - 1; i > tmp; --i) ma->a[i] = ma->a[i-1];
                    ma->a[i] = b;
                }
                #endif
                tprof[PE26][tid] ++;
            }
            ++n;
        }
        #if !MATE_SORT
        if (n) ma->n = mem_sort_dedup_patch(opt, 0, 0, 0, ma->n, ma->a);
        #else
        if (n) ma->n = mem_dedup_patch(opt, 0, 0, 0, ma->n, ma->a); // sam_improvements
        #endif
        if (rev) free(rev);
        free(ref);
    }
    return n;
}

int mem_pair(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, const mem_pestat_t pes[4], bseq1_t s[2], mem_alnreg_v a[2], int id, int *sub, int *n_sub, int z[2], int n_pri[2])
{
    pair64_v v, u;
    int r, i, k, y[4], ret; // y[] keeps the last hit
    int64_t l_pac = bns->l_pac;
    kv_init(v); kv_init(u);
    for (r = 0; r < 2; ++r) { // loop through read number
        for (i = 0; i < n_pri[r]; ++i) {
            pair64_t key;
            mem_alnreg_t *e = &a[r].a[i];
            key.x = e->rb < l_pac? e->rb : (l_pac<<1) - 1 - e->rb; // forward position
            key.x = (uint64_t)e->rid<<32 | (key.x - bns->anns[e->rid].offset);
            key.y = (uint64_t)e->score << 32 | i << 2 | (e->rb >= l_pac)<<1 | r;
            kv_push(pair64_t, v, key);
        }
    }

    ks_introsort_128(v.n, v.a);
    y[0] = y[1] = y[2] = y[3] = -1;
    for (i = 0; i < v.n; ++i) {
        for (r = 0; r < 2; ++r) { // loop through direction
            int dir = r<<1 | (v.a[i].y>>1&1), which;
            if (pes[dir].failed) continue; // invalid orientation
            which = r<<1 | ((v.a[i].y&1)^1);
            if (y[which] < 0) continue; // no previous hits
            for (k = y[which]; k >= 0; --k) { // TODO: this is a O(n^2) solution in the worst case; remember to check if this loop takes a lot of time (I doubt)
                int64_t dist;
                int q;
                double ns;
                pair64_t *p;
                if ((v.a[k].y&3) != which) continue;
                dist = (int64_t)v.a[i].x - v.a[k].x;
                //printf("%d: %lld\n", k, dist);
                if (dist > pes[dir].high) break;
                if (dist < pes[dir].low)  continue;
                ns = (dist - pes[dir].avg) / pes[dir].std;
                q = (int)((v.a[i].y>>32) + (v.a[k].y>>32) + .721 * log(2. * erfc(fabs(ns) * M_SQRT1_2)) * opt->a + .499); // .721 = 1/log(4)
                if (q < 0) q = 0;
                p = kv_pushp(pair64_t, u);
                p->y = (uint64_t)k<<32 | i;
                p->x = (uint64_t)q<<32 | (hash_64(p->y ^ id<<8) & 0xffffffffU);
            }
        }
        y[v.a[i].y&3] = i;
    }
    if (u.n) { // found at least one proper pair
        int tmp = opt->a + opt->b;
        tmp = tmp > opt->o_del + opt->e_del? tmp : opt->o_del + opt->e_del;
        tmp = tmp > opt->o_ins + opt->e_ins? tmp : opt->o_ins + opt->e_ins;
        ks_introsort_128(u.n, u.a);
        i = u.a[u.n-1].y >> 32; k = u.a[u.n-1].y << 32 >> 32;
        z[v.a[i].y&1] = v.a[i].y<<32>>34; // index of the best pair
        z[v.a[k].y&1] = v.a[k].y<<32>>34;
        ret = u.a[u.n-1].x >> 32;
        *sub = u.n > 1? u.a[u.n-2].x>>32 : 0;
        for (i = (long)u.n - 2, *n_sub = 0; i >= 0; --i)
            if (*sub - (int)(u.a[i].x>>32) <= tmp) ++*n_sub;

    } else ret = 0, *sub = 0, *n_sub = 0;
    free(u.a); free(v.a);
    return ret;
}

void mem_aln2sam(const mem_opt_t *opt, const bntseq_t *bns, kstring_t *str, bseq1_t *s, int n, const mem_aln_t *list, int which, const mem_aln_t *m);

#define raw_mapq(diff, a) ((int)(6.02 * (diff) / (a) + .499))


int mem_sam_pe(const mem_opt_t *opt, const bntseq_t *bns,
               const uint8_t *pac, const mem_pestat_t pes[4],
               uint64_t id, bseq1_t s[2], mem_alnreg_v a[2], int tid)
{
    extern int mem_mark_primary_se(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id);
    extern int mem_approx_mapq_se(const mem_opt_t *opt, const mem_alnreg_t *a);
    extern void mem_reg2sam(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, bseq1_t *s, mem_alnreg_v *a, int extra_flag, const mem_aln_t *m);
    extern char **mem_gen_alt(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, const mem_alnreg_v *a, int l_query, const char *query);
    
    #if MATE_SORT
    extern void sort_alnreg_re(int n, mem_alnreg_t* a);
    extern void sort_alnreg_score(int n, mem_alnreg_t* a);
    extern int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                                    const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a);
    #endif
    
    int n = 0, i, j, z[2], o, subo, n_sub, extra_flag = 1, n_pri[2], n_aa[2];
    kstring_t str;
    mem_aln_t h[2], g[2], aa[2][2];

    str.l = str.m = 0; str.s = 0;
    memset(h, 0, sizeof(mem_aln_t) * 2);
    memset(g, 0, sizeof(mem_aln_t) * 2);

    n_aa[0] = n_aa[1] = 0;
    if (!(opt->flag & MEM_F_NO_RESCUE)) { // then perform SW for the best alignment

        mem_alnreg_v b[2];
        kv_init(b[0]); kv_init(b[1]);
        for (i = 0; i < 2; ++i)
            for (j = 0; j < a[i].n; ++j)
                if (a[i].a[j].score >= a[i].a[0].score  - opt->pen_unpaired)
                    kv_push(mem_alnreg_t, b[i], a[i].a[j]);

        #if MATE_SORT
        for (i = 0; i < 2; ++i) {
            sort_alnreg_re(a[!i].n, a[!i].a);
            int val = 0, swcount = 0;
            for (j = 0; j < b[i].n && j < opt->max_matesw; ++j) {
                int val = mem_matesw(opt, bns, pac, pes, &b[i].a[j], s[!i].l_seq, (uint8_t*)s[!i].seq, &a[!i], tid);
                n += val;
                swcount += val;
            }
            if (swcount > 0) {
                mem_alnreg_v* ma = &a[!i];
                ma->n = mem_sort_dedup_patch(opt, 0, 0, 0, ma->n, ma->a);
            }
            else {
                sort_alnreg_score(a[!i].n, a[!i].a);
            }
        }

        #else
        
        for (i = 0; i < 2; ++i)
            for (j = 0; j < b[i].n && j < opt->max_matesw; ++j) {
                int val = mem_matesw(opt, bns, pac, pes, &b[i].a[j], s[!i].l_seq, (uint8_t*)s[!i].seq, &a[!i], tid);
                n += val;
            }
        #endif
        free(b[0].a); free(b[1].a);     
    }

    n_pri[0] = mem_mark_primary_se(opt, a[0].n, a[0].a, id<<1|0);
    n_pri[1] = mem_mark_primary_se(opt, a[1].n, a[1].a, id<<1|1);

    #if V17
    if (opt->flag & MEM_F_PRIMARY5) {
        mem_reorder_primary5(opt->T, &a[0]);
        mem_reorder_primary5(opt->T, &a[1]);
    }
    #endif

    if (opt->flag&MEM_F_NOPAIRING) goto no_pairing;

    // pairing single-end hits
    if (n_pri[0] && n_pri[1] && (o = mem_pair(opt, bns, pac, pes, s, a, id, &subo, &n_sub, z, n_pri)) > 0)
    {
        int is_multi[2], q_pe, score_un, q_se[2];
        char **XA[2];
        // check if an end has multiple hits even after mate-SW
        for (i = 0; i < 2; ++i) {
            for (j = 1; j < n_pri[i]; ++j)
                if (a[i].a[j].secondary < 0 && a[i].a[j].score >= opt->T) break;
            is_multi[i] = j < n_pri[i]? 1 : 0;
        }
        if (is_multi[0] || is_multi[1]) goto no_pairing; // TODO: in rare cases, the true hit may be long but with low score
        // compute mapQ for the best SE hit
        score_un = a[0].a[0].score + a[1].a[0].score - opt->pen_unpaired;
        //q_pe = o && subo < o? (int)(MEM_MAPQ_COEF * (1. - (double)subo / o) * log(a[0].a[z[0]].seedcov + a[1].a[z[1]].seedcov) + .499) : 0;
        subo = subo > score_un? subo : score_un;
        q_pe = raw_mapq(o - subo, opt->a);
        if (n_sub > 0) q_pe -= (int)(4.343 * log(n_sub+1) + .499);
        if (q_pe < 0) q_pe = 0;
        if (q_pe > 60) q_pe = 60;

        q_pe = (int)(q_pe * (1. - .5 * (a[0].a[0].frac_rep + a[1].a[0].frac_rep)) + .499);

        // the following assumes no split hits
        if (o > score_un) { // paired alignment is preferred
            mem_alnreg_t *c[2];
            c[0] = &a[0].a[z[0]]; c[1] = &a[1].a[z[1]];
            for (i = 0; i < 2; ++i) {
                if (c[i]->secondary >= 0)
                    c[i]->sub = a[i].a[c[i]->secondary].score, c[i]->secondary = -2;
                q_se[i] = mem_approx_mapq_se(opt, c[i]);
            }

            q_se[0] = q_se[0] > q_pe? q_se[0] : q_pe < q_se[0] + 40? q_pe : q_se[0] + 40;
            q_se[1] = q_se[1] > q_pe? q_se[1] : q_pe < q_se[1] + 40? q_pe : q_se[1] + 40;
            extra_flag |= 2;

            // cap at the tandem repeat score
            q_se[0] = q_se[0] < raw_mapq(c[0]->score - c[0]->csub, opt->a)? q_se[0] : raw_mapq(c[0]->score - c[0]->csub, opt->a);
            q_se[1] = q_se[1] < raw_mapq(c[1]->score - c[1]->csub, opt->a)? q_se[1] : raw_mapq(c[1]->score - c[1]->csub, opt->a);

        } else { // the unpaired alignment is preferred
            z[0] = z[1] = 0;
            q_se[0] = mem_approx_mapq_se(opt, &a[0].a[0]);
            q_se[1] = mem_approx_mapq_se(opt, &a[1].a[0]);
        }
        for (i = 0; i < 2; ++i) {
            int k = a[i].a[z[i]].secondary_all;
            if (k >= 0 && k < n_pri[i]) { // switch secondary and primary if both of them are non-ALT
                assert(a[i].a[k].secondary_all < 0);
                for (j = 0; j < a[i].n; ++j)
                    if (a[i].a[j].secondary_all == k || j == k)
                        a[i].a[j].secondary_all = z[i];
                a[i].a[z[i]].secondary_all = -1;
            }
        }
        if (!(opt->flag & MEM_F_ALL)) {
            for (i = 0; i < 2; ++i)
                XA[i] = mem_gen_alt(opt, bns, pac, &a[i], s[i].l_seq, s[i].seq);
        } else XA[0] = XA[1] = 0;
        // write SAM
        for (i = 0; i < 2; ++i) {
            h[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, &a[i].a[z[i]]);
            h[i].mapq = q_se[i];

            h[i].flag |= 0x40<<i | extra_flag;
            h[i].XA = XA[i]? XA[i][z[i]] : 0;
            aa[i][n_aa[i]++] = h[i];
            if (n_pri[i] < a[i].n) { // the read has ALT hits
                mem_alnreg_t *p = &a[i].a[n_pri[i]];
                if (p->score < opt->T || p->secondary >= 0 || !p->is_alt) continue;
                g[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, p);
                g[i].flag |= 0x800 | 0x40<<i | extra_flag;
                g[i].XA = XA[i]? XA[i][n_pri[i]] : 0;
                aa[i][n_aa[i]++] = g[i];
            }
        }
        for (i = 0; i < n_aa[0]; ++i)
            mem_aln2sam(opt, bns, &str, &s[0], n_aa[0], aa[0], i, &h[1]); // write read1 hits
        
        assert(str.s != 0);
        s[0].sam = strdup(str.s); str.l = 0;
        for (i = 0; i < n_aa[1]; ++i)
            mem_aln2sam(opt, bns, &str, &s[1], n_aa[1], aa[1], i, &h[0]); // write read2 hits
        s[1].sam = str.s;
        if (strcmp(s[0].name, s[1].name) != 0) err_fatal(__func__, "paired reads have different names: \"%s\", \"%s\"\n", s[0].name, s[1].name);
        // free
        for (i = 0; i < 2; ++i) {
            free(h[i].cigar); free(g[i].cigar);
            if (XA[i] == 0) continue;
            for (j = 0; j < a[i].n; ++j) free(XA[i][j]);
            free(XA[i]);
        }
    } else goto no_pairing;

    return n;

no_pairing:
    for (i = 0; i < 2; ++i) {
        int which = -1;
        if (a[i].n) {
            if (a[i].a[0].score >= opt->T) which = 0;
            else if (n_pri[i] < a[i].n && a[i].a[n_pri[i]].score >= opt->T)
                which = n_pri[i];
        }
        if (which >= 0) h[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, &a[i].a[which]);
        else h[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, 0);
    }
    if (!(opt->flag & MEM_F_NOPAIRING) && h[0].rid == h[1].rid && h[0].rid >= 0) { // if the top hits from the two ends constitute a proper pair, flag it.
        int64_t dist;
        int d;
        d = mem_infer_dir(bns->l_pac, a[0].a[0].rb, a[1].a[0].rb, &dist);
        if (!pes[d].failed && dist >= pes[d].low && dist <= pes[d].high) extra_flag |= 2;
    }
    mem_reg2sam(opt, bns, pac, &s[0], &a[0], 0x41|extra_flag, &h[1]);
    mem_reg2sam(opt, bns, pac, &s[1], &a[1], 0x81|extra_flag, &h[0]);
    if (strcmp(s[0].name, s[1].name) != 0)
        err_fatal(__func__, "paired reads have different names: \"%s\", \"%s\"\n",
                  s[0].name, s[1].name);

    
    free(h[0].cigar); free(h[1].cigar);
    return n;
}

int mem_sam_pe_batch_pre(const mem_opt_t *opt, const bntseq_t *bns,
                         const uint8_t *pac, const mem_pestat_t pes[4],
                         uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                         mem_cache *mmc, int64_t &pcnt, int32_t &gcnt,
                         int32_t &maxRefLen, int32_t &maxQerLen,
                         int tid)
{
    //uint8_t *seqBufRef = mmc->seqBufLeftRef[tid*CACHE_LINE];
    //uint8_t *seqBufQer = mmc->seqBufLeftQer[tid*CACHE_LINE];
    // int64_t *wsize_buf = &(mmc->wsize_buf[tid]);

    //SeqPair *seqPairArray = mmc->seqPairArrayLeft128[tid];
    //int32_t *gar = (int32_t*) (mmc->seqPairArrayAux[tid]);
    // int64_t *wsize = &(mmc->wsize[tid]);
    
    int i, j, n_aa[2];
    kstring_t str;
    mem_aln_t h[2], g[2];
    // int tid = omp_get_thread_num();
    
    str.l = str.m = 0; str.s = 0;
    memset(h, 0, sizeof(mem_aln_t) * 2);
    memset(g, 0, sizeof(mem_aln_t) * 2);
    n_aa[0] = n_aa[1] = 0;
    
    if (!(opt->flag & MEM_F_NO_RESCUE)) { // then perform SW for the best alignment
        rescue_pair_begin(s);
        mem_alnreg_v *b = rescue_tls().b;
        b[0].n = b[1].n = 0;
        for (i = 0; i < 2; ++i)
            for (j = 0; j < a[i].n; ++j)
                if (a[i].a[j].score >= a[i].a[0].score  - opt->pen_unpaired)
                    kv_push(mem_alnreg_t, b[i], a[i].a[j]);
        
        // NEW, batching
        for (i = 0; i < 2; ++i) {
            for (j = 0; j < b[i].n && j < opt->max_matesw; ++j) {
#if P5_COUNTERS
                {
                    int64_t l_pac = bns->l_pac, maxhigh = 0;
                    for (int r = 0; r < 4; ++r) if (!pes[r].failed && pes[r].high > maxhigh) maxhigh = pes[r].high;
                    int64_t B = 2*maxhigh + 2*s[!i].l_seq + 16;
                    int64_t fj = b[i].a[j].rb < l_pac? b[i].a[j].rb : (l_pac<<1) - 1 - b[i].a[j].rb;
                    p5_cur_unc = 0;
                    for (int jj = 0; jj < j; ++jj) {
                        int64_t f2 = b[i].a[jj].rb < l_pac? b[i].a[jj].rb : (l_pac<<1) - 1 - b[i].a[jj].rb;
                        if ((fj > f2? fj - f2 : f2 - fj) <= B) { p5_cur_unc = 1; break; }
                    }
                    P5C_ADD(P5C_CAND_PRE, 1);
                }
#endif
                int64_t val = mem_matesw_batch_pre(opt, bns, pac, pes, &b[i].a[j],
                                                   s[!i].l_seq, (uint8_t*)s[!i].seq,
                                                   &a[!i], mmc, pcnt, gcnt,
                                                   maxRefLen, maxQerLen, tid);

                pcnt = val;
                gcnt += 4;
            }
        }       
    }
    
    return 1;
}

static inline void revseq(int l, uint8_t *s)
{
    int i, t;
    for (i = 0; i < l>>1; ++i)
        t = s[i], s[i] = s[l - 1 - i], s[l - 1 - i] = t;
}

// This function is equivalent to align2() for axv512
int mem_sam_pe_batch(const mem_opt_t *opt, mem_cache *mmc,
                     int64_t &pcnt, int64_t &pcnt8, kswr_t *aln,
                     int32_t maxRefLen, int32_t maxQerLen, int tid)
{
    uint8_t *seqBufRef = mmc->seqBufLeftRef[tid*CACHE_LINE];
    uint8_t *seqBufQer = mmc->seqBufLeftQer[tid*CACHE_LINE];    

    SeqPair *seqPairArray = mmc->seqPairArrayLeft128[tid];

#if defined(BWAOPT_SCALAR_ORACLE)    // orig function from bwa-mem -- for debugging purpose. Disabled by default.
    // uint64_t tim = __rdtsc();   
    SeqPair sp;
    for (int i=0; i<pcnt; i++) {
        sp = seqPairArray[i];
        int xtra = sp.h0;
        uint8_t *qs = seqBufQer + sp.idq;
        uint8_t *rs = seqBufRef + sp.idr;
        aln[i] = ksw_align2(sp.len2, qs, sp.len1, rs, 5,
                            opt->mat, opt->o_del, opt->e_del,
                            opt->o_ins, opt->e_ins, xtra, 0);       
    }
    // tprof[SAM2][0] += __rdtsc() - tim;
    
#else   // avx512, vectorized function

    for (int i=0; i<pcnt; i++) {
        kswr_t *r = &aln[i];
        r->tb = r->qb = -1;
    }

    int nthreads = 1; // no multi-threading here
    // One kswv object per thread, re-created only when a batch needs larger
    // buffers. Scores do not depend on the buffer sizes: every row/column the
    // kernels read is written for the current batch.
    static thread_local std::unique_ptr<kswv> tls_kswv;
    static thread_local const mem_opt_t *tls_kswv_opt = 0;
    if (!tls_kswv || tls_kswv_opt != opt || !tls_kswv->fits(maxRefLen, maxQerLen)) {
        P5C_ADD(P5C_KSWV_OBJ, 1);
        int32_t r = maxRefLen < MAX_SEQ_LEN_REF_SAM? MAX_SEQ_LEN_REF_SAM : maxRefLen;
        int32_t q = maxQerLen < MAX_SEQ_LEN_QER_SAM? MAX_SEQ_LEN_QER_SAM : maxQerLen;
        tls_kswv.reset(new kswv(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, opt->a, -1*opt->b, nthreads, r, q));
        tls_kswv_opt = opt;
    }
    kswv *pwsw = tls_kswv.get();

    // Shift 16-bit 
    for (int i=0; i<pcnt-pcnt8; i++)
        seqPairArray[pcnt + MAX_LINE_LEN - 1 - i] = seqPairArray[pcnt-i-1];
    
#if __AVX512BW__    
    pwsw->getScores8(seqPairArray, seqBufRef, seqBufQer, aln, pcnt8, nthreads, 0);
    pwsw->getScores16(seqPairArray + pcnt8 + MAX_LINE_LEN, seqBufRef, seqBufQer,
                      aln, pcnt-pcnt8, nthreads, 0);
#else
    fprintf(stderr, "Error: This should not have happened!! \nPlease look in to AVX512 macros\n");
    exit(EXIT_FAILURE);
#endif

#if KSWV_LINKED_REVERSE_BAND
    // The reverse compaction overwrites the forward array. Capture each
    // submitted original byte descriptor by the same immutable result ID.
    const bool reverse_requested = rescue_reverse_band_requested();
    const int64_t ref_capacity = mmc->wsize_buf_ref[tid*CACHE_LINE];
    const int64_t query_capacity = mmc->wsize_buf_qer[tid*CACHE_LINE];
    std::unique_ptr<SeqPair[]> reverse_originals;
    if (reverse_requested && pcnt8 > 0 && pcnt8 <= pcnt && pcnt <= INT32_MAX - SIMD_WIDTH8 &&
        opt->a == 1 && opt->b == 4 && opt->o_del == 6 && opt->e_del == 1 &&
        opt->o_ins == 6 && opt->e_ins == 1 && ref_capacity > 0 && query_capacity > 0)
        reverse_originals.reset(new (std::nothrow) SeqPair[pcnt]());
#endif

    // Post-processing
    int pos = 0, pos8 = 0, pos16 = 0;
    for (int i=0; i<pcnt8; i++)
    {
        SeqPair sp = seqPairArray[i];
        int ind = sp.regid;
#if KSWV_LINKED_REVERSE_BAND
        if (reverse_originals && (ind < 0 || ind >= pcnt))
            err_fatal(__func__, "invalid forward byte result ID %d", ind);
#endif
        kswr_t r = aln[ind];
        int xtra = sp.h0;
        if ((xtra & KSW_XSTART) == 0 || ((xtra & KSW_XSUBO) && r.score < (xtra & 0xffff))) continue; 
        
#if KSWV_LINKED_REVERSE_BAND
        if (reverse_originals) reverse_originals[ind] = sp;
#endif
        sp.h0 = KSW_XSTOP | r.score;
        sp.len2 = r.qe + 1;
        uint8_t *qs = seqBufQer + sp.idq;
        uint8_t *rs = seqBufRef + sp.idr;
        revseq(r.qe + 1, qs); revseq(r.te + 1, rs);
        seqPairArray[pos++] = sp;        
        pos8 ++;
    }
    
    int id = pcnt8 + MAX_LINE_LEN;
    for (int i=0; i<pcnt-pcnt8; i++)
    {
        SeqPair sp = seqPairArray[i + id];
        int ind = sp.regid;
        kswr_t r = aln[ind];
        int xtra = sp.h0;
        if ((xtra & KSW_XSTART) == 0 || ((xtra & KSW_XSUBO) && r.score < (xtra & 0xffff))) continue; 
        
        sp.h0 = KSW_XSTOP | r.score;
        sp.len2 = r.qe + 1;
        uint8_t *qs = seqBufQer + sp.idq;
        uint8_t *rs = seqBufRef + sp.idr;
        revseq(r.qe + 1, qs); revseq(r.te + 1, rs);
        seqPairArray[pos++] = sp;        
        pos16 ++;
    }

    int pcnt2 = pos;
    assert(pos8 + pos16 == pcnt2);

#if __AVX512BW__
    pwsw->getScores16(seqPairArray + pos8, seqBufRef, seqBufQer, aln, pos16, nthreads, 1);
#if KSWV_LINKED_REVERSE_BAND
    if (reverse_originals && pos8 > 0) {
#ifdef BWAOPT_RESCUE_REVERSE_BAND_AUDIT
        std::vector<kswr_t> native_results(pcnt);
        memcpy(native_results.data(), aln, size_t(pcnt) * sizeof(kswr_t));
#endif
        const auto evidence = RescueReverseByteProducer::run(*pwsw, seqPairArray, pos8,
            reverse_originals.get(), int(pcnt), seqBufRef, size_t(ref_capacity),
            seqBufQer, size_t(query_capacity), aln);
        if (evidence.status == ReverseBandStatus::invalid_input)
            err_fatal(__func__, "invalid storage for a linked reverse byte batch of %d lanes", pos8);
#ifdef BWAOPT_RESCUE_REVERSE_BAND_AUDIT
        int matched = 0;
        if (evidence.status == ReverseBandStatus::applied) {
            const int rounded = (pos8 + SIMD_WIDTH8 - 1) / SIMD_WIDTH8 * SIMD_WIDTH8;
            std::vector<SeqPair> native_pairs(rounded);
            for (int i = 0; i < pos8; ++i) native_pairs[i] = seqPairArray[i];
            pwsw->getScores8(native_pairs.data(), seqBufRef, seqBufQer, native_results.data(), pos8, nthreads, 1);
            for (int i = 0; i < pos8; ++i) {
                const int id = seqPairArray[i].regid;
                const auto &a = aln[id], &b = native_results[id];
                if (a.score != b.score || a.te != b.te || a.qe != b.qe || a.score2 != b.score2 ||
                    a.te2 != b.te2 || a.tb != b.tb || a.qb != b.qb)
                    err_fatal(__func__, "linked reverse output differs at result ID %d", id);
                ++matched;
            }
        }
        fprintf(stderr, "[RESCUE-REVERSE-BAND] route=%s byte=%d word=%d groups=%d cells=%llu exact_fields=%d\n",
                reverse_band_route(evidence.status), pos8, pos16, evidence.packed_groups,
                (unsigned long long)evidence.vector_cells, matched);
#endif
    } else
#endif
    {
        pwsw->getScores8(seqPairArray, seqBufRef, seqBufQer, aln, pos8, nthreads, 1);
#if KSWV_LINKED_REVERSE_BAND && defined(BWAOPT_RESCUE_REVERSE_BAND_AUDIT)
        if (reverse_requested && (pos8 || pos16))
            fprintf(stderr, "[RESCUE-REVERSE-BAND] route=%s byte=%d word=%d groups=0 cells=0 exact_fields=0\n",
                    pos8 ? "native_producer" : "native_word_only", pos8, pos16);
#endif
    }
#else
    fprintf(stderr, "Error: This should not have happened!! \nPlease look in to AVX512 macros\n");
    exit(EXIT_FAILURE);
#endif
    
#endif  

    return 1;
}

int mem_sam_pe_batch_post(const mem_opt_t *opt, const bntseq_t *bns,
                          const uint8_t *pac, const mem_pestat_t pes[4],
                          uint64_t id, bseq1_t s[2], mem_alnreg_v a[2],
                          kswr_t **myaln, mem_cache *mmc, 
                          int32_t &gcnt, int tid)
{
    extern int mem_mark_primary_se(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id);
    extern int mem_approx_mapq_se(const mem_opt_t *opt, const mem_alnreg_t *a);
    extern void mem_reg2sam(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                            bseq1_t *s, mem_alnreg_v *a, int extra_flag, const mem_aln_t *m);
    extern char **mem_gen_alt(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                              const mem_alnreg_v *a, int l_query, const char *query);
    #if MATE_SORT
    extern void sort_alnreg_re(int n, mem_alnreg_t* a);
    extern void sort_alnreg_score(int n, mem_alnreg_t* a);
    extern int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                                    const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a);
    #endif
    
    int32_t *gar = (int32_t*) mmc->seqPairArrayAux[tid];
    
    int n = 0, i, j, z[2], o, subo, n_sub, extra_flag = 1, n_pri[2], n_aa[2];
    kstring_t str;
    mem_aln_t h[2], g[2], aa[2][2];
    // int tid = omp_get_thread_num();
    
    str.l = str.m = 0; str.s = 0;
    memset(h, 0, sizeof(mem_aln_t) * 2);
    memset(g, 0, sizeof(mem_aln_t) * 2);
    n_aa[0] = n_aa[1] = 0;
    
    if (!(opt->flag & MEM_F_NO_RESCUE)) { // then perform SW for the best alignment
        rescue_pair_begin(s);
        mem_alnreg_v *b = rescue_tls().b;
        b[0].n = b[1].n = 0;
        for (i = 0; i < 2; ++i)
            for (j = 0; j < a[i].n; ++j)
                if (a[i].a[j].score >= a[i].a[0].score  - opt->pen_unpaired)
                    kv_push(mem_alnreg_t, b[i], a[i].a[j]);
                
        P5C_ADD(P5C_PAIRS, 1);
        P5C_TICK(p5t0);
        for (int l=0; l<a[0].n; l++)
            a[0].a[l].flg = 0;
        for (int l=0; l<a[1].n; l++)
            a[1].a[l].flg = 0;

        #if MATE_SORT
        for (i = 0; i < 2; ++i) {
            sort_alnreg_re(a[!i].n, a[!i].a);
            int val = 0, swcount = 0;
            for (j = 0; j < b[i].n && j < opt->max_matesw; ++j) {
                val = mem_matesw_batch_post(opt, bns, pac, pes, &b[i].a[j],
                                                s[!i].l_seq, (uint8_t*)s[!i].seq,
                                                &a[!i], myaln, gcnt, gar, mmc, tid);
                n += val;
                swcount += val;
                // ncnt++;
                gcnt += 4;
            }
            if (swcount > 0) {
                mem_alnreg_v* ma = &a[!i];
                ma->n = mem_sort_dedup_patch(opt, 0, 0, 0, ma->n, ma->a);
            }
            else {
                sort_alnreg_score(a[!i].n, a[!i].a);
            }
        }
        #else
        for (i = 0; i < 2; ++i) {
            for (j = 0; j < b[i].n && j < opt->max_matesw; ++j) {
                int val = mem_matesw_batch_post(opt, bns, pac, pes, &b[i].a[j],
                                                s[!i].l_seq, (uint8_t*)s[!i].seq,
                                                &a[!i], myaln, gcnt, gar, mmc, tid);
                n += val;
                // ncnt++;
                gcnt += 4;
            }
        }
        #endif
#if P5_COUNTERS
        P5C_ADD(P5C_T_POST_RESCUE, __rdtsc() - p5t0);
#endif
    }

#if P5_COUNTERS
    struct p5_tail_t { uint64_t t; ~p5_tail_t() { P5C_ADD(P5C_T_POST_OTHER, __rdtsc() - t); } } p5_tail = { __rdtsc() };
#endif
    n_pri[0] = mem_mark_primary_se(opt, a[0].n, a[0].a, id<<1|0);
    n_pri[1] = mem_mark_primary_se(opt, a[1].n, a[1].a, id<<1|1);
    
    #if V17
    if (opt->flag & MEM_F_PRIMARY5) {
        mem_reorder_primary5(opt->T, &a[0]);
        mem_reorder_primary5(opt->T, &a[1]);
    }
    #endif
    
    if (opt->flag&MEM_F_NOPAIRING) goto no_pairing;

    // pairing single-end hits
    if (n_pri[0] && n_pri[1] && (o = mem_pair(opt, bns, pac, pes, s, a, id, &subo, &n_sub, z, n_pri)) > 0)
    {
        int is_multi[2], q_pe, score_un, q_se[2];
        char **XA[2];
        // check if an end has multiple hits even after mate-SW
        for (i = 0; i < 2; ++i) {
            for (j = 1; j < n_pri[i]; ++j)
                if (a[i].a[j].secondary < 0 && a[i].a[j].score >= opt->T) break;
            is_multi[i] = j < n_pri[i]? 1 : 0;
        }
        if (is_multi[0] || is_multi[1]) goto no_pairing; // TODO: in rare cases, the true hit may be long but with low score
        // compute mapQ for the best SE hit
        score_un = a[0].a[0].score + a[1].a[0].score - opt->pen_unpaired;
        //q_pe = o && subo < o? (int)(MEM_MAPQ_COEF * (1. - (double)subo / o) * log(a[0].a[z[0]].seedcov + a[1].a[z[1]].seedcov) + .499) : 0;
        subo = subo > score_un? subo : score_un;
        q_pe = raw_mapq(o - subo, opt->a);

        if (n_sub > 0) q_pe -= (int)(4.343 * log(n_sub+1) + .499);
        if (q_pe < 0) q_pe = 0;
        if (q_pe > 60) q_pe = 60;

        q_pe = (int)(q_pe * (1. - .5 * (a[0].a[0].frac_rep + a[1].a[0].frac_rep)) + .499);

        // the following assumes no split hits
        if (o > score_un) { // paired alignment is preferred
            mem_alnreg_t *c[2];
            c[0] = &a[0].a[z[0]]; c[1] = &a[1].a[z[1]];
            for (i = 0; i < 2; ++i) {
                if (c[i]->secondary >= 0)
                    c[i]->sub = a[i].a[c[i]->secondary].score, c[i]->secondary = -2;
                q_se[i] = mem_approx_mapq_se(opt, c[i]);
            }

            q_se[0] = q_se[0] > q_pe? q_se[0] : q_pe < q_se[0] + 40? q_pe : q_se[0] + 40;
            q_se[1] = q_se[1] > q_pe? q_se[1] : q_pe < q_se[1] + 40? q_pe : q_se[1] + 40;
            extra_flag |= 2;

            // cap at the tandem repeat score
            q_se[0] = q_se[0] < raw_mapq(c[0]->score - c[0]->csub, opt->a)? q_se[0] : raw_mapq(c[0]->score - c[0]->csub, opt->a);
            q_se[1] = q_se[1] < raw_mapq(c[1]->score - c[1]->csub, opt->a)? q_se[1] : raw_mapq(c[1]->score - c[1]->csub, opt->a);

        } else { // the unpaired alignment is preferred
            z[0] = z[1] = 0;
            q_se[0] = mem_approx_mapq_se(opt, &a[0].a[0]);
            q_se[1] = mem_approx_mapq_se(opt, &a[1].a[0]);

        }
        for (i = 0; i < 2; ++i) {
            int k = a[i].a[z[i]].secondary_all;
            if (k >= 0 && k < n_pri[i]) { // switch secondary and primary if both of them are non-ALT
                assert(a[i].a[k].secondary_all < 0);
                for (j = 0; j < a[i].n; ++j)
                    if (a[i].a[j].secondary_all == k || j == k)
                        a[i].a[j].secondary_all = z[i];
                a[i].a[z[i]].secondary_all = -1;
            }
        }
        if (!(opt->flag & MEM_F_ALL)) {
            for (i = 0; i < 2; ++i)
                XA[i] = mem_gen_alt(opt, bns, pac, &a[i], s[i].l_seq, s[i].seq);
        } else XA[0] = XA[1] = 0;
        // write SAM
        for (i = 0; i < 2; ++i) {
            h[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, &a[i].a[z[i]]);
            h[i].mapq = q_se[i];

            h[i].flag |= 0x40<<i | extra_flag;
            h[i].XA = XA[i]? XA[i][z[i]] : 0;
            aa[i][n_aa[i]++] = h[i];
            if (n_pri[i] < a[i].n) { // the read has ALT hits
                mem_alnreg_t *p = &a[i].a[n_pri[i]];
                if (p->score < opt->T || p->secondary >= 0 || !p->is_alt) continue;
                g[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, p);
                g[i].flag |= 0x800 | 0x40<<i | extra_flag;
                g[i].XA = XA[i]? XA[i][n_pri[i]] : 0;
                aa[i][n_aa[i]++] = g[i];
            }
        }
        for (i = 0; i < n_aa[0]; ++i)
            mem_aln2sam(opt, bns, &str, &s[0], n_aa[0], aa[0], i, &h[1]); // write read1 hits
        assert(str.s != 0);
        s[0].sam = strdup(str.s); str.l = 0;
        for (i = 0; i < n_aa[1]; ++i)
            mem_aln2sam(opt, bns, &str, &s[1], n_aa[1], aa[1], i, &h[0]); // write read2 hits
        s[1].sam = str.s;
        if (strcmp(s[0].name, s[1].name) != 0) err_fatal(__func__, "paired reads have different names: \"%s\", \"%s\"\n", s[0].name, s[1].name);
        // free
        for (i = 0; i < 2; ++i) {
            free(h[i].cigar); free(g[i].cigar);
            if (XA[i] == 0) continue;
            for (j = 0; j < a[i].n; ++j) free(XA[i][j]);
            free(XA[i]);
        }
    } else goto no_pairing;
    return n;

no_pairing:
    for (i = 0; i < 2; ++i) {
        int which = -1;
        if (a[i].n) {
            if (a[i].a[0].score >= opt->T) which = 0;
            else if (n_pri[i] < a[i].n && a[i].a[n_pri[i]].score >= opt->T)
                which = n_pri[i];
        }
        if (which >= 0) h[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, &a[i].a[which]);
        else h[i] = mem_reg2aln(opt, bns, pac, s[i].l_seq, s[i].seq, 0);
    }
    if (!(opt->flag & MEM_F_NOPAIRING) && h[0].rid == h[1].rid && h[0].rid >= 0) { // if the top hits from the two ends constitute a proper pair, flag it.
        int64_t dist;
        int d;
        d = mem_infer_dir(bns->l_pac, a[0].a[0].rb, a[1].a[0].rb, &dist);
        if (!pes[d].failed && dist >= pes[d].low && dist <= pes[d].high) extra_flag |= 2;
    }
    mem_reg2sam(opt, bns, pac, &s[0], &a[0], 0x41|extra_flag, &h[1]);
    mem_reg2sam(opt, bns, pac, &s[1], &a[1], 0x81|extra_flag, &h[0]);
    if (strcmp(s[0].name, s[1].name) != 0)
        err_fatal(__func__, "paired reads have different names: \"%s\", \"%s\"\n",
                  s[0].name, s[1].name);
    
    free(h[0].cigar); free(h[1].cigar);
    return n;
}


int mem_matesw_batch_pre(const mem_opt_t *opt, const bntseq_t *bns,
                         const uint8_t *pac, const mem_pestat_t pes[4],
                         const mem_alnreg_t *a, int l_ms, const uint8_t *ms,
                         mem_alnreg_v *ma, mem_cache *mmc, int pcnt, int32_t gcnt,
                         int32_t &maxRefLen, int32_t &maxQerLen, int32_t tid)
{
    extern int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                                    const uint8_t *pac, uint8_t *query, int n,
                                    mem_alnreg_t *a);

    uint8_t *seqBufRef = mmc->seqBufLeftRef[tid*CACHE_LINE];
    uint8_t *seqBufQer = mmc->seqBufLeftQer[tid*CACHE_LINE];
    SeqPair *seqPairArray = mmc->seqPairArrayLeft128[tid];
    int32_t *gar = (int32_t*) (mmc->seqPairArrayAux[tid]);

    int64_t *wsize_pair = &(mmc->wsize[tid]);
    int64_t *wsize_buf_ref = &(mmc->wsize_buf_ref[tid*CACHE_LINE]);
    int64_t *wsize_buf_qer = &(mmc->wsize_buf_qer[tid*CACHE_LINE]);
    
    int64_t l_pac = bns->l_pac;
    int i, r, skip[4], rid = -1;
    for (r = 0; r < 4; ++r)
        skip[r] = pes[r].failed? 1 : 0;

#if KSWV_LINKED_REVERSE_BAND && !MATE_SORT
    const bool orientation_on = rescue_orientation_requested();
    const bool orientation_handled = orientation_on && rescue_orientation_scan(l_pac, a->rb, pes, ma, skip);
    if (!orientation_handled)
#endif
    for (i = 0; i < ma->n; ++i) { // check which orinentation has been found        
        int64_t dist;
        r = mem_infer_dir(l_pac, a->rb, ma->a[i].rb, &dist);
        if (dist >= pes[r].low && dist <= pes[r].high) {
            skip[r] = 1;
        }
    }
#if KSWV_LINKED_REVERSE_BAND && !MATE_SORT && defined(BWAOPT_RESCUE_ORIENTATION_AUDIT)
    if (orientation_on) rescue_orientation_audit(0, l_pac, a->rb, pes, ma, skip, orientation_handled);
#endif

    
    if (skip[0] + skip[1] + skip[2] + skip[3] == 4) //return pcnt; // consistent pair exist; no need to perform SW
    {
        P5C_ADD(P5C_CAND_ALLSKIP_PRE, 1);
        gar[gcnt + 3] = gar[gcnt + 2] = gar[gcnt + 1] = gar[gcnt + 0] = -1;
        return pcnt;
    }
        
    for (r = 0; r < 4; ++r)
    {
        int is_rev, is_larger;
        uint8_t *seq, *rev = 0, *ref = 0;
        int64_t rb, re;
        if (skip[r]) {
            gar[gcnt + r] = -1;
            continue;
        }
        is_rev = (r>>1 != (r&1)); // whether to reverse complement the mate
        is_larger = !(r>>1); // whether the mate has larger coordinate

        seq = is_rev? (uint8_t*) rescue_rev(ms, l_ms) : (uint8_t*) ms; // reverse complement of $ms if needed

        if (!is_rev) {
            rb = is_larger? a->rb + pes[r].low : a->rb - pes[r].high;
            re = (is_larger? a->rb + pes[r].high: a->rb - pes[r].low) + l_ms; // if on the same strand, end position should be larger to make room for the seq length
        }
        else {
            rb = (is_larger? a->rb + pes[r].low : a->rb - pes[r].high) - l_ms; // similarly on opposite strands
            re = is_larger? a->rb + pes[r].high: a->rb - pes[r].low;
        }

        if (rb < 0) rb = 0;
        if (re > l_pac<<1) re = l_pac<<1;
        int64_t rb0 = rb, re0 = re;
        // clip like bns_fetch_seq(); the sequence is decoded straight into seqBufRef below
        if (rb < re) rescue_clip(bns, &rb, (rb+re)>>1, &re, &rid);

        if (a->rid == rid && re - rb >= opt->min_seed_len) { // no funny things happening
            //kswr_t aln;
            //mem_alnreg_t b;
            int xtra = KSW_XSUBO | KSW_XSTART | (l_ms * opt->a < 250? KSW_XBYTE : 0) | (opt->min_seed_len * opt->a);
            int qerOffset = 0, refOffset = 0;
            if (pcnt != 0)
            {
                SeqPair sp;
                sp = seqPairArray[pcnt - 1];
                refOffset = bsw_buffer_end(sp.idr, sp.len1);
                qerOffset = bsw_buffer_end(sp.idq, sp.len2);
            }

            SeqPair sp;
            sp.h0 = xtra;
            // assert(pcnt < BATCH_SIZE * SEEDS_PER_READ);
            assert(pcnt < *wsize_pair);
            
            sp.idq = qerOffset;
            sp.idr = refOffset;
            sp.len1 = re - rb;
            sp.len2 = l_ms;
            sp.id = sp.score = sp.seqid = sp.gtle = sp.tle = sp.qle = sp.max_off = sp.gscore = -1; // not needed, remove while code cleaning
            
            assert(sp.len1 >= 0 && sp.len2 >= 0);
            bsw_grow_buffers(mmc->seqBufLeftRef[tid*CACHE_LINE],
                             mmc->seqBufRightRef[tid*CACHE_LINE],
                             *wsize_buf_ref, bsw_buffer_end(refOffset, sp.len1));
            seqBufRef = mmc->seqBufLeftRef[tid*CACHE_LINE];
            
            bsw_grow_buffers(mmc->seqBufLeftQer[tid*CACHE_LINE],
                             mmc->seqBufRightQer[tid*CACHE_LINE],
                             *wsize_buf_qer, bsw_buffer_end(qerOffset, sp.len2));
            seqBufQer = mmc->seqBufLeftQer[tid*CACHE_LINE];
            
            if (pcnt >= *wsize_pair)
            {
                fprintf(stderr, "[0000][%0.4d] Re-allocating seqPairs in %s\n", tid, __func__);
                *wsize_pair += 1024;
                mmc->seqPairArrayAux[tid] = (SeqPair *) realloc(mmc->seqPairArrayAux[tid],
                                                    (*wsize_pair + MAX_LINE_LEN)
                                                    * sizeof(SeqPair));
                mmc->seqPairArrayLeft128[tid] = (SeqPair *) realloc(mmc->seqPairArrayLeft128[tid],
                                                    (*wsize_pair + MAX_LINE_LEN)
                                                    * sizeof(SeqPair));
                mmc->seqPairArrayRight128[tid] = (SeqPair *) realloc(mmc->seqPairArrayRight128[tid],
                                                    (*wsize_pair + MAX_LINE_LEN)
                                                    * sizeof(SeqPair));
                seqPairArray = mmc->seqPairArrayLeft128[tid];
                gar = (int32_t*) (mmc->seqPairArrayAux[tid]);               
            }

            if (maxRefLen < sp.len1) maxRefLen = sp.len1;
            if (maxQerLen < sp.len2) maxQerLen = sp.len2;
            
            uint8_t *qs = seqBufQer + sp.idq;
            uint8_t *rs = seqBufRef + sp.idr;
            P5C_ADD(P5C_FETCH_PRE, 1); P5C_ADD(P5C_FETCH_PRE_BYTES, sp.len1);
            if (rescue_get_seq(l_pac, pac, rb, re, rs) != sp.len1) {
                // unreachable after clipping; let bns_fetch_seq report it as stock does
                ref = bns_fetch_seq(bns, pac, &rb0, (rb0+re0)>>1, &re0, &rid);
                for (int l=0; l<sp.len1; l++) rs[l] = ref[l];
            }
            memcpy(qs, seq, sp.len2);

            gar[gcnt + r] = pcnt;
            sp.regid = pcnt;
#if P5_COUNTERS
            P5C_ADD(P5C_SW_PRE, 1); P5C_ADD(P5C_SW_PRE_UNCERTAIN, p5_cur_unc);
            if ((int64_t)p5_sw_unc.size() <= pcnt) { p5_sw_unc.resize(2*pcnt+64); p5_sw_used.resize(2*pcnt+64); }
            p5_sw_unc[pcnt] = p5_cur_unc; p5_sw_used[pcnt] = 0;
#endif
            seqPairArray[pcnt++] = sp;
        }
        free(ref);
    }
    return pcnt;
}

int mem_matesw_batch_post(const mem_opt_t *opt, const bntseq_t *bns,
                          const uint8_t *pac, const mem_pestat_t pes[4],
                          const mem_alnreg_t *a, int l_ms, const uint8_t *ms,
                          mem_alnreg_v *ma, kswr_t **myaln, int32_t gcnt,
                          int32_t *gar, mem_cache *mmc, int tid)
{
    extern int mem_sort_dedup_patch_rev(const mem_opt_t *opt, const bntseq_t *bns,
                                        const uint8_t *pac, uint8_t *query, int n,
                                        mem_alnreg_t *a);    
    extern int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                                    const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a);
    #if MATE_SORT    
    extern int mem_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                               const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a);
    extern void sort_alnreg_re(int n, mem_alnreg_t* a);
    extern void sort_alnreg_score(int n, mem_alnreg_t* a);
    #endif
    
    int64_t l_pac = bns->l_pac;
    int i, r, skip[4], n = 0, rid = -1;

    for (r = 0; r < 4; ++r) {
        skip[r] = pes[r].failed? 1 : 0;
    }
    P5C_TICK(p5sk);

#if KSWV_LINKED_REVERSE_BAND && !MATE_SORT
    const bool orientation_on = rescue_orientation_requested();
    const bool orientation_handled = orientation_on && rescue_orientation_scan(l_pac, a->rb, pes, ma, skip);
    if (!orientation_handled)
#endif
    for (i = 0; i < ma->n; ++i) { // check which orinentation has been found
        int64_t dist;
        r = mem_infer_dir(l_pac, a->rb, ma->a[i].rb, &dist);
        if (dist >= pes[r].low && dist <= pes[r].high) 
            skip[r] = 1;        
    }
#if KSWV_LINKED_REVERSE_BAND && !MATE_SORT && defined(BWAOPT_RESCUE_ORIENTATION_AUDIT)
    if (orientation_on) rescue_orientation_audit(1, l_pac, a->rb, pes, ma, skip, orientation_handled);
#endif

    
#if P5_COUNTERS
    P5C_ADD(P5C_T_SKIPCHK, __rdtsc() - p5sk);
#endif
    if (skip[0] + skip[1] + skip[2] + skip[3] == 4) {
        return 0; // consistent pair exist; no need to perform SW
    }

#if !MATE_SORT
    const bool try_insert = mem_rescue_insert_enabled();
#endif
    for (r = 0; r < 4; ++r) {
        int is_rev, is_larger;
        uint8_t *seq, *rev = 0, *ref = 0;
        int64_t rb, re;
        if (skip[r]) {
                continue;
        }
#if !MATE_SORT
        bool committed = false;
#endif
#if KSWV_LINKED_REVERSE_BAND && defined(BWAOPT_RESCUE_REVERSE_BAND_AUDIT)
        int observed_id = -2, observed_score = -1, observed_tb = -1, observed_qb = -1;
        bool observed_insert = false;
#endif

#ifdef BWAOPT_RESCUE_INSERT_DIAGNOSTIC
        rescue_insert_metrics metrics;
        rescue_insert_result route = rescue_insert_result::disabled;
        uint64_t insert_start = 0;
#endif
        is_rev = (r>>1 != (r&1)); // whether to reverse complement the mate
        is_larger = !(r>>1); // whether the mate has larger coordinate
        seq = is_rev? (uint8_t*) rescue_rev(ms, l_ms) : (uint8_t*) ms; // reverse complement of $ms if needed
        if (!is_rev) {
            rb = is_larger? a->rb + pes[r].low : a->rb - pes[r].high;
            re = (is_larger? a->rb + pes[r].high: a->rb - pes[r].low) + l_ms; // if on the same strand, end position should be larger to make room for the seq length
        } else {
            rb = (is_larger? a->rb + pes[r].low : a->rb - pes[r].high) - l_ms; // similarly on opposite strands
            re = is_larger? a->rb + pes[r].high: a->rb - pes[r].low;
        }
        if (rb < 0) rb = 0;
        if (re > l_pac<<1) re = l_pac<<1;
        int64_t rb0 = rb, re0 = re;
        // Only the clipped window and rid are needed here (pre already fetched the
        // sequence for the batched SW); fetch only for the scalar fallback below.
        if (rb < re) rescue_clip(bns, &rb, (rb+re)>>1, &re, &rid);

        if (a->rid == rid && re - rb >= opt->min_seed_len) { // no funny things happening
            kswr_t aln;
            mem_alnreg_t b;
            int tmp, xtra = KSW_XSUBO | KSW_XSTART | (l_ms * opt->a < 250? KSW_XBYTE : 0) | (opt->min_seed_len * opt->a);

            //aln = **myaln;
            //(*myaln)++;
            int index = gar[gcnt + r];          
            P5C_ADD(P5C_SW_POST, 1);
#if P5_COUNTERS
            if (index >= 0) p5_sw_used[index] = 1;
#endif
            if (index == -1) {
                P5C_ADD(P5C_SW_POST_FALLBACK, 1);
                ref = bns_fetch_seq(bns, pac, &rb0, (rb0+re0)>>1, &re0, &rid);
                P5C_ADD(P5C_FETCH_POST, 1); P5C_ADD(P5C_FETCH_POST_BYTES, re0 - rb0);
                assert(rb0 == rb && re0 == re);
                // fprintf(stderr, "Re-routing: Encountered -ve index for "
                // "gcnt: %d, look into pre.\n", gcnt + r);
                assert(ref != 0);
                aln = ksw_align2(l_ms, seq, re - rb, ref, 5,
                                 opt->mat, opt->o_del, opt->e_del,
                                 opt->o_ins, opt->e_ins, xtra, 0);

            }
            else
                aln = *(*myaln + index);

#ifdef BWAOPT_RESCUE_INSERT_DIAGNOSTIC
            if (aln.score >= opt->min_seed_len && aln.qb >= 0) {
                metrics.initial_n = ma->n;
                rescue_insert_current = &metrics;
                _mm_lfence();
                insert_start = __rdtsc();
            }
#endif
#if KSWV_LINKED_REVERSE_BAND && defined(BWAOPT_RESCUE_REVERSE_BAND_AUDIT)
            observed_id = index;
            observed_score = aln.score;
            observed_tb = aln.tb;
            observed_qb = aln.qb;
            observed_insert = aln.score >= opt->min_seed_len && aln.qb >= 0;
#endif
            memset(&b, 0, sizeof(mem_alnreg_t));
            if (aln.score >= opt->min_seed_len && aln.qb >= 0) { // something goes wrong if aln.qb < 0
                b.rid = a->rid;
                b.is_alt = a->is_alt;
                b.qb = is_rev? l_ms - (aln.qe + 1) : aln.qb;
                b.qe = is_rev? l_ms - aln.qb : aln.qe + 1; 
                b.rb = is_rev? (l_pac<<1) - (rb + aln.te + 1) : rb + aln.tb;
                b.re = is_rev? (l_pac<<1) - (rb + aln.tb) : rb + aln.te + 1;
                b.score = aln.score;
                b.csub = aln.score2;
                b.secondary = -1;
                b.seedcov = (b.re - b.rb < b.qe - b.qb? b.re - b.rb : b.qe - b.qb) >> 1;

                rescue_tls_t &T = rescue_tls();
#if !MATE_SORT
                if (try_insert) {
#ifdef BWAOPT_RESCUE_INSERT_DIAGNOSTIC
                    route = rescue_insert_result::unproven;
#endif
                    if (T.fx_ma == ma && !T.ins_ma) {
                        const rescue_insert_result result = mem_rescue_insert(opt, ma, b);
                        committed = result == rescue_insert_result::survivor;
#ifdef BWAOPT_RESCUE_INSERT_DIAGNOSTIC
                        route = result;
#endif
                    }
                }
                if (!committed) {
#endif
                kv_push(mem_alnreg_t, *ma, b); // make room for a new element

                #if !MATE_SORT

                // move b s.t. ma is sorted
                for (i = 0; i < ma->n - 1; ++i) // find the insertion point
                    if (ma->a[i].score < b.score) break;
                tmp = i;
                for (i = ma->n - 1; i > tmp; --i) ma->a[i] = ma->a[i-1];
                ma->a[i] = b;

                #else
                int resort = 0;
                // move b s.t. ma is sorted
                for (i = 0; i < ma->n - 1; ++i) { // find the insertion point
                    if (ma->a[i].re == b.re) {
                        resort = 1;
                        break;
                    }
                    if (ma->a[i].re > b.re) {
                        break;
                    }
                }
                if (resort) {
                    // Don't know where to put this alignment. So let the scores decide
                    sort_alnreg_score(ma->n - 1, ma->a);
                    for (i = 0; i < ma->n - 1; ++i) { // find the insertion point
                        if (ma->a[i].score < b.score) {
                            break;
                        }
                    }
                    tmp = i;
                    for (i = ma->n - 1; i > tmp; --i) ma->a[i] = ma->a[i-1];
                    ma->a[i] = b;
                    // Now we can sort based on end position
                    sort_alnreg_re(ma->n, ma->a);
                }
                else {
                    tmp = i;
                    for (i = ma->n - 1; i > tmp; --i) ma->a[i] = ma->a[i-1];
                    ma->a[i] = b;
                }
                #endif
                #if !MATE_SORT
                RESCUE_INSERT_DIAG(metrics.regions += ma->n - tmp + 1;);
                // one region (at index tmp) inserted into a fixed point?
                if (T.fx_ma == ma) T.ins_ma = ma, T.ins_idx = tmp;
                else T.ins_ma = 0;
                #else
                T.ins_ma = 0;
                #endif
                T.fx_ma = 0; // ma is no longer a dedup fixed point
#if !MATE_SORT
                }
#endif
                tprof[PE26][tid] ++;
                P5C_ADD(P5C_SW_ADDED, 1);
            }
            ++n;
        }
        #if !MATE_SORT
        if (n && !committed) rescue_dedup(opt, ma);
        #else
        if (n) ma->n = mem_dedup_patch(opt, 0, 0, 0, ma->n, ma->a);
        #endif
#if KSWV_LINKED_REVERSE_BAND && defined(BWAOPT_RESCUE_REVERSE_BAND_AUDIT)
#if !MATE_SORT
        const bool observed_dedup = n && !committed;
#else
        const bool observed_dedup = n != 0;
#endif
        fprintf(stderr, "[RESCUE-REVERSE-POST] base=%d orientation=%d regid=%d score=%d tb=%d qb=%d "
                        "insert=%d attempts=%d dedup=%d regions=%zu\n",
                gcnt, r, observed_id, observed_score, observed_tb, observed_qb,
                int(observed_insert), n, int(observed_dedup), ma->n);
        for (size_t i = 0; i < ma->n; ++i) {
            const auto &region = ma->a[i];
            fprintf(stderr, "[RESCUE-REVERSE-POST] i=%zu rid=%d rb=%lld re=%lld qb=%d qe=%d "
                            "score=%d csub=%d secondary=%d flags=%d\n",
                    i, region.rid, (long long)region.rb, (long long)region.re,
                    region.qb, region.qe, region.score, region.csub, region.secondary, region.flg);
        }
#endif

        
#ifdef BWAOPT_RESCUE_INSERT_DIAGNOSTIC
        if (insert_start) {
            unsigned aux;
            const uint64_t elapsed = __rdtscp(&aux) - insert_start;
            _mm_lfence();
            rescue_insert_current = nullptr;
            auto &t = insert_timings.route[(int)route];
            ++t.calls;
            t.ticks += elapsed;
            t.regions += metrics.regions;
            t.cord += metrics.cord;
            t.visited += metrics.visited;
            t.legacy_cached += metrics.legacy_cached;
            t.old_regions += metrics.initial_n;
            t.legacy_survivor += metrics.legacy_survivor;
            if (metrics.legacy_survivor) t.legacy_survivor_ticks += elapsed;
        }
#endif
        free(ref);
    }
    return n;
}

