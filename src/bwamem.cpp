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

#include "bwamem.h"
#include "env_default.h"
#include "seed_memo.h"
#include "sam_vector_fields.h"
#include "pac_decode.h"
#include "routing.h"
#ifdef BWAOPT_BAM
#include "bam_encode.h"
#ifdef BWAOPT_BAM_SORT
#include "bam_sort.h"
#endif
#endif
#include "rescue_insert.h"
#include "ksort_exact.h"
#include <memory>
#include <new>
#include <vector>
#include "FMI_search.h"
#include "cross_witness.h"
#include "teardown_overlap.h"
#include "expanded_reference.h"
#include "first_bwt.h"
#include "memcpy_bwamem.h"
#include "kstring.h"
#include <pthread.h>
#include "mech_scratch.h"
#include "thread_report.h"
#include "region_arena.h"
#include "sa_row_cache.h"
#include "bsw_buffer.h"
#include "bandedSWA_lane_guard.h"
#include "exact_table.h"
#include "exact_table_builder.h"
#include <atomic>
#include <optional>
#include <climits>
#include <cmath>
#include <vector>

//----------------
extern tprof_row tprof[LIM_R];
//----------------
#include "kbtree.h"
#include <atomic>
#include <string>

#define chain_cmp(a, b) (((b).pos < (a).pos) - ((a).pos < (b).pos))
KBTREE_INIT(chn, mem_chain_t, chain_cmp)

#if defined(__AVX512BW__) && !defined(__clang__)
// Keep the stock hot operations inlined when the compact fallback adds a
// second use of the native tree. GCC otherwise outlines both operations.
// (Clang rejects an inline redeclaration after the definition.)
static inline __attribute__((always_inline))
void kb_intervalp_chn(kbtree_t(chn) *, const mem_chain_t *, mem_chain_t **, mem_chain_t **);
static inline __attribute__((always_inline))
void kb_putp_chn(kbtree_t(chn) *, const mem_chain_t *);
#endif

#define intv_lt(a, b) ((a).info < (b).info)
KSORT_INIT(mem_intv, bwtintv_t, intv_lt)
#define intv_lt1(a, b) ((((uint64_t)(a).m) <<32 | ((uint64_t)(a).n)) < (((uint64_t)(b).m) <<32 | ((uint64_t)(b).n)))  // trial
KSORT_INIT(mem_intv1, SMEM, intv_lt1)  // debug

#define max_(x, y) ((x)>(y)?(x):(y))
#define min_(x, y) ((x)>(y)?(y):(x))

#define MAX_BAND_TRY  2

            int tcnt = 0;
/********************
 * Filtering chains *
 ********************/

#define chn_beg(ch) ((ch).seeds->qbeg)
#define chn_end(ch) ((ch).seeds[(ch).n-1].qbeg + (ch).seeds[(ch).n-1].len)

#define flt_lt(a, b) ((a).w > (b).w)
KSORT_INIT(mem_flt, mem_chain_t, flt_lt)

/* Chains are sorted by decreasing weight through small (w, index) proxy keys
   with ksx::introsort (ksort_exact.h): the same comparisons and swaps as
   ks_introsort(mem_flt), so ties end up in the very same order. */
typedef struct { int w; int idx; } flt_key_t;
//------------------------------------------------------------------
// Alignment: Construct the alignment from a chain *

static inline int cal_max_gap_formula(const mem_opt_t *opt, int qlen)
{
    int l_del = (int)((double)(qlen * opt->a - opt->o_del) / opt->e_del + 1.);
    int l_ins = (int)((double)(qlen * opt->a - opt->o_ins) / opt->e_ins + 1.);
    //int l_del = (int)((double)(qlen * opt->a - opt->o_del) + 1.);
    //int l_ins = (int)((double)(qlen * opt->a - opt->o_ins) + 1.);

    int l = l_del > l_ins? l_del : l_ins;
    l = l > 1? l : 1;
    return l < opt->w<<1? l : opt->w<<1;
}

// cal_max_gap_formula tabulated per worker for the scoring options in use.
static inline int cal_max_gap(const mem_opt_t *opt, int qlen)
{
    enum { cal_max_gap_entries = 1024 };
    struct Memo {
        bool valid = false;
        int key[6];
        int value[cal_max_gap_entries];
    };
    static thread_local Memo memo;
    if ((unsigned)qlen >= cal_max_gap_entries) return cal_max_gap_formula(opt, qlen);
    const int key[6] = {opt->a, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, opt->w};
    if (!memo.valid || std::memcmp(key, memo.key, sizeof(key)) != 0) {
        for (int i = 0; i < cal_max_gap_entries; ++i) memo.value[i] = cal_max_gap_formula(opt, i);
        std::memcpy(memo.key, key, sizeof(key));
        memo.valid = true;
    }
    return memo.value[qlen];
}

//------------------------------------------------------------------
// SMEMs
static smem_aux_t *smem_aux_init()
{
    smem_aux_t *a;
    if ((a = (smem_aux_t *) calloc(BATCH_SIZE, sizeof(smem_aux_t))) == NULL) { fprintf(stderr, "ERROR: out of memory %s\n", __func__); exit(EXIT_FAILURE); }
    for (int i=0; i<BATCH_SIZE; i++)
    {
        a[i].tmpv[0] = (bwtintv_v *) calloc(1, sizeof(bwtintv_v));
        a[i].tmpv[1] = (bwtintv_v *) calloc(1, sizeof(bwtintv_v));
        if (!a[i].tmpv[0] || !a[i].tmpv[1]) { fprintf(stderr, "ERROR: out of memory %s\n", __func__); exit(EXIT_FAILURE); }
    }
    return a;
}

static void smem_aux_destroy(smem_aux_t *a)
{
    for (int i=0; i<BATCH_SIZE; i++)
    {
        free(a[i].tmpv[0]->a);
        free(a[i].tmpv[0]);
        free(a[i].tmpv[1]->a);
        free(a[i].tmpv[1]);
        free(a[i].mem.a);
        free(a[i].mem1.a);
    }
    free(a);
}

mem_opt_t *mem_opt_init()
{
    mem_opt_t *o;
    if ((o = (mem_opt_t *) calloc(1, sizeof(mem_opt_t))) == NULL)  { fprintf(stderr, "ERROR: out of memory\n"); exit(1); }
    o->flag = 0;
    o->a = 1; o->b = 4;
    o->o_del = o->o_ins = 6;
    o->e_del = o->e_ins = 1;
    o->w = 100;
    o->T = 30;
    o->zdrop = 100;
    o->pen_unpaired = 17;
    o->pen_clip5 = o->pen_clip3 = 5;

    o->max_mem_intv = 20;

    o->min_seed_len = 19;
    o->split_width = 10;
    o->max_occ = 500;
    o->max_chain_gap = 10000;
    o->max_ins = 10000;
    o->mask_level = 0.50;
    o->drop_ratio = 0.50;
    o->XA_drop_ratio = 0.80;
    o->split_factor = 1.5;
    o->chunk_size = 10000000;
    o->n_threads = 1;
    o->max_XA_hits = 5;
    o->max_XA_hits_alt = 200;
    o->max_matesw = 50;
    o->mask_level_redun = 0.95;
    o->min_chain_weight = 0;
    o->max_chain_extend = 1<<30;
    o->mapQ_coef_len = 50; o->mapQ_coef_fac = log(o->mapQ_coef_len);
    bwa_fill_scmat(o->a, o->b, o->mat);
    return o;
}

/******************************
 * De-overlap single-end hits *
 ******************************/

#define alnreg_slt2(a, b) ((a).re < (b).re)
KSORT_INIT(mem_ars2, mem_alnreg_t, alnreg_slt2)

#define alnreg_slt(a, b) ((a).score > (b).score || ((a).score == (b).score && ((a).rb < (b).rb || ((a).rb == (b).rb && (a).qb < (b).qb))))
KSORT_INIT(mem_ars, mem_alnreg_t, alnreg_slt)

#define alnreg_hlt(a, b)  ((a).score > (b).score || ((a).score == (b).score && ((a).is_alt < (b).is_alt || ((a).is_alt == (b).is_alt && (a).hash < (b).hash))))
KSORT_INIT(mem_ars_hash, mem_alnreg_t, alnreg_hlt)

#define alnreg_hlt2(a, b) ((a).is_alt < (b).is_alt || ((a).is_alt == (b).is_alt && ((a).score > (b).score || ((a).score == (b).score && (a).hash < (b).hash))))
KSORT_INIT(mem_ars_hash2, mem_alnreg_t, alnreg_hlt2)

#if MATE_SORT
void sort_alnreg_re(int n, mem_alnreg_t* a) {
    ks_introsort(mem_ars2, n, a);
}

void sort_alnreg_score(int n, mem_alnreg_t* a) {
    ks_introsort(mem_ars, n, a);
}

#endif

#define PATCH_MAX_R_BW 0.05f
#define PATCH_MIN_SC_RATIO 0.90f

int mem_patch_reg(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                  uint8_t *query, const mem_alnreg_t *a, const mem_alnreg_t *b,
                  int *_w)
{
    int w, score, q_s, r_s;
    double r;
    if (bns == 0 || pac == 0 || query == 0) return 0;
    assert(a->rid == b->rid && a->rb <= b->rb);

    if (a->rb < bns->l_pac && b->rb >= bns->l_pac) return 0; // on different strands
    if (a->qb >= b->qb || a->qe >= b->qe || a->re >= b->re) return 0; // not colinear
    w = (a->re - b->rb) - (a->qe - b->qb); // required bandwidth
    w = w > 0? w : -w; // l = abs(l)
    r = (double)(a->re - b->rb) / (b->re - a->rb) - (double)(a->qe - b->qb) / (b->qe - a->qb); // relative bandwidth
    r = r > 0.? r : -r; // r = fabs(r)

    if (bwa_verbose >= 4)
        fprintf(stderr, "* potential hit merge between [%d,%d)<=>[%ld,%ld) and "
               "[%d,%d)<=>[%ld,%ld), @ %s; w=%d, r=%.4g\n",
               a->qb, a->qe, (long)a->rb, (long)a->re, b->qb, b->qe,
               (long)b->rb, (long)b->re, bns->anns[a->rid].name, w, r);

    if (a->re < b->rb || a->qe < b->qb) // no overlap on query or on ref
    {
        if (w > opt->w<<1 || r >= PATCH_MAX_R_BW) return 0; // the bandwidth or the relative bandwidth is too large
    } else if (w > opt->w<<2 || r >= PATCH_MAX_R_BW*2) return 0; // more permissive if overlapping on both ref and query

    // global alignment
    w += a->w + b->w;
    w = w < opt->w<<2? w : opt->w<<2;

    if (bwa_verbose >= 4)
        fprintf(stderr, "* test potential hit merge with global alignment; w=%d\n", w);

    bwa_gen_cigar2(opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, w,
                   bns->l_pac, pac, b->qe - a->qb, query + a->qb, a->rb, b->re,
                   &score, 0, 0);

    q_s = (int)((double)(b->qe - a->qb) / ((b->qe - b->qb) + (a->qe - a->qb)) *
                (b->score + a->score) + .499); // predicted score from query

    r_s = (int)((double)(b->re - a->rb) / ((b->re - b->rb) + (a->re - a->rb)) *
                (b->score + a->score) + .499); // predicted score from ref

    if (bwa_verbose >= 4)
        fprintf(stderr, "* score=%d;(%d,%d)\n", score, q_s, r_s);

    if ((double)score / (q_s > r_s? q_s : r_s) < PATCH_MIN_SC_RATIO) return 0;
    *_w = w;
    return score;
}
/*********************************
 * Test if a seed is good enough *
 *********************************/

#define MEM_SHORT_EXT 50
#define MEM_SHORT_LEN 200

#define MEM_HSP_COEF 1.1f
#define MEM_MINSC_COEF 5.5f
#define MEM_SEEDSW_COEF 0.05f

#if MATE_SORT
int mem_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                    const uint8_t *pac, uint8_t *query, int n,
                    mem_alnreg_t *a)
{
    int m, i, j;
    if (n <= 1) return n;
    for (i = 0; i < n; ++i) a[i].n_comp = 1;

    for (i = 1; i < n; ++i)
    {
        mem_alnreg_t *p = &a[i];
        if (p->rid != a[i-1].rid || p->rb >= a[i-1].re + opt->max_chain_gap)
            continue; // then no need to go into the loop below

        for (j = i - 1; j >= 0 && p->rid == a[j].rid && p->rb < a[j].re + opt->max_chain_gap; --j) {
            mem_alnreg_t *q = &a[j];
            int64_t or_, oq, mr, mq;
            int score, w;
            if (q->qe == q->qb) continue; // a[j] has been excluded
            or_ = q->re - p->rb; // overlap length on the reference
            oq = q->qb < p->qb? q->qe - p->qb : p->qe - q->qb; // overlap length on the query
            mr = q->re - q->rb < p->re - p->rb? q->re - q->rb : p->re - p->rb; // min ref len in alignment
            mq = q->qe - q->qb < p->qe - p->qb? q->qe - q->qb : p->qe - p->qb; // min qry len in alignment
            if (or_ > opt->mask_level_redun * mr && oq > opt->mask_level_redun * mq) { // one of the hits is redundant
                if (p->score < q->score)
                {
                    p->qe = p->qb;
                    break;
                }
                else q->qe = q->qb;
            }
            else if (q->rb < p->rb && (score = mem_patch_reg(opt, bns, pac, query, q, p, &w)) > 0) { // then merge q into p
                p->n_comp += q->n_comp + 1;
                p->seedcov = p->seedcov > q->seedcov? p->seedcov : q->seedcov;
                p->sub = p->sub > q->sub? p->sub : q->sub;
                p->csub = p->csub > q->csub? p->csub : q->csub;
                p->qb = q->qb, p->rb = q->rb;
                p->truesc = p->score = score;
                p->w = w;
                q->qb = q->qe;
            }
        }
    }
    for (i = 0, m = 0; i < n; ++i) // exclude identical hits
        if (a[i].qe > a[i].qb) {
            if (m != i) a[m++] = a[i];
            else ++m;
        }
    n = m;
    return m;
}
#endif

/* Proxy records for exact, allocation-free region sorting.
 * ksx::introsort runs klib's introsort algorithm unchanged on these small
 * records, so the resulting permutation is identical to what ks_introsort
 * (mem_ars2 / mem_ars / mem_ars_hash / mem_ars_hash2) would produce on the
 * full mem_alnreg_t array, including the order of equal keys. */
struct ars_re_key { int64_t re; int32_t idx; };
struct ars_sc_key { int64_t rb; int32_t score, qb, idx; };
struct ars_hash_key { uint64_t hash; int32_t score, is_alt, idx; };

struct ars_scratch {
    std::vector<ars_re_key> k1;
    std::vector<ars_sc_key> k2;
    std::vector<ars_hash_key> kh;
    std::vector<mem_alnreg_t*> pp, fin;
    std::vector<mem_alnreg_t> tmp;
    // rescue cache: for the list identified by ckey (n == cn regions), cord[t]
    // is the array index of the region with the t-th smallest end; all ends
    // are distinct. Valid until the next rescue dedup or pair.
    const void *ckey = 0;
    int cn = 0;
    int64_t max_span = 0;  // positive only for a certified, nonnegative-coordinate list
    std::vector<int> cord, posmap;
};
static inline ars_scratch &ars_tls() { static thread_local ars_scratch s; return s; }

bool mem_rescue_insert_enabled()
{
#if MATE_SORT
    return false;
#else
    static const bool enabled = [] {
        return env_default_on("BWAOPT_RESCUE_INSERT");
    }();
    return enabled;
#endif
}

static inline bool rescue_insert_redundant(const mem_alnreg_t &p, const mem_alnreg_t &q, float mask)
{
    const int64_t or_ = q.re - p.rb;
    const int64_t oq = q.qb < p.qb ? q.qe - p.qb : p.qe - q.qb;
    const int64_t mr = std::min(q.re - q.rb, p.re - p.rb);
    const int64_t mq = std::min(q.qe - q.qb, p.qe - p.qb);
    return or_ > mask * mr && oq > mask * mq;
}

rescue_insert_result mem_rescue_insert(const mem_opt_t *opt, mem_alnreg_v *ma, const mem_alnreg_t &b)
{
    using result = rescue_insert_result;
    ars_scratch &S = ars_tls();
    if (ma->n < 2 || ma->n >= INT_MAX || S.ckey != ma || S.cn != (int)ma->n || !S.max_span)
        return result::no_cache;
    const int n = S.cn;
    const int *cord = S.cord.data();
    const mem_alnreg_t *a = ma->a;
    const float mask = opt->mask_level_redun;
    const int gap = opt->max_chain_gap;
    if (gap < 0 || !(mask >= 0.0f && mask < 1.0f) ||
        b.rb < 0 || b.re <= b.rb || b.qb < 0 || b.qe <= b.qb ||
        std::max(b.re, a[cord[n - 1]].re) > INT64_MAX - gap)
        return result::unsupported;

    int lo = 0, hi = n;
    while (lo < hi) {
        const int mid = lo + (hi - lo) / 2;
        if (a[cord[mid]].re < b.re) lo = mid + 1;
        else hi = mid;
    }
    const int end_at = lo;
    if (end_at < n && a[cord[end_at]].re == b.re)
        return result::end_tie;

    // The candidate as p, with q in descending end order. Earlier disjoint
    // ends cannot affect dedup or the cross-rid certificate.
    for (int i = end_at - 1; i >= 0; --i) {
        const mem_alnreg_t &q = a[cord[i]];
        if (q.re <= b.rb) break;
        if (q.rid != b.rid) return result::rid_geometry;
        if (rescue_insert_redundant(b, q, mask)) return result::redundant;
    }
    // Only the first successor rid run can introduce a new conflict. For
    // later runs the old certificate already bounds starts by an old end
    // greater than b.re. The maximum old span also bounds all later starts.
    if (end_at < n) {
        const int rid = a[cord[end_at]].rid;
        for (int i = end_at; i < n; ++i) {
            const mem_alnreg_t &p = a[cord[i]];
            if (p.re - b.re >= S.max_span || p.rid != rid) break;
            if (p.rb >= b.re) continue;
            if (rid != b.rid) return result::rid_geometry;
            if (rescue_insert_redundant(p, b, mask)) return result::redundant;
        }
    }

    lo = 0; hi = n;
    if (alnreg_slt(a[n - 1], b)) lo = n;
    while (lo < hi) {
        const int mid = lo + (hi - lo) / 2;
        if (alnreg_slt(a[mid], b)) lo = mid + 1;
        else hi = mid;
    }
    const int score_at = lo;
    if (score_at < n && !alnreg_slt(b, a[score_at]))
        return result::score_tie;

    // All comparisons were read-only. Commit the same unique final array
    // and insert the new end rank into the cached integer permutation.
    if ((int)S.cord.size() <= n) S.cord.resize(n + 1);
    if (ma->n == ma->m) kv_resize(mem_alnreg_t, *ma, ma->m << 1);
    if (score_at < n)
        memmove(ma->a + score_at + 1, ma->a + score_at, (n - score_at) * sizeof(*a));
    ma->a[score_at] = b;
    ma->a[score_at].n_comp = 1;
    ++ma->n;
    int *next = S.cord.data();
    if (score_at == n) {
        if (end_at < n)
            memmove(next + end_at + 1, next + end_at, (n - end_at) * sizeof(*next));
    } else {
        for (int i = n; i > end_at; --i) next[i] = next[i - 1] + (next[i - 1] >= score_at);
        for (int i = 0; i < end_at; ++i) next[i] += next[i] >= score_at;
    }
    next[end_at] = score_at;
    S.cn = n + 1;
    S.max_span = std::max(S.max_span, b.re - b.rb);
    return result::survivor;
}

/* newi >= 0 (rescue only, bns == 0): every pair of regions other than a[newi]
 * is known to be non-redundant (a[] minus a[newi] is a mem_sort_dedup_patch
 * fixed point, see rescue_dedup() in bwamem_pair.cpp). Comparisons between two
 * such regions never exclude anything, so only the comparisons involving
 * a[newi] are evaluated, in the same order and with the same scan limits as the
 * full pass. */
static int sort_dedup_impl(const mem_opt_t *opt, const bntseq_t *bns,
                           const uint8_t *pac, uint8_t *query, int n,
                           mem_alnreg_t *a, int newi, const void *key, int *fixed_point)
{
    int m, i, j;
    if (fixed_point) *fixed_point = 0;
    if (n <= 1) {
        if (key) ars_tls().ckey = 0;
        if (fixed_point) *fixed_point = 1; // f() leaves n <= 1 lists untouched
        return n;
    }
    ars_scratch &S = ars_tls();
    if ((int)S.k1.size() < n) {
        S.k1.resize(n); S.k2.resize(n); S.pp.resize(n); S.fin.resize(n); S.tmp.resize(n);
        S.posmap.resize(n);
    }
    ars_re_key *k1 = S.k1.data();
    mem_alnreg_t **pp = S.pp.data();

    /* Fast path (rescue insertion into a cached fixed point y): y's end order
     * is cached and all its ends are distinct; if a[newi]'s end differs from
     * all of them too, the end-sorted order is unique, hence equal to what the
     * introsort below produces, and is obtained by inserting a[newi]. */
    int fast = 0;
    if (newi >= 0 && key && S.ckey == key && S.cn == n - 1) {
        const int *cord = S.cord.data();
        const int64_t bre = a[newi].re;
        int lo = 0, hi = n - 1; // first t with re(y_t) > bre
        while (lo < hi) {
            int mid = (lo + hi) >> 1, c = cord[mid];
            if (a[c < newi? c : c + 1].re > bre) hi = mid; else lo = mid + 1;
        }
        int c0 = lo > 0? cord[lo - 1] : -1;
        if (lo == 0 || a[c0 < newi? c0 : c0 + 1].re != bre) {
            for (i = 0; i < lo; ++i) { int c = cord[i]; pp[i] = &a[c < newi? c : c + 1]; }
            pp[lo] = &a[newi];
            for (i = lo; i < n - 1; ++i) { int c = cord[i]; pp[i + 1] = &a[c < newi? c : c + 1]; }
            fast = 1;
        }
    }
    if (!fast) {
    // sort by the END position, not START! (same permutation as ks_introsort(mem_ars2))
    for (i = 0; i < n; ++i) k1[i].re = a[i].re, k1[i].idx = i;
    ksx::introsort((size_t)n, k1, [](const ars_re_key &x, const ars_re_key &y) { return x.re < y.re; });
    for (i = 0; i < n; ++i) pp[i] = &a[k1[i].idx];
    }

    for (i = 0; i < n; ++i) a[i].n_comp = 1;
    /* Without patching (bns == 0), when every region has re > rb and
     * mask_level_redun >= 0, a pair can only be redundant if q->re > p->rb
     * (or_ > mask_level_redun * mr >= 0). The backward scan visits q in
     * non-increasing re, so once q->re <= p->rb the rest of the scan cannot
     * change anything and is cut short. */
    int early = bns == 0 && opt->mask_level_redun >= 0.0f;
    for (i = 0; early && i < n; ++i)
        if (!(a[i].re > a[i].rb)) early = 0;
    if (newi >= 0) {
        assert(bns == 0);
        int pb = 0;
        while (pp[pb] != &a[newi]) ++pb;
        mem_alnreg_t *b = pp[pb];
        // b as p: the full backward scan
        if (pb > 0 && !(b->rid != pp[pb-1]->rid || b->rb >= pp[pb-1]->re + opt->max_chain_gap)) {
            mem_alnreg_t *p = b;
            for (j = pb - 1; j >= 0 && p->rid == pp[j]->rid && p->rb < pp[j]->re + opt->max_chain_gap; --j) {
                mem_alnreg_t *q = pp[j];
                int64_t or_, oq, mr, mq;
                if (early && q->re <= p->rb) break;
                if (q->qe == q->qb) continue; // a[j] has been excluded
                or_ = q->re - p->rb; // overlap length on the reference
                oq = q->qb < p->qb? q->qe - p->qb : p->qe - q->qb; // overlap length on the query
                mr = q->re - q->rb < p->re - p->rb? q->re - q->rb : p->re - p->rb; // min ref len in alignment
                mq = q->qe - q->qb < p->qe - p->qb? q->qe - q->qb : p->qe - p->qb; // min qry len in alignment
                if (or_ > opt->mask_level_redun * mr && oq > opt->mask_level_redun * mq) { // one of the hits is redundant
                    if (p->score < q->score)
                    {
                        p->qe = p->qb;
                        break;
                    }
                    else q->qe = q->qb;
                }
            }
        }
        // later p: its scan reaches b iff every region in between (all have
        // re >= b->re) and p have b's rid, and p->rb < b->re + max_chain_gap;
        // before b it meets only no-op pairs, after b nothing can change.
        for (i = pb + 1; i < n && b->qe != b->qb; ++i) {
            mem_alnreg_t *p = pp[i], *q = b;
            if (p->rid != b->rid) break; // later scans stop at p before reaching b
            if (!(p->rb < b->re + opt->max_chain_gap)) continue;
            int64_t or_, oq, mr, mq;
            or_ = q->re - p->rb;
            oq = q->qb < p->qb? q->qe - p->qb : p->qe - q->qb;
            mr = q->re - q->rb < p->re - p->rb? q->re - q->rb : p->re - p->rb;
            mq = q->qe - q->qb < p->qe - p->qb? q->qe - q->qb : p->qe - p->qb;
            if (or_ > opt->mask_level_redun * mr && oq > opt->mask_level_redun * mq) {
                if (p->score < q->score) p->qe = p->qb;
                else q->qe = q->qb;
            }
        }
    }
    else
    for (i = 1; i < n; ++i)
    {
        mem_alnreg_t *p = pp[i];
        if (p->rid != pp[i-1]->rid || p->rb >= pp[i-1]->re + opt->max_chain_gap)
            continue; // then no need to go into the loop below

        for (j = i - 1; j >= 0 && p->rid == pp[j]->rid && p->rb < pp[j]->re + opt->max_chain_gap; --j) {
            mem_alnreg_t *q = pp[j];
            int64_t or_, oq, mr, mq;
            int score, w;
            if (early && q->re <= p->rb) break;
            if (q->qe == q->qb) continue; // a[j] has been excluded
            or_ = q->re - p->rb; // overlap length on the reference
            oq = q->qb < p->qb? q->qe - p->qb : p->qe - q->qb; // overlap length on the query
            mr = q->re - q->rb < p->re - p->rb? q->re - q->rb : p->re - p->rb; // min ref len in alignment
            mq = q->qe - q->qb < p->qe - p->qb? q->qe - q->qb : p->qe - p->qb; // min qry len in alignment
            if (or_ > opt->mask_level_redun * mr && oq > opt->mask_level_redun * mq) { // one of the hits is redundant
                if (p->score < q->score)
                {
                    p->qe = p->qb;
                    break;
                }
                else q->qe = q->qb;
            }
            else if (q->rb < p->rb && (score = mem_patch_reg(opt, bns, pac, query, q, p, &w)) > 0) { // then merge q into p
                p->n_comp += q->n_comp + 1;
                p->seedcov = p->seedcov > q->seedcov? p->seedcov : q->seedcov;
                p->sub = p->sub > q->sub? p->sub : q->sub;
                p->csub = p->csub > q->csub? p->csub : q->csub;
                p->qb = q->qb, p->rb = q->rb;
                p->truesc = p->score = score;
                p->w = w;
                q->qb = q->qe;
            }
        }
    }
    for (i = 0, m = 0; i < n; ++i) // exclude identical hits
        if (pp[i]->qe > pp[i]->qb) pp[m++] = pp[i];
    n = m;
    mem_alnreg_t **fin = S.fin.data();
    /* Fast path: y's surviving regions keep their (mem_ars-sorted, distinct-key)
     * array order; a[newi], if kept and if its (score, rb, qb) key differs
     * from all of theirs, is merged in. With distinct keys the sorted order is
     * unique (== the introsort result) and nothing is marked identical. */
    int fast2 = 0;
    if (fast) {
        mem_alnreg_t *b = &a[newi];
        int bkeep = b->qe > b->qb, placed = !bkeep, tie = 0;
        m = 0;
        for (int k = 0; k < (int)S.cn + 1; ++k) {
            if (k == newi) continue;
            mem_alnreg_t *q = &a[k];
            if (!(q->qe > q->qb)) continue;
            if (!placed) {
                if (alnreg_slt(*b, *q)) { fin[m++] = b; placed = 1; }
                else if (!alnreg_slt(*q, *b)) { tie = 1; break; } // equal key
            }
            fin[m++] = q;
        }
        if (!tie) {
            if (!placed) fin[m++] = b;
            fast2 = 1;
        }
    }
    if (!fast2) {
    // same permutation as ks_introsort(mem_ars) on the compacted array
    ars_sc_key *k2 = S.k2.data();
    for (i = 0; i < n; ++i)
        k2[i].rb = pp[i]->rb, k2[i].score = pp[i]->score, k2[i].qb = pp[i]->qb, k2[i].idx = i;
    ksx::introsort((size_t)n, k2, [](const ars_sc_key &x, const ars_sc_key &y) { return alnreg_slt(x, y); });
    // mark identical hits (equal score, rb, qb as the previous one) and exclude them;
    // the first element is always kept.
    if (n > 0) fin[0] = pp[k2[0].idx];
    for (i = 1, m = n > 0? 1 : 0; i < n; ++i) {
        if (k2[i].score == k2[i-1].score && k2[i].rb == k2[i-1].rb && k2[i].qb == k2[i-1].qb)
            continue;
        fin[m++] = pp[k2[i].idx];
    }
    }
    /* Fixed-point test for the output (see rescue_dedup()): no patching,
     * max_chain_gap >= 0 (so q->re > p->rb implies p->rb < q->re + gap and the
     * backward scan reaches every candidate; -G may be negative),
     * 0 <= mask_level_redun < 1, every kept region has re > rb and qe > qb,
     * nothing was marked identical (so pp[0..n) is the kept set in end order),
     * and the rid layout is consistent: whenever a region r precedes p in end
     * order with r->re > p->rb, r has p's rid. Then each pair that could be
     * redundant was compared by the backward scan in this pass, so the kept
     * regions are pairwise non-redundant and their keys distinct. */
    if (fixed_point && bns == 0 && m == n && opt->max_chain_gap >= 0 &&
        opt->mask_level_redun >= 0.0f && opt->mask_level_redun < 1.0f) {
        const mem_alnreg_t *last_other = nullptr;
        int ok = 1;
        for (i = 0; i < n; ++i) {
            const mem_alnreg_t *p = pp[i];
            // The preceding run's last region has the greatest end of any
            // earlier region with a different rid, even when ends are tied.
            if (i > 0 && pp[i - 1]->rid != p->rid) last_other = pp[i - 1];
            if (!(p->re > p->rb && p->qe > p->qb) ||
                (last_other && last_other->re > p->rb)) {
                ok = 0;
                break;
            }
        }
        *fixed_point = ok;
    }
    // rescue cache for the next insertion: end order of the final array
    if (key) {
        S.ckey = 0;
        if (m == n) { // nothing marked identical: pp[0..n) are exactly the kept regions
            int strict = 1;
            for (i = 1; i < n && strict; ++i) if (!(pp[i-1]->re < pp[i]->re)) strict = 0;
            if (strict) {
                int *pos = S.posmap.data();
                if ((int)S.cord.size() < n) S.cord.resize(n);
                for (i = 0; i < m; ++i) pos[fin[i] - a] = i;
                S.max_span = 0;
                if (fixed_point && *fixed_point && mem_rescue_insert_enabled()) {
                    bool nonnegative = true;
                    for (i = 0; i < n; ++i) {
                        const mem_alnreg_t *p = pp[i];
                        S.cord[i] = pos[p - a];
                        nonnegative &= p->rb >= 0 && p->qb >= 0;
                        if (p->rb >= 0) S.max_span = std::max(S.max_span, p->re - p->rb);
                    }
                    if (!nonnegative) S.max_span = 0;
                } else {
                    for (i = 0; i < n; ++i) S.cord[i] = pos[pp[i] - a];
                }
                S.ckey = key; S.cn = n;
            }
        }
    }
    // write the final order; slots that already hold their final region are kept
    int lo = 0, hi = m - 1;
    while (lo < m && fin[lo] == &a[lo]) ++lo;
    while (hi > lo && fin[hi] == &a[hi]) --hi;
    if (lo < m) {
        mem_alnreg_t *tmp = S.tmp.data();
        for (i = lo; i <= hi; ++i) tmp[i - lo] = *fin[i];
        memcpy(a + lo, tmp, (size_t)(hi - lo + 1) * sizeof(mem_alnreg_t));
    }
    return m;
}

int mem_sort_dedup_patch(const mem_opt_t *opt, const bntseq_t *bns,
                         const uint8_t *pac, uint8_t *query, int n,
                         mem_alnreg_t *a)
{
    return sort_dedup_impl(opt, bns, pac, query, n, a, -1, 0, 0);
}

/* Rescue dedup (bns == 0) of the list identified by key. newi >= 0: a[newi]
 * was inserted into a mem_sort_dedup_patch fixed point. Same result as
 * mem_sort_dedup_patch(opt, 0, 0, 0, n, a). */
int mem_sort_dedup_rescue(const mem_opt_t *opt, int n, mem_alnreg_t *a, int newi,
                          const void *key, int *fixed_point)
{
    return sort_dedup_impl(opt, 0, 0, 0, n, a, newi, key, fixed_point);
}

void mem_sort_dedup_cache_reset()
{
    ars_tls().ckey = 0;
}


// return 1 if the seed is merged into the chain
#if defined(__AVX512BW__)
// The two builder instances share this predicate. Preserve its original
// inlining into the seed loop to avoid calls on the ordinary path.
static inline __attribute__((always_inline))
#else
static
#endif
int test_and_merge(const mem_opt_t *opt, int64_t l_pac, mem_chain_t *c,
                          const mem_seed_t *p, int seed_rid, int tid)
{
    int64_t qend, rend, x, y;
    const mem_seed_t *last = &c->seeds[c->n-1];
    qend = last->qbeg + last->len;
    rend = last->rbeg + last->len;

    if (seed_rid != c->rid) return 0; // different chr; request a new chain
    if (p->qbeg >= c->seeds[0].qbeg && p->qbeg + p->len <= qend &&
        p->rbeg >= c->seeds[0].rbeg && p->rbeg + p->len <= rend)
        return 1; // contained seed; do nothing

    if ((last->rbeg < l_pac || c->seeds[0].rbeg < l_pac) &&
        p->rbeg >= l_pac) return 0; // don't chain if on different strand

    x = p->qbeg - last->qbeg; // always non-negtive
    y = p->rbeg - last->rbeg;
    if (y >= 0 && x - y <= opt->w && y - x <= opt->w &&
        x - last->len < opt->max_chain_gap &&
        y - last->len < opt->max_chain_gap) { // grow the chain
        if (c->n == c->m)
        {
            mem_seed_t *auxSeedBuf = NULL;
            int pm = c->m;
            c->m <<= 1;
            if (pm == SEEDS_PER_CHAIN) {  // re-new memory
                if ((auxSeedBuf = (mem_seed_t *) region_arena::zalloc(c->m, sizeof(mem_seed_t), tid)) == NULL) { fprintf(stderr, "ERROR: out of memory auxSeedBuf\n"); exit(1); }
                memcpy_bwamem((char*) (auxSeedBuf), c->m * sizeof(mem_seed_t), c->seeds, c->n * sizeof(mem_seed_t), __FILE__, __LINE__);
                c->seeds = auxSeedBuf;
                tprof[PE13][tid]++;
            } else {  // new memory
                // fprintf(stderr, "[%0.4d] re-allocing old seed, m: %d\n", tid, c->m);
                if ((auxSeedBuf = (mem_seed_t *) region_arena::resize(c->seeds, c->m * sizeof(mem_seed_t), tid)) == NULL) { fprintf(stderr, "ERROR: out of memory auxSeedBuf\n"); exit(1); }
                c->seeds = auxSeedBuf;
            }
            memset((char*) (c->seeds + c->n), 0, (c->m - c->n) * sizeof(mem_seed_t));
        }
        c->seeds[c->n++] = *p;
        return 1;
    }
    return 0; // request to add a new chain
}

int mem_seed_sw(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                int l_query, const uint8_t *query, const mem_seed_t *s)
{
    int qb, qe, rid;
    int64_t rb, re, mid, l_pac = bns->l_pac;
    uint8_t *rseq = 0;
    kswr_t x;

    if (s->len >= MEM_SHORT_LEN) return -1; // the seed is longer than the max-extend; no need to do SW
    qb = s->qbeg, qe = s->qbeg + s->len;
    rb = s->rbeg, re = s->rbeg + s->len;
    mid = (rb + re) >> 1;
    qb -= MEM_SHORT_EXT; qb = qb > 0? qb : 0;
    qe += MEM_SHORT_EXT; qe = qe < l_query? qe : l_query;
    rb -= MEM_SHORT_EXT; rb = rb > 0? rb : 0;
    re += MEM_SHORT_EXT; re = re < l_pac<<1? re : l_pac<<1;
    if (rb < l_pac && l_pac < re) {
        if (mid < l_pac) re = l_pac;
        else rb = l_pac;
    }
    if (qe - qb >= MEM_SHORT_LEN || re - rb >= MEM_SHORT_LEN) return -1; // the seed seems good enough; no need to do SW

    rseq = bns_fetch_seq(bns, pac, &rb, mid, &re, &rid);
    x = ksw_align2(qe - qb, (uint8_t*)query + qb, re - rb, rseq, 5, opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, KSW_XSTART, 0);
    free(rseq);
    return x.score;
}

int mem_chain_weight(const mem_chain_t *c)
{
    int64_t end;
    int j, w = 0, tmp;
    for (j = 0, end = 0; j < c->n; ++j) {
        const mem_seed_t *s = &c->seeds[j];
        if (s->qbeg >= end) w += s->len;
        else if (s->qbeg + s->len > end) w += s->qbeg + s->len - end;
        end = end > s->qbeg + s->len? end : s->qbeg + s->len;
    }
    tmp = w; w = 0;
    for (j = 0, end = 0; j < c->n; ++j) {
        const mem_seed_t *s = &c->seeds[j];
        if (s->rbeg >= end) w += s->len;
        else if (s->rbeg + s->len > end) w += s->rbeg + s->len - end;
        end = end > s->rbeg + s->len? end : s->rbeg + s->len;
    }
    w = w < tmp? w : tmp;
    return w < 1<<30? w : (1<<30)-1;
}

void mem_print_chain(const bntseq_t *bns, mem_chain_v *chn)
{
    int i, j;
    for (i = 0; i < chn->n; ++i)
    {
        mem_chain_t *p = &chn->a[i];
        fprintf(stderr, "* Found CHAIN(%d): n=%d; weight=%d", i, p->n, mem_chain_weight(p));
        for (j = 0; j < p->n; ++j)
        {
            bwtint_t pos;
            int is_rev;
            pos = bns_depos(bns, p->seeds[j].rbeg, &is_rev);
            if (is_rev) pos -= p->seeds[j].len - 1;
            fprintf(stderr, "\t%d;%d;%d,%ld(%s:%c%ld)",
                       p->seeds[j].score, p->seeds[j].len, p->seeds[j].qbeg,
                       (long)p->seeds[j].rbeg, bns->anns[p->rid].name,
                       "+-"[is_rev], (long)(pos - bns->anns[p->rid].offset) + 1);
        }
        fputc('\n', stderr);
    }
}

void mem_flt_chained_seeds(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                           bseq1_t *seq_, int n_chn, mem_chain_t *a)
{
    //double min_l = opt->min_chain_weight?
    // MEM_HSP_COEF * opt->min_chain_weight : MEM_MINSC_COEF * log(l_query);

    int i, j, k;// min_HSP_score = (int)(opt->a * min_l + .499);
    //if (min_l > MEM_SEEDSW_COEF * l_query) return; // don't run the following for short reads

    for (i = 0; i < n_chn; ++i)
    {
        mem_chain_t *c = &a[i];
        const uint8_t *query = (uint8_t*) seq_[c->seqid].seq;
        int l_query = seq_[c->seqid].l_seq;

        double min_l = opt->min_chain_weight?
        MEM_HSP_COEF * opt->min_chain_weight : MEM_MINSC_COEF * log(l_query);
        int min_HSP_score = (int)(opt->a * min_l + .499);
        if (min_l > MEM_SEEDSW_COEF * l_query) continue;

        for (j = k = 0; j < c->n; ++j)
        {
            mem_seed_t *s = &c->seeds[j];
            s->score = mem_seed_sw(opt, bns, pac, l_query, query, s);
            if (s->score < 0 || s->score >= min_HSP_score)
            {
                s->score = s->score < 0? s->len * opt->a : s->score;
                c->seeds[k++] = *s;
            }
        }
        c->n = k;
    }
}

int mem_chain_flt(const mem_opt_t *opt, int n_chn_, mem_chain_t *a_, int tid)
{
    int i, k, n_numc = 0;
    if (n_chn_ == 0) return 0; // no need to filter
    // compute the weight of each chain and drop chains with small weight
    for (i = k = 0; i < n_chn_; ++i)
    {
        mem_chain_t *c = &a_[i];
        c->first = -1; c->kept = 0;
        c->w = mem_chain_weight(c);
        if (c->w < opt->min_chain_weight)
        {
            if (c->m > SEEDS_PER_CHAIN) {
                tprof[PE11][tid] ++;
                free(c->seeds);
            }
            //free(c->seeds);
        }
        else a_[k++] = *c;
    }
    n_chn_ = k;
    // per-thread scratch, reused across reads (no allocation in steady state)
    static thread_local std::vector<std::pair<int, int> > range;
    static thread_local std::vector<flt_key_t> keys;
    static thread_local std::vector<mem_chain_t> sorted_tmp;
    static thread_local std::vector<int> chains_v, cbeg, cend;
    range.clear();
    std::pair<int, int> pr;
    int pseqid = a_[0].seqid;
    pr.first = 0;
    for (i=1; i<n_chn_; i++)
    {
        mem_chain_t *c =&a_[i];
        if (c->seqid != pseqid) {
            pr.second = i;
            range.push_back(pr);
            pr.first = i;
        }
        pseqid = c->seqid;
    }
    pr.second = i;
    range.push_back(pr);

    int ilag = 0;
    for (int l=0; l<range.size(); l++)
    {
        // this keeps int indices of the non-overlapping chains
        chains_v.clear();
        mem_chain_t *a =&a_[range[l].first];
        int n_chn = range[l].second - range[l].first;
        // original code block starts
        // sort by decreasing weight, same permutation as ks_introsort(mem_flt)
        if (keys.size() < (size_t) n_chn) { keys.resize(n_chn); sorted_tmp.resize(n_chn); }
        for (i = 0; i < n_chn; ++i) { keys[i].w = (int) a[i].w; keys[i].idx = i; }
        ksx::introsort((size_t) n_chn, keys.data(), [](const flt_key_t &x, const flt_key_t &y) { return x.w > y.w; });
        memcpy(sorted_tmp.data(), a, n_chn * sizeof(mem_chain_t));
        for (i = 0; i < n_chn; ++i) a[i] = sorted_tmp[keys[i].idx];

        if (cbeg.size() < (size_t) n_chn) { cbeg.resize(n_chn); cend.resize(n_chn); }
        bool valid_intervals = true;
        for (i = 0; i < n_chn; ++i) {
            cbeg[i] = chn_beg(a[i]); cend[i] = chn_end(a[i]);
            if (cbeg[i] < 0 || cend[i] < cbeg[i]) valid_intervals = false;
        }

        // Hoist the shift and spans only when they are representable; otherwise
        // preserve the stock loop's conditional evaluation of these expressions.
        // Stopping chains form a growing prefix of decreasing kept weights.
        // Its first significant overlap stops the scan; without one, only unset
        // first fields and the existence of a suffix overlap can change.
        static thread_local std::vector<int> kept_beg, kept_end, kept_weight, unshadowed;
        static thread_local std::vector<char> kept_alt;
        a[0].kept = 3;
        chains_v.push_back(0);
        if (valid_intervals && opt->min_seed_len >= 0 && opt->min_seed_len <= INT_MAX / 2 &&
            std::isfinite(opt->drop_ratio) && opt->drop_ratio >= 0)
        {
            kept_beg.clear(); kept_end.clear(); kept_weight.clear(); kept_alt.clear();
            unshadowed.clear();
            kept_beg.push_back(cbeg[0]); kept_end.push_back(cend[0]);
            kept_weight.push_back((int) a[0].w); kept_alt.push_back(a[0].is_alt);
            unshadowed.push_back(0);
            int stop_prefix = 0;
            for (i = 1; i < n_chn; ++i)
            {
                const int bi = cbeg[i], ei = cend[i], li = ei - bi;
                const int wi = (int) a[i].w;
                const int nch = (int) chains_v.size();
                while (stop_prefix < nch &&
                       wi < kept_weight[stop_prefix] * opt->drop_ratio &&
                       kept_weight[stop_prefix] - wi >= (opt->min_seed_len << 1))
                    ++stop_prefix;

                const auto overlaps = [&](int j) {
                    const int b_max = kept_beg[j] > bi? kept_beg[j] : bi;
                    const int e_min = kept_end[j] < ei? kept_end[j] : ei;
                    if (e_min <= b_max || (kept_alt[j] && !a[i].is_alt)) return false;
                    const int lj = kept_end[j] - kept_beg[j];
                    const int min_l = li < lj? li : lj;
                    return e_min - b_max >= min_l * opt->mask_level && min_l < opt->max_chain_gap;
                };

                for (k = 0; k < stop_prefix; ++k)
                    if (overlaps(k)) {
                        mem_chain_t *c = &a[chains_v[k]];
                        if (c->first < 0) c->first = i;
                        break;
                    }
                if (k < stop_prefix) continue;

                // No later chain can stop the scan. Only unset first fields
                // and the existence of a significant overlap can change.
                bool large_ovlp = false;
                size_t n_unshadowed = 0;
                for (int j : unshadowed) {
                    mem_chain_t *c = &a[chains_v[j]];
                    if (c->first >= 0) continue;
                    if (j >= stop_prefix && overlaps(j)) {
                        c->first = i;
                        large_ovlp = true;
                    } else unshadowed[n_unshadowed++] = j;
                }
                unshadowed.resize(n_unshadowed);
                if (!large_ovlp)
                    for (k = stop_prefix; k < nch; ++k)
                        if (overlaps(k)) { large_ovlp = true; break; }

                a[i].kept = large_ovlp? 2 : 3;
                chains_v.push_back(i);
                kept_beg.push_back(bi); kept_end.push_back(ei);
                kept_weight.push_back(wi); kept_alt.push_back(a[i].is_alt);
                unshadowed.push_back(nch);
            }
        }
        else
        for (i = 1; i < n_chn; ++i)
        {
            int large_ovlp = 0;
            const int bi = cbeg[i], ei = cend[i];
            const int wi = (int) a[i].w;
            const size_t nch = chains_v.size();
            for (k = 0; k < (int) nch; ++k)
            {
                int j = chains_v[k];
                int b_max = cbeg[j] > bi? cbeg[j] : bi;
                int e_min = cend[j] < ei? cend[j] : ei;
                if (e_min > b_max && (!a[j].is_alt || a[i].is_alt)) { // have overlap; don't consider ovlp where the kept chain is ALT while the current chain is primary
                    int li = ei - bi;
                    int lj = cend[j] - cbeg[j];
                    int min_l = li < lj? li : lj;
                    if (e_min - b_max >= min_l * opt->mask_level && min_l < opt->max_chain_gap) { // significant overlap
                        large_ovlp = 1;
                        if (a[j].first < 0) a[j].first = i; // keep the first shadowed hit s.t. mapq can be more accurate
                        int wj = (int) a[j].w;
                        if (wi < wj * opt->drop_ratio && wj - wi >= opt->min_seed_len<<1)
                            break;
                    }
                }
            }
            if (k == (int) nch)
            {
                chains_v.push_back(i);
                a[i].kept = large_ovlp? 2 : 3;
            }
        }
        struct { size_t n; int *a; } chains = { chains_v.size(), chains_v.data() };
        for (i = 0; i < chains.n; ++i)
        {
            mem_chain_t *c = &a[chains.a[i]];
            if (c->first >= 0) a[c->first].kept = 1;
        }
        for (i = k = 0; i < n_chn; ++i) { // don't extend more than opt->max_chain_extend .kept=1/2 chains
            if (a[i].kept == 0 || a[i].kept == 3) continue;
            if (++k >= opt->max_chain_extend) break;
        }

        for (; i < n_chn; ++i)
            if (a[i].kept < 3) a[i].kept = 0;

        for (i = k = 0; i < n_chn; ++i)  // free discarded chains
        {
            mem_chain_t *c = &a[i];
            if (c->kept == 0)
            {
                if (c->m > SEEDS_PER_CHAIN) {
                    tprof[PE11][tid] ++;
                    free(c->seeds);
                }
                //free(c->seeds);
            }
            else a[k++ - ilag] = a[i];
        }
        // original code block ends
        ilag += n_chn - k;
        n_numc += k;
    }

    return n_numc;
}

static void stage_seed_memo_reads(seed_memo::Block &memo, const bseq1_t *reads, int nseq,
                                  const SMEM *matches, int64_t pass1, int64_t pass2)
{
    if (!memo.admissions || pass2 < seed_memo::min_reseed_intervals ||
        !memo.admissions->accepting.load(std::memory_order_relaxed)) return;

    std::array<int, BATCH_SIZE> work{};
    for (int64_t i = pass1; i < pass1 + pass2; ++i) ++work[matches[i].rid];
    for (int l = 0; l < nseq; ++l) {
        if (work[l] < seed_memo::min_reseed_intervals) continue;
        ++memo.candidates;
        if (auto *entry = memo.admissions->reserve(reads[l])) {
            memo.staged[l] = entry;
            memo.pending.set(l);
        }
    }
    if (memo.pending.any())
        for (int64_t i = 0; i < pass1; ++i)
            if (auto *entry = memo.capture(matches[i].rid)) ++entry->pass1;
}

static bool bsw_regroup_enabled();
// Path counters of the extension schedules, printed at exit with
// BWAOPT_BSW_PATH_REPORT=1 (the tests in test/bsw assert them). Counted at the
// dispatch branch actually taken (attempted) and at the end of a block that
// needed no rerun (completed); test-hook events are counted where they fire.
static std::atomic<long> bsw_path_cnt[20];
enum { BSWP_HEAD, BSWP_STOCK, BSWP_CERT_RERUN, BSWP_SKIP_RERUN, BSWP_SKIP_RERUN_CERT, BSWP_TABLE_FREE,
       BSWP_HEAD_DONE, BSWP_STOCK_DONE, BSWP_INJ_CERT, BSWP_INJ_CERT_LIVE, BSWP_INJ_RERUN_CERT,
       BSWP_POISON, BSWP_SKIP_OMIT, BSWP_R1_CALLS };
static void bsw_path_report()
{
    long c[20]; for (int i = 0; i < 20; i++) c[i] = bsw_path_cnt[i].load();
    fprintf(stderr, "[BSW] schedule: chain-head blocks %ld, stock-schedule blocks %ld; "
            "certificate reruns %ld; skipped-kept reruns %ld (certificate failure inside %ld); table-free retries %ld; "
            "completed without rerun: chain-head %ld, stock %ld\n",
            c[BSWP_HEAD], c[BSWP_STOCK], c[BSWP_CERT_RERUN], c[BSWP_SKIP_RERUN], c[BSWP_SKIP_RERUN_CERT],
            c[BSWP_TABLE_FREE], c[BSWP_HEAD_DONE], c[BSWP_STOCK_DONE]);
    fprintf(stderr, "[BSW] hooks: injected certificate failures %ld (on calls with live tasks %ld), injected failures "
            "inside a skipped-kept rerun %ld, poisoned extension calls %ld, seeds left out %ld; round-1 calls with "
            "tasks %ld; word-compacted calls %ld (with a partial last group %ld)\n",
            c[BSWP_INJ_CERT], c[BSWP_INJ_CERT_LIVE], c[BSWP_INJ_RERUN_CERT], c[BSWP_POISON], c[BSWP_SKIP_OMIT],
            c[BSWP_R1_CALLS], bsw_compact_calls.load(), bsw_compact_partial.load());
    fprintf(stderr, "[BSW] partial-group compactions by band try: try0 %ld try1 %ld\n",
            bsw_compact_partial_try[0].load(), bsw_compact_partial_try[1].load());
}
// Schedule round of the current extension call, for injection records: chain-head round
// (0, 1), -1 stock schedule, -2 the stock rerun after a skipped kept seed.
static thread_local int bsw_sched_round = -1;
static bool bsw_path_report_requested()
{
    static const bool v = [] { const char *e = getenv("BWAOPT_BSW_PATH_REPORT"); return e && e[0] == '1'; }();
    return v;
}
static void bsw_path_report_register()
{
    static pthread_once_t once = PTHREAD_ONCE_INIT;
    pthread_once(&once, []() { atexit(bsw_path_report); });
}

// SA coordinate of a single-occurrence SMEM, as the seeding stage resolves it.
static int64_t exact_table_locate(FMI_search *fmi, const mem_opt_t *opt, const SMEM &p, int tid)
{
    SMEM one = p;
    int64_t coord[64];
#if SA_COMPRESSION
    int64_t n = 0, id = 0;
    fmi->get_sa_entries_prefetch(&one, coord, &n, 1, opt->max_occ, tid, id);
#else
    int cnt = 0;
    fmi->get_sa_entries(&one, coord, &cnt, 1, opt->max_occ);
#endif
    return coord[0];
}

// Exact-read table, seeding side: after the first SMEM pass, a read of the
// table's length whose SMEM covers the whole read with one occurrence, whose
// table entry exists and gives a single-end MAPQ of 60, in a pair where both
// reads qualify, takes no further seeding. Its SMEMs are dropped and
// collect_and_chain gives it one marker chain holding the exact seed.
// Seeding is per read, so the other reads' seeds and chains are unchanged.
static void exact_table_seed(FMI_search *fmi, const mem_opt_t *opt, const bseq1_t *seq_, int nseq,
                             SMEM *matchArray, int64_t &num_smem1, mem_cache *mmc, int tid)
{
    exact_table::Local &local = exact_table::local();
    // Pairs already found through the minimizer index (their reads are masked).
    if (local.pre_rb.size() == (size_t)nseq && !local.disabled) local.seed_rb = local.pre_rb;
    else local.seed_rb.assign(nseq, -1);
    const bntseq_t *bns = fmi->idx->bns;
    const exact_table::Table &table = exact_table::get(bns, fmi->idx->pac);
    if (!table.bytes || local.disabled || !exact_table::usable(opt, table) || (nseq & 1) || nseq > BATCH_SIZE ||
        (mmc->seed_memo && mmc->seed_memo->verify))
        return;
    std::vector<int64_t> rb(nseq, -1);
    for (int64_t i = 0; i < num_smem1; ++i) {
        const SMEM &p = matchArray[i];
        const int len = seq_[p.rid].l_seq;
        if (len != table.length || p.m != 0 || p.n != len - 1 || p.s != 1) continue;
        const int64_t pos = exact_table_locate(fmi, opt, p, tid);
        const int xs = exact_table::lookup(table, pos);
        if (xs < 0) continue;
        const mem_alnreg_t r = exact_table::make_region(opt, bns, pos, len, xs);
        if (mem_approx_mapq_se(opt, &r) != 60) continue;
        rb[p.rid] = pos;
    }
    bool any = false;
    for (int l = 0; l < nseq; ++l)
        if (rb[l] >= 0 && rb[l ^ 1] >= 0) { local.seed_rb[l] = rb[l]; any = true; }
    if (!any) return;
    int64_t kept = 0;
    for (int64_t i = 0; i < num_smem1; ++i)
        if (local.seed_rb[matchArray[i].rid] < 0) matchArray[kept++] = matchArray[i];
    num_smem1 = kept;
}

SMEM *mem_collect_smem(FMI_search *fmi, const mem_opt_t *opt,
                       const bseq1_t *seq_,
                       int nseq,
                       SMEM *matchArray,
                       int32_t *min_intv_ar,
                       int32_t *query_pos_ar,
                       uint8_t *enc_qdb,
                       int32_t *rid,
                       mem_cache *mmc,
                       int64_t &tot_smem,
                       int tid, seed_memo::Block *memo)
{
    int64_t pos = 0;
    int split_len = (int)(opt->min_seed_len * opt->split_factor + .499);
    int64_t num_smem1 = 0, num_smem2 = 0, num_smem3 = 0;
    int max_readlength = -1;

    int32_t *query_cum_len_ar = (int32_t *)_mm_malloc(nseq * sizeof(int32_t), 64);

    // New addition: checks
    // int64_t tot_seq_len = 0;
    // for (int l=0; l<nseq; l++)
    //     tot_seq_len += seq_[l].l_seq;
    // 
    // if (tot_seq_len > mmc->wsize_mem_s[tid]) {
    //     fprintf(stderr, "[%0.4d] REA Re-allocating enc_qdb only\n", tid);
    //     mmc->wsize_mem_s[tid] = tot_seq_len + 1024;
    //     mmc->enc_qdb[tid]     = (uint8_t *) realloc(mmc->enc_qdb[tid],
    //                                                 mmc->wsize_mem_s[tid] * sizeof(uint8_t));
    //     enc_qdb = mmc->enc_qdb[tid];
    // }

    int offset = 0, max_read_len = 0;
    for (int l=0; l<nseq; l++)
    {
        min_intv_ar[l] = 1;
        for (int j=0; j<seq_[l].l_seq; j++) {
            enc_qdb[offset + j] = seq_[l].seq[j];
            // max_read_len = std::max(max_read_len, seq_[l].seq[j]);
        }
        offset += seq_[l].l_seq;
        rid[l] = l;
    }

    max_readlength = seq_[0].l_seq;
    query_cum_len_ar[0] = 0;
    for(int i = 1; i < nseq; i++) {
        query_cum_len_ar[i] = query_cum_len_ar[i - 1] + seq_[i-1].l_seq;
        if (max_readlength < seq_[i].l_seq)
            max_readlength = seq_[i].l_seq;
    }

    // A masked read still contributes its original length to dispatch.
    if (memo) max_readlength = std::max(max_readlength, memo->max_hit_length);
    {
        const std::vector<int64_t> &pre = exact_table::local().pre_rb;
        if (pre.size() == (size_t)nseq)
            for (int l = 0; l < nseq; ++l)
                if (pre[l] >= 0) max_readlength = std::max(max_readlength, exact_table::local().pre_len);
    }
    uint64_t tim_smem = __rdtsc();
    fmi->getSMEMsAllPosBatched(enc_qdb, nseq, seq_, query_cum_len_ar, max_readlength,
                               opt->min_seed_len, matchArray, &num_smem1);
    exact_table_seed(fmi, opt, seq_, nseq, matchArray, num_smem1, mmc, tid);
    // Reads that take the exact-table path run no third pass.
    std::array<bseq1_t, BATCH_SIZE> pass3_masked;
    const bseq1_t *pass3_reads = seq_;
    {
        const std::vector<int64_t> &fast_rb = exact_table::local().seed_rb;
        bool any = false;
        for (int l = 0; l < nseq && !any; ++l) any = fast_rb[l] >= 0;
        if (any && nseq <= BATCH_SIZE) {
            std::copy_n(seq_, nseq, pass3_masked.begin());
            for (int l = 0; l < nseq; ++l)
                if (fast_rb[l] >= 0) pass3_masked[l].l_seq = 0;
            pass3_reads = pass3_masked.data();
        }
    }
    tprof[SMEM1][tid] += __rdtsc() - tim_smem;
    // New addition: checks
    // if (num_smem1 > mmc->wsize_mem_r[tid]) {
    //     fprintf(stderr, "[%0.4d] REA Re-allocating min_intv, query_pos, & rid\n", tid);
    //     mmc->wsize_mem_r[tid] = num_smem1 + 1024;
    //     mmc->min_intv_ar[tid]  = (int32_t *) realloc(mmc->min_intv_ar[tid],
    //                                                  mmc->wsize_mem_r[tid] *  sizeof(int32_t));
    //     mmc->query_pos_ar[tid] = (int16_t *) realloc(mmc->query_pos_ar[tid],
    //                                                  mmc->wsize_mem_r[tid] *  sizeof(int16_t));
    //     mmc->rid[tid]          = (int32_t *) realloc(mmc->rid[tid],
    //                                                   mmc->wsize_mem_r[tid] * sizeof(int32_t));
    // }

    // fprintf(stderr, "num_smem1: %d\n", num_smem1);
    int64_t mem_lim = 0;
    const uint64_t gather_start = __rdtsc();
    constexpr int64_t max_repeat_parents = 16384;
    static thread_local std::unique_ptr<int64_t[]> repeat_parents;
    bool repeat = fmi->repeat_reseed_enabled() &&
                  num_smem1 + (memo ? memo->hit_pass1 : 0) <= max_repeat_parents;
    if (repeat && !repeat_parents) {
        repeat_parents.reset(new (std::nothrow) int64_t[max_repeat_parents]);
        repeat = bool(repeat_parents);
    }
    for (int64_t i=0; i<num_smem1; i++)
    {
        SMEM *p = &matchArray[i];
        int start = p->m, end = p->n +1;
        if (end - start < split_len || p->s > opt->split_width)
            continue;

        int len = seq_[p->rid].l_seq;

        rid[pos] = p->rid;

        // pass-2 midpoint; int32 (stock int16 wrapped for reads >= 32768 bp)
        query_pos_ar[pos] = (end + start)>>1;

        assert(query_pos_ar[pos] < len);

        min_intv_ar[pos] = p->s + 1;
        if (repeat) repeat_parents[pos] = i;
        pos ++;
        // mem_lim += seq_[p->rid].l_seq;
        mem_lim += end - start;
    }

    tprof[SMEM2][tid] += __rdtsc() - gather_start;
    #if 1
    // fprintf(stderr, "num_smem2: %d, lim: %d\n", num_smem2, mem_lim + num_smem1 + offset);
    if (mmc->wsize_mem[tid] < mem_lim + num_smem1) {
        fprintf(stderr, "[%0.4d] REA Re-allocating SMEM data structures after num_smem1\n", tid);
        int64_t tmp = mmc->wsize_mem[tid];
        mmc->wsize_mem[tid] = mem_lim + num_smem1;
        
        SMEM* ptr1 = mmc->matchArray[tid];
        // ptr2 = w.mmc.min_intv_ar;
        // ptr3 =
        fprintf(stderr, "Realloc size from: %d to :%d\n", tmp, mmc->wsize_mem[tid]);
        mmc->matchArray[tid]    = (SMEM *) _mm_malloc(mmc->wsize_mem[tid] * sizeof(SMEM), 64);
        assert(mmc->matchArray[tid] != NULL);
        matchArray = mmc->matchArray[tid];
        // w.mmc.min_intv_ar[l]   = (int32_t *) malloc(w.mmc.wsize_mem[l] * sizeof(int32_t));
        // w.mmc.query_pos_ar[tid]  = (int16_t *) malloc(w.mmc.wsize_mem[l] * sizeof(int16_t));
        // w.mmc.enc_qdb[l]       = (uint8_t *) malloc(w.mmc.wsize_mem[l] * sizeof(uint8_t));
        // w.mmc.rid[l]           = (int32_t *) malloc(w.mmc.wsize_mem[l] * sizeof(int32_t));
        //w.mmc.lim[l]         = (int32_t *) _mm_malloc((BATCH_SIZE + 32) * sizeof(int32_t), 64);
        for (int i=0; i<num_smem1; i++) {
            mmc->matchArray[tid][i] = ptr1[i];
        }
        _mm_free(ptr1);
    }
    #endif
    
    tim_smem = __rdtsc();
    if (repeat && pos)
        fmi->getSMEMsOnePosRepeat(enc_qdb, query_pos_ar, min_intv_ar, rid, pos,
                                  seq_, query_cum_len_ar, max_readlength,
                                  opt->min_seed_len, matchArray + num_smem1, &num_smem2,
                                  matchArray, repeat_parents.get());
    else
        fmi->getSMEMsOnePosBatched(enc_qdb, query_pos_ar, min_intv_ar, rid, pos,
                                   seq_, query_cum_len_ar, max_readlength,
                                   opt->min_seed_len, matchArray + num_smem1, &num_smem2);
    if (memo) stage_seed_memo_reads(*memo, seq_, nseq, matchArray, num_smem1, num_smem2);
    tprof[SMEM2][tid] += __rdtsc() - tim_smem;
    // assert(mmc->wsize_mem[tid] > (num_smem1 + num_smem2));
    // fprintwsize_mem_rf(stderr, "num_smem2: %d\n", num_smem2);
    if (opt->max_mem_intv > 0)
    {
        #if 1
		if (mmc->wsize_mem[tid] < num_smem2 + offset*1.0/(opt->min_seed_len + 1) + num_smem1) {
            int64_t tmp = mmc->wsize_mem[tid];
		    mmc->wsize_mem[tid] = num_smem2 + offset*1.0/(opt->min_seed_len + 1) + num_smem1;
		    SMEM* ptr1 = mmc->matchArray[tid];
            fprintf(stderr, "[%0.4d] REA Re-allocating SMEM data structures after num_smem2\n", tid);
            fprintf(stderr, "Realloc2 size from: %d to :%d\n", tmp, mmc->wsize_mem[tid]);
		    mmc->matchArray[tid]    = (SMEM *) _mm_malloc(mmc->wsize_mem[tid] * sizeof(SMEM), 64);
		    assert(mmc->matchArray[tid] != NULL);
		    matchArray = mmc->matchArray[tid];
		    // keep the pass-1 AND pass-2 SMEMs (stock copied only num_smem1,
		    // leaving the pass-2 part of the new array uninitialized)
		    for (int64_t i=0; i<num_smem1 + num_smem2; i++) {
		        mmc->matchArray[tid][i] = ptr1[i];
		    }
		    _mm_free(ptr1);
		}
        #endif
        for (int l=0; l<nseq; l++)
            min_intv_ar[l] = opt->max_mem_intv;

        tim_smem = __rdtsc();
        num_smem3 = fmi->bwtSeedStrategyBatched(enc_qdb, min_intv_ar,
                                                nseq, pass3_reads, query_cum_len_ar,
                                                opt->min_seed_len + 1,
                                                matchArray + num_smem1 + num_smem2);
        tprof[SMEM3][tid] += __rdtsc() - tim_smem;
    }
    tot_smem = num_smem1 + num_smem2 + num_smem3;
    // assert(mmc->wsize_mem[tid] > (tot_smem));
    // fprintf(stderr, "num_smems: %d %d %d, %d\n", num_smem1, num_smem2, num_smem3, tot_smem);
    tim_smem = __rdtsc();
    // Batched kernels: one counting sort by read + (m, n) sort per read gives
    // the same array as the stock qsort + per-read introsort below (it falls
    // back to them if two tied entries differ; see sortSMEMsFast).
    const bool fast_sorted = FMI_search::sortSMEMsFast(matchArray, tot_smem, nseq);
    {
        static std::atomic<bool> fallback_noted(false);
        if (!fast_sorted && !fallback_noted.exchange(true))
            fprintf(stderr, "[SMEM] note: fast SMEM sort fell back to the stock sort for a block\n");
    }
    if (!fast_sorted && memo) {
        // The stock tie ordering can depend on block layout. Retry an
        // unmasked block if it contained hits, and never save such a stream.
        memo->discard(nseq);
        if (memo->last_hit >= 0) {
            _mm_free(query_cum_len_ar);
            return nullptr;
        }
    }
    if (!fast_sorted) {
#if BWAOPT_HAVE_CROSS_WITNESS
    if (cross_witness::block) cross_witness::materialize(matchArray, tot_smem);
#endif
    fmi->sortSMEMs(matchArray, &tot_smem, nseq, seq_[0].l_seq, 1); // seq_[0].l_seq - only used for blocking when using nthreads

    pos = 0;
    int64_t smem_ptr = 0;
    for (int l=0; l<nseq && pos < tot_smem - 1; l++) {
        pos = smem_ptr - 1;
        do {
            pos++;
        } while (pos < tot_smem - 1 && matchArray[pos].rid == matchArray[pos + 1].rid);
        int64_t n = pos + 1 - smem_ptr;

        if (n > 0)
            ks_introsort(mem_intv1, n, &matchArray[smem_ptr]);
        smem_ptr = pos + 1;
    }
    }
    tprof[SMEM_SORT][tid] += __rdtsc() - tim_smem;

    _mm_free(query_cum_len_ar);
    return matchArray;
}

#if SA_COMPRESSION
static int64_t sa_window_end(const SMEM *matches, int64_t end, int64_t num_smem,
                             const bseq1_t *reads, uint32_t read_end,
                             const mem_opt_t *opt, size_t &slots)
{
    constexpr size_t slot_limit = 256;
    while (end < num_smem && slots < slot_limit && matches[end].rid < read_end) {
        const uint32_t rid = matches[end].rid;
        if (reads[rid].l_seq < opt->min_seed_len) break;
        size_t next_slots = slots;
        int64_t next = end;
        do {
            next_slots += sa_lookup::emitted_count(matches[next++].s, opt->max_occ);
        } while (next_slots <= slot_limit && next < num_smem && matches[next].rid == rid);
        if (next_slots > slot_limit) break;
        slots = next_slots;
        end = next;
    }
    return end;
}
#endif

#if defined(__AVX512BW__)
#include "compact_chain_tree.h"
#include "chain_directory.h"


static bool chain_directory_enabled()
{
    static const bool enabled = [] {
        return env_default_on("BWAOPT_CHAIN_DIRECTORY");
    }();
    return enabled;
}

static bool compact_chain_enabled()
{
    static const bool enabled = [] {
        return env_default_on("BWAOPT_COMPACT_CHAIN");
    }();
    return enabled;
}

template<bool TryCompact, bool TryDirectory = false>
static void mem_chain_seeds_impl(FMI_search *fmi, const mem_opt_t *opt,
                     const bntseq_t *bns,
                     const bseq1_t *seq_,
                     int nseq,
                     int tid,
                     mem_chain_v *chain_ar,
                     mem_seed_t *seedBuf,
                     int64_t seedBufSize,
                     SMEM *matchArray,
                     int64_t num_smem, mech_scratch &scratch, seed_memo::Block *memo)
#else
void mem_chain_seeds(FMI_search *fmi, const mem_opt_t *opt,
                     const bntseq_t *bns,
                     const bseq1_t *seq_,
                     int nseq,
                     int tid,
                     mem_chain_v *chain_ar,
                     mem_seed_t *seedBuf,
                     int64_t seedBufSize,
                     SMEM *matchArray,
                     int64_t num_smem, mech_scratch &scratch, seed_memo::Block *memo)
#endif
{
    int b, e, l_rep, size = 0;
    int64_t i, pos = 0;
    int64_t smem_ptr = 0;
    int64_t l_pac = bns->l_pac;

    int num[nseq];
    memset(num, 0, nseq*sizeof(int));
    int64_t seedBufCount = 0;
    int64_t *sa_coord = nullptr;
#if SA_COMPRESSION
    int64_t window_end = 0, sa_slot = 0;
    constexpr int window_reads = 8;
#endif

    for (int l=0; l<nseq; l++)
        kv_init(chain_ar[l]);

    // filter seq at early stage than this!, shifted to collect!!!
    // if (len < opt->min_seed_len) return chain; // if the query is shorter than the seed length, no match

    uint64_t tim = __rdtsc();
    static const bool route_contigs = [] {
        return env_default_on("BWAOPT_CONTIG_ROUTING");
    }();
    contig_routing::Directory contigs(*bns, route_contigs);
    // The inherited loop skips a block with exactly one SMEM. Each memo
    // hit represents multiple original intervals, wherever it occurs. So do
    // exact-table reads: they come in pairs and each had at least its
    // whole-read SMEM, so stock's count for such a block is at least two.
    bool has_hit = memo && memo->last_hit >= 0;
    {
        const std::vector<int64_t> &fast_rb = exact_table::local().seed_rb;
        for (size_t l = 0; l < fast_rb.size() && !has_hit; ++l) has_hit = fast_rb[l] >= 0;
    }
    for (int l = 0; l < nseq && smem_ptr < num_smem && (num_smem > 1 || has_hit); ++l)
    {
        // addition, FIX FIX FIX!!!!! THIS!!!!
        //if (aux_->mem.n == 0) continue;

        if (matchArray[smem_ptr].rid > l) continue;
        if (seq_[l].l_seq < opt->min_seed_len) continue;
        assert(matchArray[smem_ptr].rid == l);

        // per-thread tree, emptied for each read (state identical to kb_init)
        struct chn_tree_holder { // owns the tree; freed when the worker thread exits
            kbtree_t(chn) *t = NULL;
            ~chn_tree_holder() { if (t) kb_destroy(chn, t); }
        };
        static thread_local chn_tree_holder tls_tree;
#if defined(__AVX512BW__)
        kbtree_t(chn) *tree = nullptr;
        if constexpr (!TryCompact) {
#endif
        if (tls_tree.t == NULL) tls_tree.t = kb_init(chn, KB_DEFAULT_SIZE + 8); // +8, due to addition of counters in chain
        else tls_tree.t = kb_reset(chn, tls_tree.t, KB_DEFAULT_SIZE + 8);
#if defined(__AVX512BW__)
            tree = tls_tree.t;
        }
#else
        kbtree_t(chn) *tree = tls_tree.t;
#endif
        mem_chain_v *chain = &chain_ar[l];
        size = 0;

        b = e = l_rep = 0;
        pos = smem_ptr - 1;
        size_t sa_slots = 0;
        //for (i = 0, b = e = l_rep = 0; i < aux_->mem.n; ++i) // compute frac_rep
        do
        {
            pos ++;
            SMEM *p = &matchArray[pos];
            int sb = p->m, se = p->n + 1;
            sa_slots = mech_add(sa_slots, sa_lookup::emitted_count(p->s, opt->max_occ));
            if (p->s <= opt->max_occ) continue;
            if (sb > e) l_rep += e - b, b = sb, e = se;
            else e = e > se? e : se;
        } while (pos < num_smem - 1 && matchArray[pos].rid == matchArray[pos + 1].rid);
        l_rep += e - b;

#if defined(__AVX512BW__)
        compact_chain::Tree *compact = nullptr;
        chain_directory::Directory *directory = nullptr;
        if constexpr (TryCompact) {
            // sa_slots counts only this read. Select and reserve before the
            // SA window can add neighboring reads or any seed is consumed.
            static thread_local compact_chain::Tree tls_compact;
            if constexpr (TryDirectory) {
                static thread_local chain_directory::Directory tls_directory;
                if (tls_directory.reset(sa_slots, l_pac, seq_[l].l_seq, *opt))
                    directory = &tls_directory;
            }
            if (!directory && tls_compact.reset(sa_slots)) {
                CD_AUDIT(if constexpr (TryDirectory) chain_directory::stats.compact_fallback_bytes =
                    compact_chain::TreeTestAccess::bytes(tls_compact));
                compact = &tls_compact;
            } else if (!directory) {
                if (tls_tree.t == NULL) tls_tree.t = kb_init(chn, KB_DEFAULT_SIZE + 8);
                else tls_tree.t = kb_reset(chn, tls_tree.t, KB_DEFAULT_SIZE + 8);
                tree = tls_tree.t;
            }
        }
#endif

        mech_buffer oversized_sa;
        #if SA_COMPRESSION
        const size_t read_slots = sa_slots;
        if (smem_ptr == window_end) {
            // Interleave the walks from a few adjacent reads. Chain each read
            // below in input order and consume its coordinates in seed order.
            window_end = sa_window_end(matchArray, pos + 1, num_smem, seq_,
                                       std::min(l + window_reads, nseq), opt, sa_slots);
            // A read beyond the retention limit occupies its own window.
            mech_buffer &coord_buffer = sa_slots <= sa_lookup::retained_slots ? scratch.sa : oversized_sa;
            sa_coord = static_cast<int64_t *>(coord_buffer.reserve_elements(sa_slots, sizeof(int64_t)));
            sa_slot = 0;
            int64_t id = 0, ncoords = 0;
            uint64_t tim = __rdtsc();
            fmi->get_sa_entries_prefetch(&matchArray[smem_ptr], sa_coord, &ncoords,
                                         window_end - smem_ptr, opt->max_occ, tid, id);
            tprof[MEM_SA][tid] += __rdtsc() - tim;
        }
        if (memo && read_slots) {
            const auto *first = sa_coord + sa_slot;
            if (memo->audit)
                (*memo->audit)[l].coordinates.assign(first, first + read_slots);
            if (auto *entry = memo->capture(l)) {
                try {
                    if (entry->fits(read_slots, sizeof(int64_t)))
                        entry->stream.coordinates.assign(first, first + read_slots);
                    else memo->complete(l, false);
                } catch (const std::bad_alloc &) {
                    memo->complete(l, false);
                }
            }
        }
        #else
        mech_buffer &coord_buffer = sa_slots <= sa_lookup::retained_slots ? scratch.sa : oversized_sa;
        sa_coord = static_cast<int64_t *>(coord_buffer.reserve_elements(sa_slots, sizeof(int64_t)));
        #endif

        for (i = smem_ptr; i <= pos; i++)
        {
            SMEM *p = &matchArray[i];
            const int32_t count = sa_lookup::emitted_count(p->s, opt->max_occ);
            const int32_t slen = p->n + 1 - p->m;
            if (count == 0) continue;

            int cnt = 0;
            #if !SA_COMPRESSION
            uint64_t tim = __rdtsc();
            fmi->get_sa_entries(p, sa_coord, &cnt, 1, opt->max_occ);
            tprof[MEM_SA][tid] += __rdtsc() - tim;
            #endif

            cnt = 0;
            for (int32_t occurrence = 0; occurrence < count; ++occurrence)
            {
                mem_chain_t tmp, *lower, *upper;
                mem_seed_t s;
                int rid, to_add = 0;

                #if SA_COMPRESSION
                s.rbeg = tmp.pos = sa_coord[sa_slot++];
                #else
                s.rbeg = tmp.pos = sa_coord[cnt++];
                #endif

                s.qbeg = p->m;
                s.score= s.len = slen;
                if (s.rbeg < 0 || s.len < 0)
                    fprintf(stderr, "rbeg: %ld, slen: %d, cnt: %d, n: %d, m: %d, num_smem: %ld\n",
                            s.rbeg, s.len, cnt-1, p->n, p->m, num_smem);

                rid = contigs.interval(s.rbeg, s.rbeg + s.len);
                // bridging multiple reference sequences or the
                // forward-reverse boundary; TODO: split the seed;
                // don't discard it!!!
                if (rid < 0) continue;
#if defined(__AVX512BW__)
                compact_chain::Tree::Lookup lookup;
                chain_directory::Directory::Lookup directory_lookup;
                if (directory) {
                    if (!directory->migrated() && !directory->valid(s))
                        directory->migrate(false);
                    directory_lookup = directory->find(tmp);
                    auto *previous = directory_lookup.lower;
                    const int before = previous ? previous->n : 0;
                    to_add = !previous || !test_and_merge(opt, l_pac, previous, &s, rid, tid);
                    CD_AUDIT(if (!to_add && directory->migrated()) ++chain_directory::stats.migrated_merges);
                    if (!directory->migrated() && previous) {
                        if (!to_add) {
                            directory->accepted(*previous, before);
                        } else if (previous->pos == tmp.pos) {
                            // The unique equal descriptor already rejected the
                            // merge without mutation. Rebuild only to recover
                            // the native full-path token for this insertion.
                            directory->migrate(true);
                            directory_lookup = directory->find(tmp);
                        }
                    }
                } else if (compact) {
                    lookup = compact->find(tmp);
                    to_add = !lookup.lower || !test_and_merge(opt, l_pac, lookup.lower, &s, rid, tid);
                } else
#endif
                if (kb_size(tree))
                {
                    kb_intervalp(chn, tree, &tmp, &lower, &upper); // find the closest chain

                    if (!lower || !test_and_merge(opt, l_pac, lower, &s, rid, tid))
                        to_add = 1;
                }
                else to_add = 1;

                //uint64_t tim = __rdtsc();
                if (to_add) // add the seed as a new chain
                {
                    tmp.n = 1; tmp.m = SEEDS_PER_CHAIN;
                    if((seedBufCount + tmp.m) > seedBufSize)
                    {
                        tmp.m += 1;
                        tmp.seeds = (mem_seed_t *)region_arena::zalloc(tmp.m, sizeof(mem_seed_t), tid);
                        assert(tmp.seeds != NULL);
                        tprof[PE13][tid]++;
                    }
                    else {
                        tmp.seeds = seedBuf + seedBufCount;
                        seedBufCount += tmp.m;
                    }
                    memset((char*) (tmp.seeds), 0, tmp.m * sizeof(mem_seed_t));
                    tmp.seeds[0] = s;
                    tmp.rid = rid;
                    tmp.seqid = l;
                    tmp.is_alt = !!bns->anns[rid].is_alt;
#if defined(__AVX512BW__)
                    if (directory) directory->put(tmp, directory_lookup);
                    else if (compact) compact->put(tmp, lookup);
                    else
#endif
                    kb_putp(chn, tree, &tmp);
                    num[l]++;
                }
            }
        } // seeds

        smem_ptr = pos + 1;
#if defined(__AVX512BW__)
        if (directory) size = directory->size();
        else if (compact) size = compact->size();
        else
#endif
        size = kb_size(tree);
        // tprof[PE21][0] += kb_size(tree) * sizeof(mem_chain_t);

        // kv_resize from an empty vector, in the worker's retained arena.
        chain->m = size;
        chain->a = (mem_chain_t *) region_arena::resize(chain->a, (size ? size : 1) * sizeof(mem_chain_t), tid);
        if (!chain->a) err_fatal_simple("out of memory allocating chains");

#if defined(__AVX512BW__)
        if (directory) {
            directory->materialize(*chain);
        } else if (compact) {
            compact->materialize(*chain);
        } else
#endif
#define traverse_func(p_) (chain->a[chain->n++] = *(p_))
        __kb_traverse(mem_chain_t, tree, traverse_func);
#undef traverse_func

        for (i = 0; i < chain->n; ++i)
            chain->a[i].frac_rep = (float)l_rep / seq_[l].l_seq;

    } // iterations over input reads
    tprof[MEM_SA_BLOCK][tid] += __rdtsc() - tim;

    // sa_coord is retained by this worker.
}

#if defined(__AVX512BW__)
void mem_chain_seeds(FMI_search *fmi, const mem_opt_t *opt,
                     const bntseq_t *bns,
                     const bseq1_t *seq_,
                     int nseq,
                     int tid,
                     mem_chain_v *chain_ar,
                     mem_seed_t *seedBuf,
                     int64_t seedBufSize,
                     SMEM *matchArray,
                     int64_t num_smem, mech_scratch &scratch, seed_memo::Block *memo)
{
    if (compact_chain_enabled() && chain_directory_enabled()) {
        mem_chain_seeds_impl<true, true>(fmi, opt, bns, seq_, nseq, tid, chain_ar,
                                        seedBuf, seedBufSize, matchArray, num_smem, scratch, memo);
    } else if (compact_chain_enabled())
        mem_chain_seeds_impl<true>(fmi, opt, bns, seq_, nseq, tid, chain_ar,
                                  seedBuf, seedBufSize, matchArray, num_smem, scratch, memo);
    else
        mem_chain_seeds_impl<false>(fmi, opt, bns, seq_, nseq, tid, chain_ar,
                                   seedBuf, seedBufSize, matchArray, num_smem, scratch, memo);
}
#endif


static void record_intervals(const SMEM *first, const SMEM *end, seed_memo::Stream &stream)
{
    stream.intervals.reserve(end - first);
    for (; first != end; ++first) {
#if BWAOPT_HAVE_CROSS_WITNESS
        SMEM seed = cross_witness::numeric(*first);
#else
        SMEM seed = *first;
#endif
        seed.rid = 0;
        stream.intervals.push_back(seed);
    }
}

static bool collect_and_chain(FMI_search *fmi,
                     const mem_opt_t *opt,
                     bseq1_t *seq_,
                     int nseq,
                     mem_chain_v *chain_ar,
                     mem_seed_t *seedBuf,
                     int64_t seedBufSize,
                     mem_cache *mmc,
                     int tid, int64_t tot_len, seed_memo::Block *memo)
{
    int64_t num_smem = 0;
    mem_chain_v *chn;
    uint64_t tim;
    // tot_len *= N_SMEM_KERNEL;
    // fprintf(stderr, "wsize: %d, tot_len: %d\n", mmc->wsize_mem[tid], tot_len);
    // This covers enc_qdb/SMEM reallocs.  The three buffers are tracked
    // separately: mem_collect_smem() may grow matchArray (wsize_mem) on its
    // own, so wsize_mem is no longer a valid bound for enc_qdb or the
    // per-item arrays (stock assumed it was and could overflow enc_qdb on
    // the next block).
    if (tot_len >= mmc->wsize_mem[tid])
    {
        fprintf(stderr, "[%0.4d] Re-allocating SMEM data structures due to enc_qdb\n", tid);
        int64_t tmp = mmc->wsize_mem[tid];
        mmc->wsize_mem[tid] = tot_len;
        mmc->matchArray[tid]   = (SMEM *) _mm_realloc(mmc->matchArray[tid],
                                                      tmp, mmc->wsize_mem[tid], sizeof(SMEM));
            //realloc(mmc->matchArray[tid], mmc->wsize_mem[tid] *   sizeof(SMEM));
        // w.mmc.lim[l]        = (int32_t *) _mm_malloc((BATCH_SIZE + 32) * sizeof(int32_t), 64);
    }
    // enc_qdb holds the concatenated reads of this block: tot_len bytes.
    if (tot_len >= mmc->wsize_mem_s[tid])
    {
        mmc->wsize_mem_s[tid] = tot_len;
        mmc->enc_qdb[tid]      = (uint8_t *) realloc(mmc->enc_qdb[tid],
                                                      mmc->wsize_mem_s[tid] * sizeof(uint8_t));
        assert(mmc->enc_qdb[tid] != NULL);
    }
    // min_intv_ar / query_pos_ar / rid are indexed by read (< nseq <= tot_len)
    // and by re-seeding item (< num_smem1 <= matchArray capacity).
    if (mmc->wsize_mem_r[tid] < mmc->wsize_mem[tid] || mmc->wsize_mem_r[tid] < nseq)
    {
        mmc->wsize_mem_r[tid] = mmc->wsize_mem[tid] > nseq ? mmc->wsize_mem[tid] : nseq;
        mmc->min_intv_ar[tid]  = (int32_t *) realloc(mmc->min_intv_ar[tid],
                                                     mmc->wsize_mem_r[tid] *  sizeof(int32_t));
        mmc->query_pos_ar[tid] = (int32_t *) realloc(mmc->query_pos_ar[tid],
                                                     mmc->wsize_mem_r[tid] *  sizeof(int32_t));
        mmc->rid[tid]          = (int32_t *) realloc(mmc->rid[tid],
                                                      mmc->wsize_mem_r[tid] * sizeof(int32_t));
        assert(mmc->min_intv_ar[tid] != NULL && mmc->query_pos_ar[tid] != NULL && mmc->rid[tid] != NULL);
    }

    SMEM    *matchArray   = mmc->matchArray[tid];
    int32_t *min_intv_ar  = mmc->min_intv_ar[tid];
    int32_t *query_pos_ar = mmc->query_pos_ar[tid];
    uint8_t *enc_qdb      = mmc->enc_qdb[tid];
    int32_t *rid          = mmc->rid[tid];
    int64_t  *wsize_mem   = &mmc->wsize_mem[tid];

    tim = __rdtsc();
    /********************** Kernel 1: FM+SMEMs *************************/
    printf_(VER, "6. Calling mem_collect_smem.., tid: %d\n", tid);
#if BWAOPT_HAVE_CROSS_WITNESS
    cross_witness::Scope witness_scope(fmi, seq_, nseq,
        opt->min_seed_len == 19 && opt->max_mem_intv == 20 && opt->split_factor == 1.5);
#endif
    const bseq1_t *seed_reads = seq_;
    std::array<bseq1_t, BATCH_SIZE> masked;
    if (memo && memo->last_hit >= 0) {
        std::copy_n(seq_, nseq, masked.begin());
        for (int l = 0; l <= memo->last_hit; ++l)
            if (memo->hits[l]) masked[l].l_seq = 0;
        seed_reads = masked.data();
    }
    // Exact-table pairs found through the minimizer index skip seeding
    // entirely (masked like memo hits); exact_table_seed adds them to the
    // pass-1 detections.
    {
        exact_table::Local &local = exact_table::local();
        local.pre_rb.assign(nseq, -1);
        const bntseq_t *bns = fmi->idx->bns;
        const exact_table::Table &table = exact_table::get(bns, fmi->idx->pac);
        const exact_table::MinIndex &index = table.bytes ? exact_table::get_index(bns, fmi->idx->pac)
                                                         : exact_table::MinIndex();
        if (index.slots && !local.disabled && exact_table::usable(opt, table) && !(nseq & 1) &&
            nseq <= BATCH_SIZE && !(mmc->seed_memo && mmc->seed_memo->verify)) {
            std::vector<int64_t> rb(nseq, -1), found;
            std::vector<int> ids, lens;
            std::vector<const uint8_t *> qs;
            for (int l = 0; l < nseq; ++l) {
                if (seed_reads[l].l_seq != table.length) continue;   // also skips memo hits
                ids.push_back(l); qs.push_back((const uint8_t *)seq_[l].seq); lens.push_back(seq_[l].l_seq);
            }
            found.resize(ids.size());
            exact_table::index_locate_batch(index, fmi->idx->pac, qs.data(), lens.data(), (int)ids.size(), found.data());
            for (size_t t = 0; t < ids.size(); ++t) {
                const int l = ids[t];
                const int64_t pos = found[t];
                if (pos < 0) continue;
                const int xs = exact_table::lookup(table, pos);
                if (xs < 0) continue;
                const mem_alnreg_t r = exact_table::make_region(opt, bns, pos, seq_[l].l_seq, xs);
                if (mem_approx_mapq_se(opt, &r) != 60) continue;
                rb[l] = pos;
            }
            bool any = false;
            for (int l = 0; l < nseq; ++l)
                if (rb[l] >= 0 && rb[l ^ 1] >= 0) { local.pre_rb[l] = rb[l]; any = true; exact_table::counters().indexed++; }
            if (any) {
                local.pre_len = table.length;
                if (seed_reads != masked.data()) { std::copy_n(seq_, nseq, masked.begin()); seed_reads = masked.data(); }
                for (int l = 0; l < nseq; ++l)
                    if (local.pre_rb[l] >= 0) masked[l].l_seq = 0;
            }
        }
    }
    {
    thread_report::FaultScope smem_faults(thread_report::FP_BWT_SMEM);
    matchArray = mem_collect_smem(fmi, opt,
                                  seed_reads,
                                  nseq,
                                  matchArray,
                                  min_intv_ar,
                                  query_pos_ar,
                                  enc_qdb,
                                  rid,
                                  mmc,
                                  num_smem,
                                  tid, memo);
    }
    if (!matchArray) return false;

    if (num_smem >= *wsize_mem){
        fprintf(stderr, "Error [bug]: num_smem: %ld are more than allocated space %ld.\n",
                num_smem, *wsize_mem);
        exit(EXIT_FAILURE);
    }
    printf_(VER, "6. Done! mem_collect_smem, num_smem: %ld\n", num_smem);
    tprof[MEM_COLLECT][tid] += __rdtsc() - tim;

    if (memo && (memo->pending.any() || memo->audit)) {
        for (const SMEM *p = matchArray, *last = matchArray + num_smem; p < last;) {
            const SMEM *end = p + 1;
            while (end < last && end->rid == p->rid) ++end;
            if (memo->audit) record_intervals(p, end, (*memo->audit)[p->rid]);
            if (auto *entry = memo->capture(p->rid)) {
                try {
                    if (entry->fits(end - p, sizeof(SMEM)))
                        record_intervals(p, end, entry->stream);
                    else memo->complete(p->rid, false);
                } catch (const std::bad_alloc &) {
                    memo->complete(p->rid, false);
                }
            }
            p = end;
        }
    }


    /********************* Kernel 1.1: SA2REF **********************/
    printf_(VER, "6.1. Calling mem_chain..\n");
    {
    thread_report::FaultScope chain_faults(thread_report::FP_BWT_CHAIN);
    mem_chain_seeds(fmi, opt, fmi->idx->bns,
                    seq_, nseq, tid,
                    chain_ar,
                    seedBuf,
                    seedBufSize,
                    matchArray,
                    num_smem, *mmc->scratch[tid], memo);
    }
#if BWAOPT_HAVE_CROSS_WITNESS
    witness_scope.finish();
#endif

    printf_(VER, "5. Done mem_chain..\n");
    // tprof[MEM_CHAIN][tid] += __rdtsc() - tim;

    /************** Post-processing of collected smems/chains ************/
    // tim = __rdtsc();
    printf_(VER, "6.1. Calling mem_chain_flt..\n");
    for (int l=0; l<nseq; l++)
    {
        chn = &chain_ar[l];
        chn->n = mem_chain_flt(opt, chn->n, chn->a, tid);
    }
    printf_(VER, "7. Done mem_chain_flt..\n");
    // tprof[MEM_ALN_M1][tid] += __rdtsc() - tim;


    printf_(VER, "8. Calling mem_flt_chained_seeds..\n");
    for (int l=0; l<nseq; l++) {
        chn = &chain_ar[l];
        mem_flt_chained_seeds(opt, fmi->idx->bns, fmi->idx->pac, seq_, chn->n, chn->a);
    }
    printf_(VER, "8. Done mem_flt_chained_seeds..\n");
    // tprof[MEM_ALN_M2][tid] += __rdtsc() - tim;

    // Exact-table reads: one marker chain (vector capacity 0, one chain) with
    // the exact seed. The alignment stage gives them a synthetic region, or
    // seeds them again before aligning them.
    const std::vector<int64_t> &fast_rb = exact_table::local().seed_rb;
    for (int l = 0; l < nseq && (size_t)l < fast_rb.size(); l++) {
        if (fast_rb[l] < 0) continue;
        chn = &chain_ar[l];
        mem_chain_t *c = (mem_chain_t *)region_arena::resize(chn->a, sizeof(mem_chain_t), tid);
        mem_seed_t *seed = (mem_seed_t *)region_arena::zalloc(2, sizeof(mem_seed_t), tid);
        if (!c || !seed) err_fatal_simple("out of memory allocating exact-table chains");
        memset(c, 0, sizeof(*c));
        int is_rev;
        c->seqid = l; c->n = 1; c->m = 2; c->first = -1;
        c->rid = bns_pos2rid(fmi->idx->bns, bns_depos(fmi->idx->bns, fast_rb[l], &is_rev));
        c->pos = fast_rb[l];
        seed->rbeg = fast_rb[l]; seed->qbeg = 0; seed->len = seed->score = seq_[l].l_seq;
        c->seeds = seed;
        chn->a = c; chn->n = 1; chn->m = 0;
    }

    return true;
}

SeedMemo *seed_memo_create()
{
#if SA_COMPRESSION
    const char *enabled = std::getenv("BWAOPT_SEED_MEMO");
    if (!enabled || std::strcmp(enabled, "0") != 0) {
        const auto flag = [](const char *name) {
            const char *value = std::getenv(name);
            return value && std::strcmp(value, "1") == 0;
        };
        const bool verify = flag("BWAOPT_SEED_MEMO_VERIFY");
        // The fixture can reduce the capacity and force all keys to collide.
        const bool one_entry = verify && flag("BWAOPT_SEED_MEMO_TEST_ONE_ENTRY");
        const bool collide = verify && flag("BWAOPT_SEED_MEMO_TEST_COLLIDE");
        return new (std::nothrow) SeedMemo(verify, one_entry ? 1 : seed_memo::entry_count_limit,
                                           collide ? 0 : UINT64_MAX);
    }
#endif
    return nullptr;
}

void seed_memo_finish(SeedMemo *memo, int64_t reads)
{
    if (!memo) return;
    fprintf(stderr, "[SEED-MEMO] reads=%ld candidates=%lu hits=%lu entries=%zu bytes=%zu cap=%zu verified=%lu\n",
            (long)reads, (unsigned long)memo->candidates.load(), (unsigned long)memo->hits.load(),
            memo->size(), memo->bytes(), seed_memo::byte_limit, (unsigned long)memo->verified.load());
    delete memo;
}

static bool same_chains(const mem_chain_v &a, const mem_chain_v &b)
{
    if (a.n != b.n) return false;
    for (size_t i = 0; i < a.n; ++i) {
        const auto &x = a.a[i], &y = b.a[i];
        if (x.seqid != y.seqid || x.n != y.n || x.first != y.first || x.rid != y.rid ||
            x.w != y.w || x.kept != y.kept || x.is_alt != y.is_alt || x.pos != y.pos ||
            std::memcmp(&x.frac_rep, &y.frac_rep, sizeof(x.frac_rep)) != 0)
            return false;
        for (int j = 0; j < x.n; ++j) {
            const auto &p = x.seeds[j], &q = y.seeds[j];
            if (p.rbeg != q.rbeg || p.qbeg != q.qbeg || p.len != q.len || p.score != q.score ||
                p.done != q.done || p.aln != q.aln)
                return false;
        }
    }
    return true;
}

static bool same_intervals(const std::vector<SMEM> &a, const std::vector<SMEM> &b)
{
    return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(),
        [](const SMEM &x, const SMEM &y) {
            return x.rid == y.rid && x.m == y.m && x.n == y.n &&
                   x.k == y.k && x.l == y.l && x.s == y.s;
        });
}

static void release_seed_chains(mem_chain_v &chains)
{
    for (size_t i = 0; i < chains.n; ++i)
        if (chains.a[i].m > SEEDS_PER_CHAIN) free(chains.a[i].seeds);
    free(chains.a);
    kv_init(chains);
}

int mem_kernel1_core(FMI_search *fmi, const mem_opt_t *opt, bseq1_t *seq_, int nseq,
                     mem_chain_v *chain_ar, mem_seed_t *seedBuf, int64_t seedBufSize,
                     mem_cache *mmc, int tid)
{
    int64_t tot_len = 0;
    for (int l = 0; l < nseq; ++l) {
        char *seq = seq_[l].seq;
        const int len = seq_[l].l_seq;
        tot_len += len;
        for (int i = 0; i < len; ++i)
            seq[i] = seq[i] < 4 ? seq[i] : nst_nt4_table[(int)seq[i]];
    }

    SeedMemo *cache = mmc->seed_memo;
    seed_memo::Block memo;
    if (cache && nseq <= BATCH_SIZE) {
        if (cache->accepting.load(std::memory_order_relaxed)) memo.admissions = cache;
        if (cache->populated.load(std::memory_order_acquire)) {
            for (int l = 0; l < nseq; ++l) {
                if (const auto *entry = cache->find(seq_[l])) {
                    memo.replay[l] = entry;
                    memo.hits.set(l);
                    memo.last_hit = l;
                    memo.max_hit_length = std::max(memo.max_hit_length, seq_[l].l_seq);
                    memo.hit_pass1 += entry->pass1;
                }
            }
        }
    }

    std::vector<seed_memo::Stream> observed;
    const bool verify = cache && cache->verify;
    if (verify) {
        observed.resize(nseq);
        memo.audit = &observed;
    }

    const auto run = [&](mem_chain_v *chains, mem_seed_t *seeds, seed_memo::Block *block) {
        return collect_and_chain(fmi, opt, seq_, nseq, chains, seeds, seedBufSize, mmc, tid, tot_len, block);
    };
    bool success = run(chain_ar, seedBuf, memo.last_hit >= 0 || memo.admissions || verify ? &memo : nullptr);
    if (success && memo.last_hit >= 0) {
        for (int l = 0; l <= memo.last_hit; ++l) {
            if (!memo.hits[l]) continue;
            if (!memo.replay[l]->restore(chain_ar[l], l)) {
                success = false;
                break;
            }
        }
        if (!success)
            for (int l = 0; l < nseq; ++l) release_seed_chains(chain_ar[l]);
    }
    if (!success) {
        memo.discard(nseq);
        memo.admissions = nullptr;
        memo.hits.reset();
        memo.last_hit = -1;
        memo.max_hit_length = 0;
        memo.hit_pass1 = 0;
        if (verify) observed.assign(nseq, {});
        run(chain_ar, seedBuf, verify ? &memo : nullptr);
    }

    if (memo.pending.any()) {
        for (int l = 0; l < nseq; ++l) {
            if (auto *entry = memo.capture(l)) {
                bool publish = false;
                try {
                    publish = entry->save_chains(chain_ar[l]);
                } catch (const std::bad_alloc &) {
                    // The ordinary result is already available.
                }
                memo.complete(l, publish);
            }
        }
    }
    const size_t hits = memo.hits.count();
    if (hits) cache->hits.fetch_add(hits, std::memory_order_relaxed);
    if (hits || memo.candidates)
        cache->candidates.fetch_add(hits + memo.candidates, std::memory_order_relaxed);

    if (verify) {
        std::vector<mem_chain_v> expected(nseq);
        std::vector<mem_seed_t> seeds(seedBufSize);
        std::vector<seed_memo::Stream> streams(nseq);
        seed_memo::Block reference;
        reference.audit = &streams;
        run(expected.data(), seeds.data(), &reference);
        for (int l = 0; l < nseq; ++l) {
            const bool hit = l <= memo.last_hit && memo.hits[l];
            const auto &actual = hit ? memo.replay[l]->stream : observed[l];
            const bool intervals = same_intervals(actual.intervals, streams[l].intervals);
            const bool coordinates = actual.coordinates == streams[l].coordinates;
            const bool chains = same_chains(chain_ar[l], expected[l]);
            if (!intervals || !coordinates || !chains) {
                fprintf(stderr, "[SEED-MEMO] mismatch read=%s block_read=%d hit=%d intervals=%d coordinates=%d chains=%d\n",
                        seq_[l].name, l, int(hit), intervals, coordinates, chains);
                std::abort();
            }
            release_seed_chains(expected[l]);
        }
        cache->verified.fetch_add(nseq, std::memory_order_relaxed);
    }
    return 1;
}

// Whether the index must stay loaded until teardown: an exact-read table was
// requested and is not yet known to be unused (see exact_table::state).
bool exact_table_keeps_index()
{
    const char *table = getenv("BWAOPT_EXACT_TABLE");
    return table && *table && strcmp(table, "0") != 0 && exact_table::state().load() != 2;
}

// Seeds again the reads whose seeding stopped at an exact-table match (their
// chain vector is the marker: capacity 0, one chain), replacing the marker.
// Seeding is per read, so these are the chains a full seeding gives. The
// seeds live in `buffer`, which must outlive the chains.
static void exact_table_reseed(FMI_search *fmi, const mem_opt_t *opt, bseq1_t *seq_, int nseq,
                               mem_chain_v *chain_ar, mem_cache *mmc, int tid, std::vector<mem_seed_t> &buffer)
{
    std::vector<int> index;
    for (int l = 0; l < nseq; l++)
        if (chain_ar[l].m == 0 && chain_ar[l].n == 1) index.push_back(l);
    if (index.empty()) return;
    std::vector<bseq1_t> reads(index.size());
    for (size_t i = 0; i < index.size(); i++) reads[i] = seq_[index[i]];
    std::vector<mem_chain_v> chains(index.size());
    memset(chains.data(), 0, chains.size() * sizeof(mem_chain_v));
    buffer.assign(size_t(BATCH_SIZE) * AVG_SEEDS_PER_READ, mem_seed_t());
    exact_table::Local &local = exact_table::local();
    const bool was_disabled = local.disabled;
    local.disabled = true;
    mem_kernel1_core(fmi, opt, reads.data(), (int)index.size(), chains.data(), buffer.data(),
                     (int64_t)buffer.size(), mmc, tid);
    local.disabled = was_disabled;
    for (size_t i = 0; i < index.size(); i++) {
        mem_chain_v &marker = chain_ar[index[i]];
        region_arena::release(marker.a[0].seeds);
        region_arena::release(marker.a);
        chain_ar[index[i]] = chains[i];
        for (size_t j = 0; j < chains[i].n; j++) chain_ar[index[i]].a[j].seqid = index[i];
    }
}

int mem_kernel2_core(FMI_search *fmi,
                     const mem_opt_t *opt,
                     bseq1_t *seq_,
                     mem_alnreg_v *regs,
                     int nseq,
                     mem_chain_v *chain_ar,
                     mem_cache *mmc,
                     uint8_t *ref_string,
                     int tid)
try
{
    std::vector<mem_seed_t> reseed_buffer;
    int i;
    for (int l=0; l<nseq; l++)
    {
        kv_init(regs[l]);
    }
    /****************** Kernel 2: B-SWA *********************/
    uint64_t tim = __rdtsc();
    printf_(VER, "9. Calling mem_chain2aln...\n");
    exact_table::Local &fast_local = exact_table::local();
    const bool fast_was_disabled = fast_local.disabled;
    for (;;) {
        {
        thread_report::FaultScope bsw_faults(thread_report::FP_ALN_BSW);
        mem_chain2aln_across_reads_V2(opt,
                                      fmi->idx->bns,
                                      fmi->idx->pac,
                                      seq_,
                                      nseq,
                                      chain_ar,
                                      regs,
                                      mmc,
                                      ref_string,
                                      tid);
        }
        if (!fast_local.uncertified) break;
        // A regrouped lane failed the certificate: align the block again with
        // every read extended in the stock schedule.
        exact_table::counters().rerun++;
        // The region arrays point into this thread's region scratch, which the
        // next extension reserves and zeroes again; they are not freed here.
        for (int l = 0; l < nseq; l++) kv_init(regs[l]);
        exact_table_reseed(fmi, opt, seq_, nseq, chain_ar, mmc, tid, reseed_buffer);
        fast_local.disabled = true;
        fast_local.force_stock = true;   // and with the stock extension schedule
        bsw_path_cnt[BSWP_TABLE_FREE]++;
    }
    fast_local.disabled = fast_was_disabled;
    fast_local.force_stock = false;
    const std::vector<char> fast_reads = fast_local.fast;

    printf_(VER, "9. Done mem_chain2aln...\n\n");
    tprof[MEM_ALN2][tid] += __rdtsc() - tim;

    // tim = __rdtsc();
    long fast_count = 0;
    for (int l=0; l<nseq; l++) {
        mem_chain_v *chain = &chain_ar[l];
        if (fast_reads[l]) {
            // The SAM stage decides whether the pair keeps its synthetic regions.
            ++fast_count;
            if (!exact_table::store().insert(&regs[l])) {
                fprintf(stderr, "[exact-table] duplicate read key\n");
                exit(EXIT_FAILURE);
            }
        }
        for (int i = 0; i < chain->n; ++i)
        {
            mem_chain_t chn = chain->a[i];
            if (chn.m > SEEDS_PER_CHAIN)
            {
                tprof[PE11][tid] ++;
                region_arena::release(chn.seeds);
            }
            tprof[PE12][tid]++;
        }
        region_arena::release(chain_ar[l].a);
    }
    if (fast_count) exact_table::counters().fast.fetch_add(fast_count, std::memory_order_relaxed);

    int m = 0;
    for (int l=0; l<nseq; l++)
    {
        mem_alnreg_t *a = regs[l].a;
        int n = regs[l].n;
        for (i = 0, m = 0; i < n; ++i) // exclude identical hits
            if (a[i].qe > a[i].qb) {
                if (m != i) a[m++] = a[i];
                else ++m;
            }
        regs[l].n = m;
    }

    for (int l=0; l<nseq; l++) {
        regs[l].n = mem_sort_dedup_patch(opt, fmi->idx->bns,
                                         fmi->idx->pac,
                                         (uint8_t*) seq_[l].seq,
                                         regs[l].n, regs[l].a);
    }

    for (int l=0; l<nseq; l++)
    {
        for (i = 0; i < regs[l].n; ++i)
        {
            mem_alnreg_t *p = &regs[l].a[i];
            if (p->rid >= 0 && fmi->idx->bns->anns[p->rid].is_alt)
                p->is_alt = 1;
        }
    }

    // The region arrays point into this thread's region scratch (one entry
    // per seed). Move the entries left after dedup into arrays of their own,
    // which live until the batch's SAM stage. Entries [0, n) are unchanged;
    // later stages only append (kv_push) or free.
    for (int l = 0; l < nseq; l++) {
        mem_alnreg_v *r = &regs[l];
        const size_t keep = r->n > 0 ? r->n : 1;
        auto *own = (mem_alnreg_t *) region_arena::alloc(keep * sizeof(mem_alnreg_t), tid);
        if (!own) err_fatal_simple("out of memory allocating alignment regions");
        const size_t copied = r->m < keep ? r->m : keep;
        if (copied) memcpy(own, r->a, copied * sizeof(mem_alnreg_t));
        if (copied < keep) memset(own + copied, 0, (keep - copied) * sizeof(mem_alnreg_t));
        r->a = own;
        r->m = keep;
    }
    // tprof[POST_SWA][tid] += __rdtsc() - tim;

    return 1;
}

catch (const std::bad_alloc &)
{
    err_fatal_simple("out of memory allocating alignment worker scratch");
}

static void worker_aln(void *data, int seq_id, int batch_size, int tid)
{
    worker_t *w = (worker_t*) data;

    printf_(VER, "11. Calling mem_kernel2_core..\n");
    mem_kernel2_core(w->fmi, w->opt,
                     w->seqs + seq_id,
                     w->regs + seq_id,
                     batch_size,
                     w->chain_ar + seq_id,
                     &w->mmc,
                     w->ref_string,
                     tid);
    printf_(VER, "11. Done mem_kernel2_core....\n");

}

/* Kernel, called by threads */
static inline void seed_block(worker_t *w, bseq1_t *seqs, int seq_id, int batch_size, int tid)
{
    printf_(VER, "4. Calling mem_kernel1_core..%d %d\n", seq_id, tid);
    int64_t seedBufSz = w->seedBufSize;

    int memSize = w->nreads;
    if (batch_size < BATCH_SIZE) {
        seedBufSz = int64_t(memSize - seq_id) * AVG_SEEDS_PER_READ;
        // fprintf(stderr, "[%0.4d] Info: adjusted seedBufSz %d\n", tid, seedBufSz);
    }

    mem_kernel1_core(w->fmi, w->opt,
                     seqs,
                     batch_size,
                     w->chain_ar + seq_id,
                     w->seedBuf + int64_t(seq_id) * AVG_SEEDS_PER_READ,
                     seedBufSz,
                     &(w->mmc),
                     tid);
    printf_(VER, "4. Done mem_kernel1_core....\n");
}

static void worker_bwt(void *data, int seq_id, int batch_size, int tid)
{
    auto *w = static_cast<worker_t *>(data);
    seed_block(w, w->seqs + seq_id, seq_id, batch_size, tid);
}

namespace {
struct SeedRange {
    worker_t *worker;
    bseq1_t *seqs;
    int begin;
};

void seed_range(void *data, int start, int count, int tid)
{
    auto &r = *static_cast<SeedRange *>(data);
    seed_block(r.worker, r.seqs + start, r.begin + start, count, tid);
}

void aln_range(void *data, int start, int count, int tid)
{
    auto &r = *static_cast<SeedRange *>(data);
    worker_aln(r.worker, r.begin + start, count, tid);
}
}

void first_bwt::seed_prefix(worker_t &w, const mem_opt_t *opt, int64_t processed,
                            bseq1_t *descriptors, int begin, int count, Progress &progress)
{
    assert(begin == progress.reads && count > 0 && count % BATCH_SIZE == 0 &&
           begin <= w.nreads && count <= w.nreads - begin);
    w.opt = opt;
    w.n_processed = processed;
    SeedRange range{&w, descriptors, begin};
    const uint64_t start = __rdtsc();
    const bool full = launch(w.nthreads, seed_range, &range, count, nullptr, nullptr);
    progress.early_ticks += __rdtsc() - start;
    progress.reads += count;
    progress.bwt_full &= full;
}

void first_bwt::align_before_growth(worker_t &w, bseq1_t *seqs, Progress &progress)
{
    assert(progress.reads > 0 && progress.reads <= w.nreads && !progress.prefix_aln);
    w.seqs = seqs;
    const uint64_t start = __rdtsc();
    progress.aln_full = launch(w.nthreads, worker_aln, &w, progress.reads, nullptr, nullptr);
    progress.early_ticks += __rdtsc() - start;
    progress.prefix_aln = true;
}

int64_t sort_classify(mem_cache *mmc, int64_t pcnt, int tid)
{

    SeqPair *seqPairArray = mmc->seqPairArrayLeft128[tid];
    // SeqPair *seqPairArrayAux = mmc->seqPairArrayAux[tid];
    SeqPair *seqPairArrayAux = mmc->seqPairArrayRight128[tid];

    int64_t pos8 = 0, pos16 = 0;
    for (int i=0; i<pcnt; i++)
    {
        SeqPair *s = seqPairArray + i;
        int xtra = s->h0;
        int size = (xtra & KSW_XBYTE)? 1 : 2;
        if (size == 1) // 8
        {
            seqPairArray[pos8++] = seqPairArray[i];
        } else { // 16
            seqPairArrayAux[pos16++] = seqPairArray[i];
        }
    }
    assert(pos8 + pos16 == pcnt);

    for (int i=pos8; i<pcnt; i++) {
        seqPairArray[i] = seqPairArrayAux[i-pos8];
    }

    return pos8;
}

#ifdef BWAOPT_BAM_SORT
struct BamWorkerBlock {
    kstring_t buffer{};
    size_t records = 0;
    bool active = false;

    ~BamWorkerBlock() { free(buffer.s); }
};
static thread_local BamWorkerBlock bam_worker_block;
#endif

/* SAM stage of one block: reads seqs[0, batch_size) with regions regs[0, batch_size),
 * whose first read has index `start` in its mem_process_seqs call. Read and pair
 * ids come from n_processed and `start` exactly as in stock worker_sam. */
int mem_pair(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, const mem_pestat_t pes[4],
             bseq1_t s[2], mem_alnreg_v a[2], int id, int *sub, int *n_sub, int z[2], int n_pri[2]);

// Pairs whose reads both got a synthetic exact-table region keep them only if
// stock's own decisions on the real region lists are fixed by the primaries:
// a single open orientation (so no rescue job is created, the primaries
// already pair consistently) and stock's mem_pair on the primaries returning a
// proper pair above the unpaired score (every other pair scores at most
// XS + 151 < that). Otherwise both reads are aligned now; every extension lane
// of a table read passed the certificate, so its regions do not depend on
// this smaller batch.
static void exact_table_resolve(const mem_opt_t *opt, FMI_search *fmi, const mem_pestat_t *pes,
                                int64_t n_processed, bseq1_t *seqs, mem_alnreg_v *regs,
                                int start, int end, mem_cache *mmc, int tid)
{
    const bntseq_t *bns = fmi->idx->bns;
    if (!exact_table::get(bns, fmi->idx->pac).bytes) return;
    exact_table::Store &store = exact_table::store();
    int open = 0;
    for (int r = 0; r < 4; ++r) open += !pes[r].failed;
    int pos = start >> 1;
    long kept = 0;
    for (int i = 0; i < end; i += 2, ++pos) {
        if (!store.erase(&regs[i])) continue;
        if (!store.erase(&regs[i + 1])) {
            fprintf(stderr, "[exact-table] unpaired fast read\n");
            exit(EXIT_FAILURE);
        }
        // Test hook: realign every fast pair (exercises the fallback).
        static const bool realign_test = [] {
            const char *e = getenv("BWAOPT_EXACT_TABLE_REALIGN_TEST");
            return e && strcmp(e, "1") == 0;
        }();
        bool keep = false;
        if (!realign_test && open == 1 && regs[i].n == 1 && regs[i + 1].n == 1) {
            mem_alnreg_v a[2] = {regs[i], regs[i + 1]};
            int sub = 0, n_sub = 0, z[2] = {0, 0}, n_pri[2] = {1, 1};
            const int o = mem_pair(opt, bns, fmi->idx->pac, pes, &seqs[i], a, (n_processed >> 1) + pos,
                                   &sub, &n_sub, z, n_pri);
            keep = o > a[0].a[0].score + a[1].a[0].score - opt->pen_unpaired;
        }
        if (keep) {
            ++kept;
            continue;
        }
        exact_table::counters().fallback++;
        exact_table::Local &local = exact_table::local();
        const bool was_disabled = local.disabled;
        local.disabled = true;
        region_arena::release(regs[i].a);
        region_arena::release(regs[i + 1].a);
        mem_chain_v chains[2];
        memset(chains, 0, sizeof(chains));
        std::vector<mem_seed_t> seeds(size_t(BATCH_SIZE) * AVG_SEEDS_PER_READ);
        mem_kernel1_core(fmi, opt, &seqs[i], 2, chains, seeds.data(), (int64_t)seeds.size(), mmc, tid);
        mem_kernel2_core(fmi, opt, &seqs[i], &regs[i], 2, chains, mmc, nullptr, tid);
        local.disabled = was_disabled;
    }
    if (kept) exact_table::counters().kept.fetch_add(kept, std::memory_order_relaxed);
}

// Per-thread mate-SW result array of the SAM stage, grown as needed and kept
// for the life of the thread instead of being allocated for every block (the
// block's results are written by mem_sam_pe_batch before they are read).
static kswr_t *mate_sw_results(int64_t count)
{
    struct Results {
        kswr_t *a = nullptr;
        int64_t capacity = 0;
        ~Results() { _mm_free(a); }
    };
    static thread_local Results r;
    if (count > r.capacity) {
        int64_t capacity = r.capacity ? r.capacity : 4096;
        while (capacity < count) capacity *= 2;
        kswr_t *grown = (kswr_t *) _mm_malloc(capacity * sizeof(kswr_t), 64);
        if (!grown) err_fatal_simple("out of memory allocating mate-SW results");
        _mm_free(r.a);
        r.a = grown;
        r.capacity = capacity;
    }
    return r.a;
}

// Exact-read table builder (exact_table_builder.h): the table byte of a
// single-end read from its regions after mem_mark_primary_se, which equals
// exact_table_build::read_byte on the records mem_reg2sam writes for them.
// Without -a, mem_reg2sam writes one record for each region with score >= T
// that is not secondary: with none the read is unmapped, and a second one is
// supplementary, so the byte is 255. A single record is mem_reg2aln of its
// region; mem_aln2sam sets FLAG 0x4 for rid < 0 and 0x10 for is_rev, writes
// POS as pos + 1, the CIGAR LENGTH M only for one M operation of that length,
// NM with a CIGAR, AS for score >= 0, XS for sub >= 0, and an XA tag when
// mem_gen_alt gives the record one: when 1 to max_XA_hits regions
// (max_XA_hits_alt if one of them is ALT) have it as their secondary_all within
// XA_drop_ratio of its score. With -a, or BWAOPT_EXACT_TABLE_BUILD_VERIFY=1
// (both, compared), the records are written and read.
static uint8_t exact_table_byte(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, bseq1_t *s,
                                mem_alnreg_v *a, uint64_t id, const exact_table_build::TableRead &read)
{
    static const bool verify = [] {
        const char *e = getenv("BWAOPT_EXACT_TABLE_BUILD_VERIFY");
        return e && strcmp(e, "1") == 0;
    }();
    int text = -1;
    if (verify || (opt->flag & MEM_F_ALL)) {
        mem_reg2sam(opt, bns, pac, s, a, 0, 0);
        text = exact_table_build::read_byte(s->sam ? s->sam : "", id, read);
        free(s->sam);
        s->sam = nullptr;
        if (opt->flag & MEM_F_ALL) return uint8_t(text);
    }
    int record = -1, records = 0;
    for (int k = 0; k < (int)a->n; ++k) {
        const mem_alnreg_t *p = &a->a[k];
        if (p->score < opt->T || p->secondary >= 0) continue;
        if (records++ == 0) record = k;
    }
    uint8_t byte = exact_table_build::absent;
    if (records == 1) {
        // get_pri_idx() of mem_gen_alt, which takes XA_drop_ratio as a double.
        const double XA_drop_ratio = opt->XA_drop_ratio;
        int cnt = 0;
        bool has_alt = false;
        for (int i = 0; i < (int)a->n; ++i) {
            const int k = a->a[i].secondary_all;
            if (k == record && a->a[i].score >= a->a[k].score * XA_drop_ratio) {
                ++cnt;
                if (a->a[i].is_alt) has_alt = true;
            }
        }
        const bool xa = cnt > 0 && cnt <= opt->max_XA_hits_alt && (has_alt || cnt <= opt->max_XA_hits);
        mem_aln_t q = mem_reg2aln(opt, bns, pac, s->l_seq, s->seq, &a->a[record]);
        if (q.rid >= 0 && read.contig == bns->anns[q.rid].name && q.pos >= 0 && uint64_t(q.pos) == read.pos &&
            bool(q.is_rev) == read.rev && q.n_cigar == 1 && (q.cigar[0] & 0xf) == 0 &&
            (q.cigar[0] >> 4) == read.length && q.NM == 0 && q.score >= 0 && size_t(q.score) == read.length &&
            q.mapq == 60 && q.sub >= 0 && uint64_t(q.sub) <= exact_table_build::maximum_runner_up && !xa)
            byte = uint8_t(q.sub);
        free(q.cigar);
    }
    if (verify && byte != text) {
        fprintf(stderr, "[exact-table] builder: read %s: byte %d from its regions, %d from its SAM records\n",
                s->name, byte, text);
        exit(EXIT_FAILURE);
    }
    return byte;
}

void mem_sam_block(const mem_opt_t *opt, FMI_search *fmi, const mem_pestat_t *pes,
                   int64_t n_processed, bseq1_t *seqs, mem_alnreg_v *regs,
                   int start, int batch_size, mem_cache *mmc, int tid)
{

#ifdef BWAOPT_BAM_SORT
    BamSorter *sorter = opt->bam_sorter;
    BamWorkerBlock *block = nullptr;
    if (sorter && sorter->collects_blocks()) {
        block = &bam_worker_block;
        block->buffer.l = 0;
        block->records = 0;
        block->active = true;
    }
#endif

    if (opt->flag & MEM_F_PE)
    {
        int64_t pcnt = 0;
        const int end = batch_size;
        int pos = start >> 1;
        exact_table_resolve(opt, fmi, pes, n_processed, seqs, regs, start, end, mmc, tid);

#if (((!__AVX512BW__) && (!__AVX2__)) || ((!__AVX512BW__) && (__AVX2__)))
        for (int i=0; i< end; i+=2)
        {
            // orig mem_sam_pe() function
            mem_sam_pe(opt, fmi->idx->bns,
                       fmi->idx->pac, pes,
                       (n_processed >> 1) + pos++,   // check!
                       &seqs[i],
                       &regs[i], tid);

            region_arena::release(regs[i].a);
            region_arena::release(regs[i+1].a);
        }
#else   // re-structured
        // pre-processing
        // uint64_t tim = __rdtsc();
        int32_t maxRefLen = 0, maxQerLen = 0;
        int32_t gcnt = 0;
        long sam_faults = thread_report::fault_begin();
        for (int i=0; i< end; i+=2)
        {
            mem_sam_pe_batch_pre(opt, fmi->idx->bns,
                                 fmi->idx->pac, pes,
                                 (n_processed >> 1) + pos++,   // check!
                                 &seqs[i],
                                 &regs[i],
                                 mmc,
                                 pcnt, gcnt,
                                 maxRefLen,
                                 maxQerLen,
                                 tid);
        }

        // tprof[SAM1][tid] += __rdtsc() - tim;
        int64_t pcnt8 = sort_classify(mmc, pcnt, tid);
        sam_faults = thread_report::fault_end(thread_report::FP_SAM_PRE, sam_faults);

        kswr_t *aln = mate_sw_results(pcnt + SIMD_WIDTH8);

        // processing
        mem_sam_pe_batch(opt, mmc, pcnt, pcnt8, aln, maxRefLen, maxQerLen, tid);
        sam_faults = thread_report::fault_end(thread_report::FP_SAM_KSW, sam_faults);

        // post-processing
        // tim = __rdtsc();
        gcnt = 0;
        pos = start >> 1;
        kswr_t *myaln = aln;
        for (int i=0; i< end; i+=2)
        {
            mem_sam_pe_batch_post(opt, fmi->idx->bns,
                                  fmi->idx->pac, pes,
                                  (n_processed >> 1) + pos++,   // check!
                                  &seqs[i],
                                  &regs[i],
                                  &myaln,
                                  mmc,
                                  gcnt,
                                  tid);

            region_arena::release(regs[i].a);
            region_arena::release(regs[i+1].a);
        }
        //tprof[SAM3][tid] += __rdtsc() - tim;
        thread_report::fault_end(thread_report::FP_SAM_POST, sam_faults);
#endif
    }
    else if (exact_table_build::builder().active())
    {
        // Exact-read table builder: each read's table byte replaces its SAM records.
        exact_table_build::builder().record_block(seqs, batch_size,
            [&](int i, uint64_t id, const exact_table_build::TableRead &read) {
                mem_mark_primary_se(opt, regs[i].n, regs[i].a, n_processed + start + i);
#if V17
                if (opt->flag & MEM_F_PRIMARY5) mem_reorder_primary5(opt->T, &regs[i]);
#endif
                const uint8_t byte = exact_table_byte(opt, fmi->idx->bns, fmi->idx->pac, &seqs[i], &regs[i], id, read);
                free(regs[i].a);
                return byte;
            });
    }
    else
    {
        for (int i=0; i<batch_size; i++)
        {
            mem_mark_primary_se(opt, regs[i].n,
                                regs[i].a,
                                n_processed + start + i);
#if V17  // Feature from v0.7.17 of orig. bwa-mem
            if (opt->flag & MEM_F_PRIMARY5) mem_reorder_primary5(opt->T, &regs[i]);
#endif
            mem_reg2sam(opt, fmi->idx->bns, fmi->idx->pac, &seqs[i],
                        &regs[i], 0, 0);
            free(regs[i].a);
        }
    }
#ifdef BWAOPT_BAM_SORT
    if (block) {
        block->active = false;
        if (block->records) {
            seqs[0].sam = sorter->append_block(tid, block->buffer.s,
                                                     block->buffer.l - sizeof(size_t), block->records);
            if (seqs[0].sam == block->buffer.s) block->buffer = {};
        }
    }
#endif
}

static void worker_sam(void *data, int seqid, int batch_size, int tid)
{
    worker_t *w = (worker_t*) data;
    mem_sam_block(w->opt, w->fmi, w->pes, w->n_processed, w->seqs + seqid, w->regs + seqid,
                  seqid, batch_size, &w->mmc, tid);
}

/* BWT stage of one block for the persistent pool: the kernel worker_bwt runs,
 * with this block's chain array and seed buffer. */
void mem_bwt_block(const mem_opt_t *opt, FMI_search *fmi, mem_cache *mmc, int64_t n_processed,
                   bseq1_t *seqs, int nseq, mem_chain_v *chain_ar, mem_seed_t *seed_buf,
                   int64_t seed_buf_size, int tid)
{
    (void)n_processed;
    mem_kernel1_core(fmi, opt, seqs, nseq, chain_ar, seed_buf, seed_buf_size, mmc, tid);
}

/* ALN stage of one block for the persistent pool: the kernel worker_aln runs.
 * `start` is the index of seqs[0] in its batch (diagnostics only). */
void mem_aln_block(const mem_opt_t *opt, FMI_search *fmi, uint8_t *ref_string, mem_cache *mmc,
                   int64_t n_processed, int start, bseq1_t *seqs, mem_alnreg_v *regs, int nseq,
                   mem_chain_v *chain_ar, int tid)
{
    (void)n_processed; (void)start;
    mem_kernel2_core(fmi, opt, seqs, regs, nseq, chain_ar, mmc, ref_string, tid);
}

/* Error runs. The only fatal error that input data can reach in the compute
 * stages is "paired reads have different names" (err_fatal, in the SAM stage of
 * a paired batch). With several threads, which SAM block reaches a mismatched
 * pair first depends on the schedule, and so would the names in the message.
 * Returns the number of reads whose SAM blocks run before that error can fire:
 * n, or the end of the BATCH_SIZE block that holds the first pair, in batch
 * order, with different names. Running SAM only on that prefix makes the
 * message name the first mismatched pair, as stock does with one thread. */
int mem_sam_block_limit(const mem_opt_t *opt, const bseq1_t *seqs, int n)
{
    if (!(opt->flag & MEM_F_PE)) return n;
    for (int i = 0; i + 1 < n; i += 2)
        if (strcmp(seqs[i].name, seqs[i + 1].name) != 0) {
            const int limit = (i / BATCH_SIZE + 1) * BATCH_SIZE;
            return limit < n ? limit : n;
        }
    return n;
}

void mem_process_seqs(mem_opt_t *opt,
                      int64_t n_processed,
                      int n,
                      bseq1_t *seqs,
                      const mem_pestat_t *pes0,
                      worker_t &w, teardown::ExpandedReference *final_reference_owner
                      , first_bwt::Progress *prefix
                      )
{
    mem_pestat_t pes[4];
    double ctime, rtime;

    ctime = cputime(); rtime = realtime();
    w.opt = opt;
    w.seqs = seqs; w.n_processed = n_processed;
    w.pes = &pes[0];

    //int n_ = (opt->flag & MEM_F_PE) ? n : n;   // this requires n%2==0
    int n_ = n;

    uint64_t tim = __rdtsc();
    fprintf(stderr, "[0000] 1. Calling kt_for - worker_bwt\n");

    const int seeded = prefix ? prefix->reads : 0;
    assert(seeded >= 0 && seeded <= n_ && seeded % BATCH_SIZE == 0);
    bool bwt_full = !prefix || prefix->bwt_full;
    if (seeded) {
        if (seeded < n_) {
            SeedRange range{&w, seqs + seeded, seeded};
            bwt_full &= first_bwt::launch(w.nthreads, seed_range, &range, n_ - seeded, nullptr, nullptr);
        }
    } else {
        bwt_full = kt_for(worker_bwt, &w, n_, nullptr, nullptr);
    }

    fprintf(stderr, "[0000] 2. Calling kt_for - worker_aln\n");

    // The joined BWT pool ended checkpoint reads. ALN still needs BNS/PAC.
    const bool allow_release = final_reference_owner && bwt_full
        && seeded < n_ && (!prefix || prefix->aln_full)
        ;
    auto free_checkpoints = [](void *arg) {
        static_cast<FMI_search *>(arg)->release_checkpoints(true);
    };
    const int aligned = prefix && prefix->prefix_aln ? seeded : 0;
    bool aln_full = !prefix || prefix->aln_full;
    auto checkpoint_action = allow_release ? +free_checkpoints : nullptr;
    if (aligned) {
        if (aligned < n_) {
            SeedRange range{&w, seqs + aligned, aligned};
            aln_full &= first_bwt::launch(w.nthreads, aln_range, &range, n_ - aligned,
                                         checkpoint_action, w.fmi);
        }
    } else {
        aln_full = kt_for(worker_aln, &w, n_, checkpoint_action, w.fmi);
    }
    tprof[WORKER10][0] += __rdtsc() - tim;
    if (prefix) tprof[WORKER10][0] += prefix->early_ticks;


    // PAIRED_END
    if (opt->flag & MEM_F_PE) { // infer insert sizes if not provided
        if (pes0)
            memcpy_bwamem(pes, 4 * sizeof(mem_pestat_t), pes0, 4 * sizeof(mem_pestat_t), __FILE__, __LINE__); // if pes0 != NULL, set the insert-size
                                                         // distribution as pes0
        else {
            fprintf(stderr, "[0000] Inferring insert size distribution of PE reads from data, "
                    "l_pac: %ld, n: %d\n", w.fmi->idx->bns->l_pac, n);
            mem_pestat(opt, w.fmi->idx->bns->l_pac, n, w.regs, pes); // otherwise, infer the insert size
                                                         // distribution from data
        }
    }

    // Output gate (see mem_out_batch_written): the SAM stage of this batch
    // starts once every older batch is in stdio.
    mem_out_wait(w.rb);
    // Deterministic fatal message: SAM runs on the prefix that ends with the
    // block holding the first mismatched pair; that block exits.
    const int sam_n = mem_sam_block_limit(opt, seqs, n_);
    tim = __rdtsc();
    fprintf(stderr, "[0000] 3. Calling kt_for - worker_sam\n");
#ifdef BWAOPT_BAM_SORT
    if (opt->bam_sorter) opt->bam_sorter->begin_batch();
#endif

    struct ReferenceRelease {
        teardown::ExpandedReference *owner;
        uint8_t **worker_alias;
    } reference{final_reference_owner, &w.ref_string};
    auto free_reference = [](void *arg) {
        auto &slots = *static_cast<ReferenceRelease *>(arg);
        assert(slots.owner->view() && slots.owner->view() == *slots.worker_alias);
        *slots.worker_alias = nullptr;
        slots.owner->release();
    };
    // The preceding ALN join ended expanded-reference reads. An incomplete
    // launch leaves this allocation on the ordinary cleanup path.
    // The exact-read table path seeds reads again in the SAM stage (exact_table_resolve), and seeding may
    // read the expanded reference through the cross-witness binding, so it stays while a table may be in use,
    // as the checkpoints do (FMI_search::release_checkpoints).
    auto reference_action = allow_release && aln_full && final_reference_owner->view() &&
        !exact_table_keeps_index() ? +free_reference : nullptr;
    kt_for(worker_sam, &w, sam_n, reference_action, &reference);
    // Reached only if the block with the mismatched pair did not exit.
    for (int st = sam_n; st < n_; st += BATCH_SIZE)
        worker_sam(&w, st, n_ - st < BATCH_SIZE ? n_ - st : BATCH_SIZE, 0);
#ifdef BWAOPT_BAM_SORT
    if (opt->bam_sorter && opt->bam_sorter->collects_blocks())
        opt->bam_sorter->finish_batch(seqs, n_, BATCH_SIZE);
#endif
    tprof[WORKER20][0] += __rdtsc() - tim;

    fprintf(stderr, "\t[0000][ M::%s] Processed %d reads in %.3f "
            "CPU sec, %.3f real sec\n",
            __func__, n, cputime() - ctime, realtime() - rtime);

}

void mem_process_seqs(mem_opt_t *opt, int64_t n_processed, int n, bseq1_t *seqs,
                      const mem_pestat_t *pes0, worker_t &w, teardown::ExpandedReference *final_reference_owner)
{
    mem_process_seqs(opt, n_processed, n, seqs, pes0, w, final_reference_owner, nullptr);
}

void mem_process_seqs(mem_opt_t *opt, int64_t n_processed,
                      int n, bseq1_t *seqs, const mem_pestat_t *pes0,
                      worker_t &w)
{
    mem_process_seqs(opt, n_processed, n, seqs, pes0, w, nullptr);
}

static void mem_mark_primary_se_core(const mem_opt_t *opt, int n, mem_alnreg_t *a, int_v *z)
{ // similar to the loop in mem_chain_flt()
    int i, k, tmp;
    tmp = opt->a + opt->b;
    tmp = opt->o_del + opt->e_del > tmp? opt->o_del + opt->e_del : tmp;
    tmp = opt->o_ins + opt->e_ins > tmp? opt->o_ins + opt->e_ins : tmp;
    z->n = 0;
    kv_push(int, *z, 0);
    for (i = 1; i < n; ++i) {
        for (k = 0; k < z->n; ++k) {
            int j = z->a[k];
            int b_max = a[j].qb > a[i].qb? a[j].qb : a[i].qb;
            int e_min = a[j].qe < a[i].qe? a[j].qe : a[i].qe;
            if (e_min > b_max) { // have overlap
                int min_l = a[i].qe - a[i].qb < a[j].qe - a[j].qb? a[i].qe - a[i].qb : a[j].qe - a[j].qb;
                if (e_min - b_max >= min_l * opt->mask_level) { // significant overlap
                    if (a[j].sub == 0) a[j].sub = a[i].score;
                    if (a[j].score - a[i].score <= tmp && (a[j].is_alt || !a[i].is_alt))
                        ++a[j].sub_n;
                    break;
                }
            }
        }
        if (k == z->n) kv_push(int, *z, i);
        else a[i].secondary = z->a[k];
    }
}

// Same permutation as ks_introsort(mem_ars_hash) (which == 0) or
// ks_introsort(mem_ars_hash2) (which == 1), via proxy keys.
static void mem_sort_ars_hash(int n, mem_alnreg_t *a, int which)
{
    if (n <= 1) return;
    ars_scratch &S = ars_tls();
    if ((int)S.kh.size() < n) S.kh.resize(n);
    if ((int)S.tmp.size() < n) S.tmp.resize(n);
    ars_hash_key *k = S.kh.data();
    int i;
    for (i = 0; i < n; ++i)
        k[i].hash = a[i].hash, k[i].score = a[i].score, k[i].is_alt = a[i].is_alt, k[i].idx = i;
    if (which == 0)
        ksx::introsort((size_t)n, k, [](const ars_hash_key &x, const ars_hash_key &y) { return alnreg_hlt(x, y); });
    else
        ksx::introsort((size_t)n, k, [](const ars_hash_key &x, const ars_hash_key &y) { return alnreg_hlt2(x, y); });
    mem_alnreg_t *tmp = S.tmp.data();
    for (i = 0; i < n; ++i) tmp[i] = a[k[i].idx];
    memcpy(a, tmp, (size_t)n * sizeof(mem_alnreg_t));
}

#include "sort_paths.h"

int mem_mark_primary_se(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id)
{
    int i, n_pri;
    int_v z = {0,0,0};
    if (n == 0) return 0;

    for (i = n_pri = 0; i < n; ++i)
    {
        a[i].sub = a[i].alt_sc = 0, a[i].secondary = a[i].secondary_all = -1, a[i].hash = hash_64(id+i);
        if (!a[i].is_alt) ++n_pri;
    }
    if (!mem_sort_primary_runs(n, a)) mem_sort_ars_hash(n, a, 0);
    mem_mark_primary_se_core(opt, n, a, &z);
    for (i = 0; i < n; ++i)
    {
        mem_alnreg_t *p = &a[i];
        p->secondary_all = i; // keep the rank in the first round
        if (!p->is_alt && p->secondary >= 0 && a[p->secondary].is_alt)
            p->alt_sc = a[p->secondary].score;
    }
    if (n_pri >= 0 && n_pri < n)
    {
        kv_resize(int, z, n);
        if (n_pri > 0) mem_sort_ars_hash(n, a, 1);
        for (i = 0; i < n; ++i) z.a[a[i].secondary_all] = i;
        for (i = 0; i < n; ++i)
        {
            if (a[i].secondary >= 0)
            {
                a[i].secondary_all = z.a[a[i].secondary];
                if (a[i].is_alt) a[i].secondary = INT_MAX;
            } else a[i].secondary_all = -1;
        }
        if (n_pri > 0) { // mark primary for hits to the primary assembly only
            for (i = 0; i < n_pri; ++i) a[i].sub = 0, a[i].secondary = -1;
            mem_mark_primary_se_core(opt, n_pri, a, &z);
        }
    }
    else {
        for (i = 0; i < n; ++i)
            a[i].secondary_all = a[i].secondary;
    }
    free(z.a);
    return n_pri;
}

/************************
 * Integrated interface *
 ************************/

int mem_approx_mapq_se(const mem_opt_t *opt, const mem_alnreg_t *a)
{
    int mapq, l, sub = a->sub? a->sub : opt->min_seed_len * opt->a;
    double identity;
    sub = a->csub > sub? a->csub : sub;
    if (sub >= a->score) return 0;
    l = a->qe - a->qb > a->re - a->rb? a->qe - a->qb : a->re - a->rb;
    identity = 1. - (double)(l * opt->a - a->score) / (opt->a + opt->b) / l;
    if (a->score == 0) {
        mapq = 0;
    } else if (opt->mapQ_coef_len > 0) {
        double tmp;
        tmp = l < opt->mapQ_coef_len? 1. : opt->mapQ_coef_fac / log(l);
        tmp *= identity * identity;
        mapq = (int)(6.02 * (a->score - sub) / opt->a * tmp * tmp + .499);
    } else {
        mapq = (int)(MEM_MAPQ_COEF * (1. - (double)sub / a->score) * log(a->seedcov) + .499);
        mapq = identity < 0.95? (int)(mapq * identity * identity + .499) : mapq;
    }
    if (a->sub_n > 0) mapq -= (int)(4.343 * log(a->sub_n+1) + .499);
    if (mapq > 60) mapq = 60;
    if (mapq < 0) mapq = 0;
    mapq = (int)(mapq * (1. - a->frac_rep) + .499);
    return mapq;
}

void mem_reorder_primary5(int T, mem_alnreg_v *a)
{
    int k, n_pri = 0, left_st = INT_MAX, left_k = -1;
    mem_alnreg_t t;
    for (k = 0; k < a->n; ++k)
        if (a->a[k].secondary < 0 && !a->a[k].is_alt && a->a[k].score >= T) ++n_pri;
    if (n_pri <= 1) return; // only one alignment
    for (k = 0; k < a->n; ++k) {
        mem_alnreg_t *p = &a->a[k];
        if (p->secondary >= 0 || p->is_alt || p->score < T) continue;
        if (p->qb < left_st) left_st = p->qb, left_k = k;
    }
    assert(a->a[0].secondary < 0);
    if (left_k == 0) return; // no need to reorder
    t = a->a[0], a->a[0] = a->a[left_k], a->a[left_k] = t;
    for (k = 1; k < a->n; ++k) { // update secondary and secondary_all
        mem_alnreg_t *p = &a->a[k];
        if (p->secondary == 0) p->secondary = left_k;
        else if (p->secondary == left_k) p->secondary = 0;
        if (p->secondary_all == 0) p->secondary_all = left_k;
        else if (p->secondary_all == left_k) p->secondary_all = 0;
    }
}

// TODO (future plan): group hits into a uint64_t[] array. This will be cleaner and more flexible
void mem_reg2sam(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                 bseq1_t *s, mem_alnreg_v *a, int extra_flag, const mem_aln_t *m)
{
    kstring_t str;
    kvec_t(mem_aln_t) aa;
    int k, l;
    char **XA = 0;

    if (!(opt->flag & MEM_F_ALL))
        XA = mem_gen_alt(opt, bns, pac, a, s->l_seq, s->seq);

    kv_init(aa);
    str.l = str.m = 0; str.s = 0;
    for (k = l = 0; k < a->n; ++k)
    {
        mem_alnreg_t *p = &a->a[k];
        mem_aln_t *q;
        if (p->score < opt->T) continue;
        //fprintf(stderr, "%d %d %d %d\n", p->secondary, p->is_alt, opt->flag&MEM_F_ALL,
        //      (p->secondary >= 0 && (p->is_alt || !(opt->flag&MEM_F_ALL))));
        if (p->secondary >= 0 && (p->is_alt || !(opt->flag&MEM_F_ALL))) continue;
        // assert(p->secondary < INT_MAX);
        if (p->secondary >= 0 && p->secondary < INT_MAX && p->score < a->a[p->secondary].score * opt->drop_ratio) continue;
        q = kv_pushp(mem_aln_t, aa);

        *q = mem_reg2aln(opt, bns, pac, s->l_seq, s->seq, p);
        assert(q->rid >= 0); // this should not happen with the new code
        q->XA = XA? XA[k] : 0;
        q->flag |= extra_flag; // flag secondary
        if (p->secondary >= 0) q->sub = -1; // don't output sub-optimal score
        if (l && p->secondary < 0) // if supplementary
            q->flag |= (opt->flag&MEM_F_NO_MULTI)? 0x10000 : 0x800;
#if V17
        if (!(opt->flag & MEM_F_KEEP_SUPP_MAPQ) && l && !p->is_alt && q->mapq > aa.a[0].mapq)
            q->mapq = aa.a[0].mapq; // lower mapq for supplementary mappings, unless -5 or -q is applied
#else
        if (l && !p->is_alt && q->mapq > aa.a[0].mapq) q->mapq = aa.a[0].mapq;
#endif
        ++l;
    }
    if (aa.n == 0) { // no alignments good enough; then write an unaligned record
        mem_aln_t t;
        t = mem_reg2aln(opt, bns, pac, s->l_seq, s->seq, 0);
        t.flag |= extra_flag;
        mem_aln2sam(opt, bns, &str, s, 1, &t, 0, m);
    } else {
        for (k = 0; k < aa.n; ++k)
            mem_aln2sam(opt, bns, &str, s, aa.n, aa.a, k, m);
        for (k = 0; k < aa.n; ++k) free(aa.a[k].cigar);
        free(aa.a);
    }
    s->sam = str.s;
    if (XA) {
        for (k = 0; k < a->n; ++k) free(XA[k]);
        free(XA);
    }
}

static inline unsigned cigar_clip_op(const mem_opt_t *opt, const mem_aln_t *p, int which)
{
    if ((opt->flag & MEM_F_SOFTCLIP) || p->is_alt) return 0;
    return which ? 4 : 3; // Hard clip supplementary alignments.
}

static inline void add_cigar(const mem_opt_t *opt, const mem_aln_t *p, kstring_t *str, int which)
{
    int i;
    if (p->n_cigar) { // aligned
        const unsigned clip_op = cigar_clip_op(opt, p, which);
        for (i = 0; i < p->n_cigar; ++i) {
            int c = p->cigar[i]&0xf;
            if (clip_op && (c == 3 || c == 4)) c = clip_op;
            kputw(p->cigar[i]>>4, str); kputc("MIDSH"[c], str);
        }
    } else kputc('*', str); // having a coordinate but unaligned (e.g. when copy_mate is true)
}

static inline int64_t template_length(const mem_aln_t *p, const mem_aln_t *m)
{
    if (!m || p->rid != m->rid || !p->n_cigar || !m->n_cigar) return 0;
    int64_t p0 = p->pos + (p->is_rev ? get_rlen(p->n_cigar, p->cigar) - 1 : 0);
    int64_t p1 = m->pos + (m->is_rev ? get_rlen(m->n_cigar, m->cigar) - 1 : 0);
    return -(p0 - p1 + (p0 > p1 ? 1 : p0 < p1 ? -1 : 0));
}

static inline void add_sa(const bntseq_t *bns, kstring_t *str, int n,
                          const mem_aln_t *list, int which)
{
    for (int i = 0; i < n; ++i) {
        const mem_aln_t *r = &list[i];
        int k;
        if (i == which || (r->flag&0x100)) continue; // proceed if: 1) different from the current; 2) not shadowed multi hit
        kputs(bns->anns[r->rid].name, str); kputc(',', str);
        kputl(r->pos+1, str); kputc(',', str);
        kputc("+-"[r->is_rev], str); kputc(',', str);
        for (k = 0; k < r->n_cigar; ++k) {
            kputw(r->cigar[k]>>4, str); kputc("MIDSH"[r->cigar[k]&0xf], str);
        }
        kputc(',', str); kputw(r->mapq, str);
        kputc(',', str); kputw(r->NM, str);
        kputc(';', str);
    }
}

#ifdef BWAOPT_BAM
static void mem_aln2bam(const mem_opt_t *opt, const bntseq_t *bns, kstring_t *out,
                        const bseq1_t *s, int n, const mem_aln_t *list, int which,
                        const mem_aln_t *p, const mem_aln_t *m)
{
    const unsigned clip_op = cigar_clip_op(opt, p, which);
    int qb = 0, qe = (p->flag & 0x100) ? 0 : s->l_seq;
    if (qe && clip_op == 4 && p->n_cigar) {
        const uint32_t left = p->cigar[p->is_rev ? p->n_cigar - 1 : 0];
        const uint32_t right = p->cigar[p->is_rev ? 0 : p->n_cigar - 1];
        if ((left & 15) >= 3) qb += left >> 4;
        if ((right & 15) >= 3) qe -= right >> 4;
    }
    const int64_t tlen = template_length(p, m);
    const auto span = get_rlen(p->n_cigar, p->cigar);
    const size_t start = bam_begin_record(out, *opt->bam_refs, *s, *p, m,
                                          tlen, qb, qe, clip_op, span);
    if (p->n_cigar) {
        bam_put_int(out, "NM", p->NM);
        bam_put_string(out, "MD", reinterpret_cast<const char *>(p->cigar + p->n_cigar));
    }
#if V17
    if (m && m->n_cigar) {
        kputsn("MCZ", 3, out);
        add_cigar(opt, m, out, which);
        kputc(0, out);
    }
#endif
    if (p->score >= 0) bam_put_int(out, "AS", p->score);
    if (p->sub >= 0) bam_put_int(out, "XS", p->sub);
    if (bwa_rg_id[0]) bam_put_string(out, "RG", bwa_rg_id);
    if (!(p->flag & 0x100)) {
        int i = 0;
        while (i < n && (i == which || (list[i].flag & 0x100))) ++i;
        if (i < n) {
            kputsn("SAZ", 3, out);
            add_sa(bns, out, n, list, which);
            kputc(0, out);
        }
        if (p->alt_sc > 0) {
            // Match the value obtained by parsing the SAM tag rounded to three decimals.
            char value[32];
            snprintf(value, sizeof(value), "%.3f", (double)p->score / p->alt_sc);
            bam_put_float(out, "pa", strtod(value, nullptr));
        }
    }
    if (p->XA) bam_put_string(out, "XA", p->XA);
    const char *annotation = (opt->flag & MEM_F_REF_HDR) && p->rid >= 0
        ? bns->anns[p->rid].anno : nullptr;
    const bool has_xr = annotation && *annotation;
    if (s->comment) bam_put_comment(out, s->comment, s->name, has_xr);
    if (has_xr) {
        const size_t begin = out->l + 3;
        bam_put_string(out, "XR", annotation);
        for (size_t i = begin; i < out->l; ++i)
            if (out->s[i] == '\t') out->s[i] = ' ';
    }

    bam_end_record(out, start, *p, clip_op, s->name);
}
#endif

void mem_aln2sam(const mem_opt_t *opt, const bntseq_t *bns, kstring_t *str,
                 bseq1_t *s, int n, const mem_aln_t *list, int which, const mem_aln_t *m_)
{
    int i, l_name;
    mem_aln_t ptmp = list[which], *p = &ptmp, mtmp, *m = 0; // make a copy of the alignment to convert

    if (m_) mtmp = *m_, m = &mtmp;
    // set flag
    p->flag |= m? 0x1 : 0; // is paired in sequencing
    p->flag |= p->rid < 0? 0x4 : 0; // is mapped
    p->flag |= m && m->rid < 0? 0x8 : 0; // is mate mapped
    if (p->rid < 0 && m && m->rid >= 0) // copy mate to alignment
        p->rid = m->rid, p->pos = m->pos, p->is_rev = m->is_rev, p->n_cigar = 0;
    if (m && m->rid < 0 && p->rid >= 0) // copy alignment to mate
        m->rid = p->rid, m->pos = p->pos, m->is_rev = p->is_rev, m->n_cigar = 0;
    p->flag |= p->is_rev? 0x10 : 0; // is on the reverse strand
    p->flag |= m && m->is_rev? 0x20 : 0; // is mate on the reverse strand

#ifdef BWAOPT_BAM
    if (opt->bam_refs) {
#ifdef BWAOPT_BAM_SORT
        if (opt->bam_sorter && bam_worker_block.active) {
            str = &bam_worker_block.buffer;
            ++bam_worker_block.records;
        }
#endif
        mem_aln2bam(opt, bns, str, s, n, list, which, p, m);
        return;
    }
#endif

    // print up to CIGAR
    l_name = strlen(s->name);
    ks_resize(str, str->l + s->l_seq + l_name + (s->qual? s->l_seq : 0) + 20);
    kputsn(s->name, l_name, str); kputc('\t', str); // QNAME
    kputw((p->flag&0xffff) | (p->flag&0x10000? 0x100 : 0), str); kputc('\t', str); // FLAG
    if (p->rid >= 0) { // with coordinate
        kputs(bns->anns[p->rid].name, str); kputc('\t', str); // RNAME
        kputl(p->pos + 1, str); kputc('\t', str); // POS
        kputw(p->mapq, str); kputc('\t', str); // MAPQ
#if OLD // from v15
        if (p->n_cigar) { // aligned
            for (i = 0; i < p->n_cigar; ++i) {
                int c = p->cigar[i]&0xf;
                if (!(opt->flag&MEM_F_SOFTCLIP) && !p->is_alt && (c == 3 || c == 4))
                    c = which? 4 : 3; // use hard clipping for supplementary alignments
                kputw(p->cigar[i]>>4, str); kputc("MIDSH"[c], str);
            }
        } else kputc('*', str); // having a coordinate but unaligned (e.g. when copy_mate is true)
#else
        // modification from v17
        add_cigar(opt, p, str, which);
#endif
    } else kputsn("*\t0\t0\t*", 7, str); // without coordinte
    kputc('\t', str);

    // print the mate position if applicable
    if (m && m->rid >= 0) {
        if (p->rid == m->rid) kputc('=', str);
        else kputs(bns->anns[m->rid].name, str);
        kputc('\t', str);
        kputl(m->pos + 1, str); kputc('\t', str);
        kputl(template_length(p, m), str);
    } else kputsn("*\t0\t0", 5, str);
    kputc('\t', str);

    // print SEQ and QUAL
    const bool vector_fields = sam_vector_fields::enabled();
    if (p->flag & 0x100) { // for secondary alignments, don't write SEQ and QUAL
        kputsn("*\t*", 3, str);
    } else if (!p->is_rev) { // the forward strand
        int i, qb = 0, qe = s->l_seq;
        if (p->n_cigar && which && !(opt->flag&MEM_F_SOFTCLIP) && !p->is_alt) { // have cigar && not the primary alignment && not softclip all
            if ((p->cigar[0]&0xf) == 4 || (p->cigar[0]&0xf) == 3) qb += p->cigar[0]>>4;
            if ((p->cigar[p->n_cigar-1]&0xf) == 4 || (p->cigar[p->n_cigar-1]&0xf) == 3) qe -= p->cigar[p->n_cigar-1]>>4;
        }
        ks_resize(str, str->l + (qe - qb) + 1);
        if (vector_fields && qe > qb) {
            sam_vector_fields::copy<false, true>(str->s + str->l, s->seq + qb, qe - qb);
            str->l += qe - qb;
        } else {
            for (i = qb; i < qe; ++i) str->s[str->l++] = "ACGTN"[(int)s->seq[i]];
        }
        kputc('\t', str);
        if (s->qual) { // printf qual
            ks_resize(str, str->l + (qe - qb) + 1);
            if (vector_fields && qe > qb) {
                sam_vector_fields::copy<false, false>(str->s + str->l, s->qual + qb, qe - qb);
                str->l += qe - qb;
            } else {
                for (i = qb; i < qe; ++i) str->s[str->l++] = s->qual[i];
            }
            str->s[str->l] = 0;
        } else kputc('*', str);
    } else { // the reverse strand
        int i, qb = 0, qe = s->l_seq;
        if (p->n_cigar && which && !(opt->flag&MEM_F_SOFTCLIP) && !p->is_alt) {
            if ((p->cigar[0]&0xf) == 4 || (p->cigar[0]&0xf) == 3) qe -= p->cigar[0]>>4;
            if ((p->cigar[p->n_cigar-1]&0xf) == 4 || (p->cigar[p->n_cigar-1]&0xf) == 3) qb += p->cigar[p->n_cigar-1]>>4;
        }
        ks_resize(str, str->l + (qe - qb) + 1);
        if (vector_fields && qe > qb) {
            sam_vector_fields::copy<true, true>(str->s + str->l, s->seq + qb, qe - qb);
            str->l += qe - qb;
        } else {
            for (i = qe-1; i >= qb; --i) str->s[str->l++] = "TGCAN"[(int)s->seq[i]];
        }
        kputc('\t', str);
        if (s->qual) { // printf qual
            ks_resize(str, str->l + (qe - qb) + 1);
            if (vector_fields && qe > qb) {
                sam_vector_fields::copy<true, false>(str->s + str->l, s->qual + qb, qe - qb);
                str->l += qe - qb;
            } else {
                for (i = qe-1; i >= qb; --i) str->s[str->l++] = s->qual[i];
            }
            str->s[str->l] = 0;
        } else kputc('*', str);
    }

    // print optional tags
    if (p->n_cigar) {
        kputsn("\tNM:i:", 6, str); kputw(p->NM, str);
        kputsn("\tMD:Z:", 6, str); kputs((char*)(p->cigar + p->n_cigar), str);
    }
#if V17
    if (m && m->n_cigar) { kputsn("\tMC:Z:", 6, str); add_cigar(opt, m, str, which); }
#endif
    if (p->score >= 0) { kputsn("\tAS:i:", 6, str); kputw(p->score, str); }
    if (p->sub >= 0) { kputsn("\tXS:i:", 6, str); kputw(p->sub, str); }
    if (bwa_rg_id[0]) { kputsn("\tRG:Z:", 6, str); kputs(bwa_rg_id, str); }
    if (!(p->flag & 0x100)) { // not multi-hit
        for (i = 0; i < n; ++i)
            if (i != which && !(list[i].flag&0x100)) break;
        if (i < n) { // there are other primary hits; output them
            kputsn("\tSA:Z:", 6, str);
            add_sa(bns, str, n, list, which);
        }
        if (p->alt_sc > 0)
            ksprintf(str, "\tpa:f:%.3f", (double)p->score / p->alt_sc);
    }

    if (p->XA) { kputsn("\tXA:Z:", 6, str); kputs(p->XA, str); }

    if (s->comment) { kputc('\t', str); kputs(s->comment, str); }
    if ((opt->flag&MEM_F_REF_HDR) && p->rid >= 0 && bns->anns[p->rid].anno != 0 && bns->anns[p->rid].anno[0] != 0) {
        int tmp;
        kputsn("\tXR:Z:", 6, str);
        tmp = str->l;
        kputs(bns->anns[p->rid].anno, str);
        for (i = tmp; i < str->l; ++i) // replace TAB in the comment to SPACE
            if (str->s[i] == '\t') str->s[i] = ' ';
    }
    kputc('\n', str);
}

mem_aln_t mem_reg2aln(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, int l_query, const char *query_, const mem_alnreg_t *ar)
{
    mem_aln_t a;
    int i, w2, tmp, qb, qe, NM, score, is_rev, last_sc = -(1<<30), l_MD;
    int64_t pos, rb, re;
    uint8_t *query;

    memset(&a, 0, sizeof(mem_aln_t));
    if (ar == 0 || ar->rb < 0 || ar->re < 0) { // generate an unmapped record
        a.rid = -1; a.pos = -1; a.flag |= 0x4;
        return a;
    }
    qb = ar->qb, qe = ar->qe;
    rb = ar->rb, re = ar->re;
    query = (uint8_t*) malloc(l_query);
    assert(query != NULL);
    for (i = 0; i < l_query; ++i) // convert to the nt4 encoding
        query[i] = query_[i] < 5? query_[i] : nst_nt4_table[(int)query_[i]];
    a.mapq = ar->secondary < 0? mem_approx_mapq_se(opt, ar) : 0;
    if (ar->secondary >= 0) a.flag |= 0x100; // secondary alignment
    tmp = infer_bw(qe - qb, re - rb, ar->truesc, opt->a, opt->o_del, opt->e_del);
    w2  = infer_bw(qe - qb, re - rb, ar->truesc, opt->a, opt->o_ins, opt->e_ins);
    w2 = w2 > tmp? w2 : tmp;
    if (bwa_verbose >= 4) fprintf(stderr, "* Band width: inferred=%d, cmd_opt=%d, alnreg=%d\n", w2, opt->w, ar->w);
    if (w2 > opt->w) w2 = w2 < ar->w? w2 : ar->w;
    i = 0; a.cigar = 0;
    do {
        free(a.cigar);
        w2 = w2 < opt->w<<2? w2 : opt->w<<2;
        a.cigar = bwa_gen_cigar2(opt->mat, opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, w2, bns->l_pac, pac, qe - qb, (uint8_t*)&query[qb], rb, re, &score, &a.n_cigar, &NM);
        if (bwa_verbose >= 4) fprintf(stderr, "* Final alignment: w2=%d, global_sc=%d, local_sc=%d\n", w2, score, ar->truesc);
        if (score == last_sc || w2 == opt->w<<2) break; // it is possible that global alignment and local alignment give different scores
        last_sc = score;
        w2 <<= 1;
    } while (++i < 3 && score < ar->truesc - opt->a);
    assert(a.cigar != NULL);
    l_MD = strlen((char*)(a.cigar + a.n_cigar)) + 1;
    a.NM = NM;
    pos = bns_depos(bns, rb < bns->l_pac? rb : re - 1, &is_rev);
    a.is_rev = is_rev;
    if (a.n_cigar > 0) { // squeeze out leading or trailing deletions
        assert(a.cigar != NULL);
        if ((a.cigar[0]&0xf) == 2) {
            pos += a.cigar[0]>>4;
            --a.n_cigar;
            memmove(a.cigar, a.cigar + 1, a.n_cigar * 4 + l_MD);
        } else if ((a.cigar[a.n_cigar-1]&0xf) == 2) {
            --a.n_cigar;
            memmove(a.cigar + a.n_cigar, a.cigar + a.n_cigar + 1, l_MD); // MD needs to be moved accordingly
        }
    }
    if (qb != 0 || qe != l_query) { // add clipping to CIGAR
        int clip5, clip3;
        clip5 = is_rev? l_query - qe : qb;
        clip3 = is_rev? qb : l_query - qe;
        a.cigar = (uint32_t*) realloc(a.cigar, 4 * (a.n_cigar + 2) + l_MD);
        if (clip5) {
            memmove(a.cigar+1, a.cigar, a.n_cigar * 4 + l_MD); // make room for 5'-end clipping
            a.cigar[0] = clip5<<4 | 3;
            ++a.n_cigar;
        }
        if (clip3) {
            memmove(a.cigar + a.n_cigar + 1, a.cigar + a.n_cigar, l_MD); // make room for 3'-end clipping
            a.cigar[a.n_cigar++] = clip3<<4 | 3;
        }
    }
    a.rid = bns_pos2rid(bns, pos);
    assert(a.rid == ar->rid);
    a.pos = pos - bns->anns[a.rid].offset;
    a.score = ar->score; a.sub = ar->sub > ar->csub? ar->sub : ar->csub;
    a.is_alt = ar->is_alt; a.alt_sc = ar->alt_sc;
    free(query);
    return a;
}

/*****************************
 * Basic hit->SAM conversion *
 *****************************/

static inline int infer_bw(int l1, int l2, int score, int a, int q, int r)
{
    int w;
    if (l1 == l2 && l1 * a - score < (q + r - a)<<1) return 0; // to get equal alignment length, we need at least two gaps
    w = ((double)((l1 < l2? l1 : l2) * a - score - q) / r + 2.);
    if (w < abs(l1 - l2)) w = abs(l1 - l2);
    return w;
}

static inline int get_rlen(int n_cigar, const uint32_t *cigar)
{
    int k, l;
    for (k = l = 0; k < n_cigar; ++k) {
        int op = cigar[k]&0xf;
        if (op == 0 || op == 2)
            l += cigar[k]>>4;
    }
    return l;
}

/************************ New functions, version2*****************************************/
#define _get_pac(pac, l) ((pac)[(l)>>2]>>((~(l)&3)<<1)&3)

void* _mm_realloc(void *ptr, int64_t csize, int64_t nsize, int16_t dsize) {
    if (nsize <= csize)
    {
        fprintf(stderr, "Shringking not supported yet.\n");
        return ptr;
    }
    void *nptr = _mm_malloc(nsize * dsize, 64);
    if (!nptr) err_fatal_simple("out of memory growing aligned scratch");
    memcpy_bwamem(nptr, nsize * dsize, ptr, csize, __FILE__, __LINE__);
    _mm_free(ptr);

    return nptr;
}

// NOTE: shift these new version of functions from bntseq.cpp to bntseq.cpp,
// once they are incorporated in the code.

const uint8_t *bns_get_seq_v2(int64_t l_pac, const uint8_t *pac, int64_t beg, int64_t end,
                        int64_t *len,  const uint8_t *ref_string, uint8_t *seqb)
{
    const uint8_t *seq = 0;
    if (end < beg) end ^= beg, beg ^= end, end ^= beg; // if end is smaller, swap
    if (end > l_pac<<1) end = l_pac<<1;
    if (beg < 0) beg = 0;
    if (beg >= l_pac || end <= l_pac) {
        *len = end - beg;
        assert(end-beg < BATCH_SIZE * SEEDS_PER_READ * sizeof(SeqPair));

        //seq = (uint8_t*) malloc(end - beg);
        // seq = seqb;
        if (beg >= l_pac) { // reverse strand
#if 0   // orig
            int64_t beg_f = (l_pac<<1) - 1 - end;
            int64_t end_f = (l_pac<<1) - 1 - beg;
            for (k = end_f; k > beg_f; --k) {
                seq[l++] = 3 - _get_pac(pac, k);
                assert(seq[l-1] == ref_string[beg + l - 1]);
            }
#else
            seq = ref_string + beg;
#endif
        } else { // forward strand
#if 0
            for (k = beg; k < end; ++k) {
                seq[l++] = _get_pac(pac, k);
                assert(seq[l-1] == ref_string[k]);
            }
#else
            seq = ref_string + beg;
#endif
        }

    } else *len = 0; // if bridging the forward-reverse boundary, return nothing
    return seq;
}

const uint8_t *bns_fetch_seq_v2(const bntseq_t *bns, const uint8_t *pac,
                          int64_t *beg, int64_t mid, int64_t *end, int *rid,
                          const uint8_t *ref_string, uint8_t *seqb)
{
    int64_t far_beg, far_end, len;
    int is_rev;
    const uint8_t *seq;

    if (*end < *beg) *end ^= *beg, *beg ^= *end, *end ^= *beg; // if end is smaller, swap
    // if (*beg > mid || mid >= *end)
    //  fprintf(Error: stderr, "%ld %ld %ld\n", *beg, mid, *end);
    assert(*beg <= mid && mid < *end);

    *rid = bns_pos2rid(bns, bns_depos(bns, mid, &is_rev));
    far_beg = bns->anns[*rid].offset;
    far_end = far_beg + bns->anns[*rid].len;
    if (is_rev) { // flip to the reverse strand
        int64_t tmp = far_beg;
        far_beg = (bns->l_pac<<1) - far_end;
        far_end = (bns->l_pac<<1) - tmp;
    }
    *beg = *beg > far_beg? *beg : far_beg;
    *end = *end < far_end? *end : far_end;

    if (!ref_string) {
        if (*beg < 0 || *end > 2 * bns->l_pac || *beg > *end ||
            (*beg < bns->l_pac && *end > bns->l_pac))
            std::abort();
        assert(*end - *beg < BATCH_SIZE * SEEDS_PER_READ * sizeof(SeqPair));
        return nullptr;
    }
    seq = bns_get_seq_v2(bns->l_pac, pac, *beg, *end, &len, ref_string, seqb);

    if (seq == 0 || *end - *beg != len) {
        fprintf(stderr, "[E::%s] begin=%ld, mid=%ld, end=%ld, len=%ld, seq=%p, rid=%d, far_beg=%ld, far_end=%ld\n",
                __func__, (long)*beg, (long)mid, (long)*end, (long)len, seq, *rid, (long)far_beg, (long)far_end);
    }
    assert(seq && *end - *beg == len); // assertion failure should never happen

    return seq;
}


// Per-thread BSW sort histogram (MAX_SEQ_LEN8 + MAX_SEQ_LEN16 + 32 entries,
// 128 KiB), kept for the life of the thread and freed when it exits. Every
// sort clears the buckets it reads before use (both sorts clear up to the
// largest key they count), so reuse gives the same results as a fresh
// allocation per extension call.
struct BswSortScratch {
    int32_t *hist = nullptr;
    ~BswSortScratch() { _mm_free(hist); }
};
static thread_local BswSortScratch bsw_sort_scratch;

static int32_t *bsw_sort_hist()
{
    if (!bsw_sort_scratch.hist) {
        bsw_sort_scratch.hist = (int32_t *)_mm_malloc((MAX_SEQ_LEN8 + MAX_SEQ_LEN16 + 32) *
                                                      sizeof(int32_t), 64);
        if (!bsw_sort_scratch.hist) err_fatal_simple("out of memory allocating BSW sort histogram");
    }
    return bsw_sort_scratch.hist;
}

inline void sortPairsLenExt(SeqPair *pairArray, int32_t count, SeqPair *tempArray,
                            int32_t *hist, int &numPairs128, int &numPairs16,
                            int &numPairs1, int score_a)
{
    int32_t i;
    numPairs128 = numPairs16 = numPairs1 = 0;

    int32_t *hist2 = hist + MAX_SEQ_LEN8;
    int32_t *hist3 = hist + MAX_SEQ_LEN8 + MAX_SEQ_LEN16;

    // The counting sort only reads the buckets of keys that occur. Clearing
    // and summing up to the largest key of each class gives every task the
    // same position as the full-range sort.
    int32_t max8 = -1, max16 = -1;
    for(i = 0; i < count; i++)
    {
        const SeqPair &sp = pairArray[i];
        int minval = sp.h0 + min_(sp.len1, sp.len2) * score_a;
        if (sp.len1 < MAX_SEQ_LEN8 && sp.len2 < MAX_SEQ_LEN8 && minval < MAX_SEQ_LEN8)
            max8 = max8 > minval ? max8 : minval;
        else if(sp.len1 < MAX_SEQ_LEN16 && sp.len2 < MAX_SEQ_LEN16 && minval < MAX_SEQ_LEN16)
            max16 = max16 > minval ? max16 : minval;
    }
    for(i = 0; i <= max8; i++) hist[i] = 0;
    for(i = 0; i <= max16; i++) hist2[i] = 0;
    hist3[0] = 0;

    for(i = 0; i < count; i++)
    {
        const SeqPair &sp = pairArray[i];
        // int minval = sp.h0 + max_(sp.len1, sp.len2);
        int minval = sp.h0 + min_(sp.len1, sp.len2) * score_a;
        if (sp.len1 < MAX_SEQ_LEN8 && sp.len2 < MAX_SEQ_LEN8 && minval < MAX_SEQ_LEN8)
            hist[minval]++;
        else if(sp.len1 < MAX_SEQ_LEN16 && sp.len2 < MAX_SEQ_LEN16 && minval < MAX_SEQ_LEN16)
            hist2[minval] ++;
        else
            hist3[0] ++;
    }

    int32_t cumulSum = 0;
    for(i = 0; i <= max8; i++)
    {
        int32_t cur = hist[i];
        hist[i] = cumulSum;
        cumulSum += cur;
    }
    for(i = 0; i <= max16; i++)
    {
        int32_t cur = hist2[i];
        hist2[i] = cumulSum;
        cumulSum += cur;
    }
    hist3[0] = cumulSum;

    for(i = 0; i < count; i++)
    {
        SeqPair sp = pairArray[i];
        // int minval = sp.h0 + max_(sp.len1, sp.len2);
        int minval = sp.h0 + min_(sp.len1, sp.len2) * score_a;

        if (sp.len1 < MAX_SEQ_LEN8 && sp.len2 < MAX_SEQ_LEN8 && minval < MAX_SEQ_LEN8)
        {
            int32_t pos = hist[minval];
            tempArray[pos] = sp;
            hist[minval]++;
            numPairs128 ++;
        }
        else if (sp.len1 < MAX_SEQ_LEN16 && sp.len2 < MAX_SEQ_LEN16 && minval < MAX_SEQ_LEN16) {
            int32_t pos = hist2[minval];
            tempArray[pos] = sp;
            hist2[minval]++;
            numPairs16 ++;
        }
        else {
            int32_t pos = hist3[0];
            tempArray[pos] = sp;
            hist3[0]++;
            numPairs1 ++;
        }
    }

    for(i = 0; i < count; i++) {
        pairArray[i] = tempArray[i];
    }
}

inline void sortPairsLen(SeqPair *pairArray, int32_t count, SeqPair *tempArray, int32_t *hist)
{

    int32_t i;
    // Stable counting sort by len1. Only buckets up to the largest key are
    // read, so clearing and summing that range gives the full-range order.
    if (count <= 0) return;
    int32_t maxlen = 0;
    for(i = 0; i < count; i++)
        maxlen = maxlen > pairArray[i].len1 ? maxlen : pairArray[i].len1;
    for(i = 0; i <= maxlen; i++) hist[i] = 0;

    for(i = 0; i < count; i++)
    {
        SeqPair sp = pairArray[i];
        hist[sp.len1]++;
    }
    int32_t cumulSum = 0;
    for(i = 0; i <= maxlen; i++)
    {
        int32_t cur = hist[i];
        hist[i] = cumulSum;
        cumulSum += cur;
    }

    for(i = 0; i < count; i++)
    {
        SeqPair sp = pairArray[i];
        int32_t pos = hist[sp.len1];

        tempArray[pos] = sp;
        hist[sp.len1]++;
    }

    for(i = 0; i < count; i++) {
        pairArray[i] = tempArray[i];
    }
}

// The purge loop's containment test of seed s against kept alignment p.
static inline bool seed_contained(const mem_opt_t *opt, const mem_seed_t *s, const mem_alnreg_t *p, int l_query)
{
    int64_t rd;
    int qd, w, max_gap;
    if (s->rbeg < p->rb || s->rbeg + s->len > p->re || s->qbeg < p->qb
        || s->qbeg + s->len > p->qe) return false;
    if (s->len - p->seedlen0 > .1 * l_query) return false;
    qd = s->qbeg - p->qb; rd = s->rbeg - p->rb;
    max_gap = cal_max_gap(opt, qd < rd? qd : rd);
    w = max_gap < p->w? max_gap : p->w;
    if (qd - rd < w && rd - qd < w) return true;
    qd = p->qe - (s->qbeg + s->len); rd = p->re - (s->rbeg + s->len);
    max_gap = cal_max_gap(opt, qd < rd? qd : rd);
    w = max_gap < p->w? max_gap : p->w;
    if (qd - rd < w && rd - qd < w) return true;
    return false;
}

#if defined(__AVX512BW__)
#include "retained_purge.h"
#endif

// Regrouped batches with the two-round chain-head schedule (bsw_head_extend
// below), which composes with the exact-read table; BWAOPT_BSW_CHAIN_HEAD=0
// keeps the stock schedule.
// Exact-read table builder runs (BWAOPT_EXACT_TABLE_CERT_LOG set) keep the
// stock schedule: the certificate log covers the lanes of kernel calls, and
// skipped seeds have none.
static bool bsw_builder_run()
{
    static const bool v = [] {
        const char *cert = getenv("BWAOPT_EXACT_TABLE_CERT_LOG");
        const bool r = cert && *cert;
        if (r && getenv("BWAOPT_BSW_CHAIN_HEAD") && env_default_on("BWAOPT_BSW_CHAIN_HEAD"))
            fprintf(stderr, "[BSW] table builder run: BWAOPT_BSW_CHAIN_HEAD ignored\n");
        return r;
    }();
    return v;
}
static bool bsw_chain_head_enabled()
{
    static const bool v = []() {
        bool r = env_default_on("BWAOPT_BSW_CHAIN_HEAD") && !bsw_builder_run();
#if !__AVX512BW__
        r = false;   // the lane certificate is implemented for the AVX-512BW kernels only
#endif
        if (r && bsw_path_report_requested())
            fprintf(stderr, "[BSW] regrouped BSW batches (chain-head schedule, task order)\n");
        return r;
    }();
    return v;
}
static bool bsw_regroup_enabled() { return bsw_chain_head_enabled(); }

// Blocks extended again with the stock schedule because the purge loop was
// about to keep a seed the chain-head schedule had skipped (rare;
// BWAOPT_BSW_LAZY_SKIP_TEST=1 forces one per block).
static std::atomic<long> bsw_lazy_reruns{0};
static void bsw_lazy_rerun_report()
{
    fprintf(stderr, "[BSW] lazy extension: %ld blocks extended again with the stock schedule\n", bsw_lazy_reruns.load());
}
// Test hook BWAOPT_BSW_LAZY_SKIP_TEST: 1 leaves each block's first seed out,
// 2 the head or eager seed taken last in round 0 (a late seed, after earlier
// reads' purge markers), 3 skips nothing in round 1 (every deferred seed is
// extended).
static int bsw_lazy_skip_mode()
{
    static const int v = [] { const char *e = getenv("BWAOPT_BSW_LAZY_SKIP_TEST"); return e ? atoi(e) : 0; }();
    return v;
}
static bool bsw_lazy_skip_test() { return bsw_lazy_skip_mode() == 1; }

/* ---- Chain-head schedule (BWAOPT_BSW_CHAIN_HEAD) ----
 * Round 0 extends every seed of single-seed chains and of chains whose seeds
 * lie on more than one diagonal (rbeg - qbeg), and the head of every other
 * chain: its first seed in the purge loop's order. Round 1 extends each
 * deferred seed of a one-diagonal chain unless seed_contained places it inside its
 * head's finished region.
 * A skipped seed s is purged by stock whenever stock keeps the head h: h is
 * processed before s and, kept, is one of the regions the containment scan
 * sees, so the scan finds a containing region (seed_contained(s, h) holds); the
 * overlap test then needs a higher-ranked seed of the chain on another
 * diagonal, and there is none. If stock does not keep h, s may be kept; the
 * purge loop detects that when it is about to keep s, and the block is
 * restored and extended again with the stock schedule. Changed grouping is
 * covered by the lane certificate on every call.
 * Reads served by the exact-read table have no staged seeds and are skipped. */
template <typename F>
static std::vector<char> bsw_head_extend(const mem_opt_t *opt, bseq1_t *seq_, int nseq, mem_chain_v *chain_ar,
                            mem_alnreg_v *av_v, const uint32_t *srtgg, const int32_t *lim_g,
                            SeqPair *arL, int numL, SeqPair *arR, int numR, F &&extend)
{
    struct Deferred { int l; const mem_seed_t *s; const mem_seed_t *head; };
    thread_local std::vector<SeqPair> allL, allR;
    thread_local std::vector<int> aoff, soff, tl, tr;
    thread_local std::vector<Deferred> deferred;
    allL.assign(arL, arL + numL); allR.assign(arR, arR + numR);
    aoff.assign(nseq + 1, 0); soff.assign(nseq + 1, 0);
    for (int l = 0; l < nseq; l++) {
        aoff[l + 1] = aoff[l] + av_v[l].n;
        soff[l + 1] = soff[l] + lim_g[l + 1];      // lim_g[l+1]: seeds of read l
    }
    tl.assign(aoff[nseq], -1); tr.assign(aoff[nseq], -1);
    std::vector<char> extended(aoff[nseq], 0);
    for (int k = 0; k < numL; k++) tl[aoff[allL[k].seqid] + allL[k].regid] = k;
    for (int k = 0; k < numR; k++) tr[aoff[allR[k].seqid] + allR[k].regid] = k;
    deferred.clear();
    const std::vector<char> &fast = exact_table::local().fast;
    int nL = 0, nR = 0;
    auto take = [&](int l, const mem_seed_t *s) {
        const int a = aoff[l] + s->aln;
        extended[a] = 1;
        if (tl[a] >= 0) arL[nL++] = allL[tl[a]];
        if (tr[a] >= 0) arR[nR++] = allR[tr[a]];
    };
    bool skip_first = bsw_lazy_skip_test();   // test hook: leave the block's first seed out
    // test hook 2: the head (or first eager seed) of the last chain of the last read with staged seeds
    const mem_seed_t *skip_late = nullptr;
    if (bsw_lazy_skip_mode() == 2)
        for (int l = nseq - 1; l >= 0 && !skip_late; l--) {
            if (((size_t)l < fast.size() && fast[l]) || lim_g[l + 1] == 0) continue;
            const mem_chain_v *chn = &chain_ar[l];
            int s_start = 0, last = -1;
            for (int j = 0; j < (int)chn->n; j++) { if (chn->a[j].n > 0) last = j; }
            for (int j = 0; j < last; j++) s_start += chn->a[j].n;
            if (last >= 0) skip_late = &chn->a[last].seeds[(srtgg + soff[l] + s_start)[chn->a[last].n - 1]];
        }
    for (int l = 0; l < nseq; l++) {
        if ((size_t)l < fast.size() && fast[l]) continue;
        const uint32_t *srtg = srtgg + soff[l];
        const mem_chain_v *chn = &chain_ar[l];
        for (int j = 0, s_start = 0; j < (int)chn->n; j++) {
            const mem_chain_t *c = &chn->a[j];
            const uint32_t *srt2 = srtg + s_start;
            s_start += c->n;
            if (c->n == 0) continue;
            bool one_diagonal = c->n > 1;
            for (int i = 1; i < c->n && one_diagonal; i++)
                one_diagonal = c->seeds[i].rbeg - c->seeds[i].qbeg == c->seeds[0].rbeg - c->seeds[0].qbeg;
            for (int k = c->n - 1; k >= 0; k--) {   // the purge loop's order
                const mem_seed_t *s = &c->seeds[srt2[k]];
                if (skip_first) { skip_first = false; bsw_path_cnt[BSWP_SKIP_OMIT]++; continue; }
                if (s == skip_late) { bsw_path_cnt[BSWP_SKIP_OMIT]++; continue; }
                if (!one_diagonal || k == c->n - 1) take(l, s);
                else deferred.push_back(Deferred{l, s, &c->seeds[srt2[c->n - 1]]});
            }
        }
    }
    bsw_sched_round = 0;
    if (nL + nR > 0) extend(nL, nR);
    nL = nR = 0;
    for (const Deferred &d : deferred) {
        const int a = aoff[d.l] + d.head->aln;
        // (test hook 3: extend every deferred seed, so round 1 always has calls)
        if (bsw_lazy_skip_mode() != 3 && extended[a] && seed_contained(opt, d.s, &av_v[d.l].a[d.head->aln], seq_[d.l].l_seq))
            continue;
        take(d.l, d.s);
    }
    bsw_sched_round = 1;
    if (nL + nR > 0) { bsw_path_cnt[BSWP_R1_CALLS]++; extend(nL, nR); }
    bsw_sched_round = -1;
    return extended;
}


// Per-thread BandedPairWiseSW objects for the left and right extensions,
// owned by the run's mem_cache (mmc->bsw[tid]; fastmap.cpp frees them after
// the workers have joined).  The scoring matrix is copied into the cache and
// the key covers all constructor arguments including the matrix contents, so
// a different or reallocated mem_opt_t gets fresh objects.  The DP and SoA
// buffers carry no state that matters between groups (F[ncol] is zeroed).
struct bsw_cache {
    BandedPairWiseSW *obj[2] = {NULL, NULL};
    int key[2][9];
    int8_t mat[2][25];
};
void bsw_cache_free(bsw_cache *c)
{
    if (c == NULL) return;
    delete c->obj[0]; delete c->obj[1];
    delete c;
}
static BandedPairWiseSW &bsw_get(mem_cache *mmc, int tid, int side, const mem_opt_t *opt)
{
    if (mmc->bsw[tid] == NULL) mmc->bsw[tid] = new bsw_cache;
    bsw_cache *c = mmc->bsw[tid];
    int key[9] = {opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, opt->zdrop,
                  side ? opt->pen_clip3 : opt->pen_clip5, opt->a, opt->b, 1};
    BandedPairWiseSW *&o = c->obj[side];
    if (o == NULL || memcmp(c->key[side], key, sizeof(key)) || memcmp(c->mat[side], opt->mat, 25)) {
        delete o;
        memcpy(c->key[side], key, sizeof(key));
        memcpy(c->mat[side], opt->mat, 25);
        o = new BandedPairWiseSW(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, opt->zdrop,
                                 side ? opt->pen_clip3 : opt->pen_clip5, c->mat[side], opt->a, opt->b, 1);
    }
    return *o;
}

/* ---- When may BSW batches be regrouped? ----
 * The chain-head schedule and the (len2/4, len1) task order change which
 * tasks share a SIMD group. This guard excludes arithmetic wraps (a wrapped
 * value can survive in a column that only a group with a longer query
 * computes). Zeroing F[ncol] does not exclude all grouping effects: the stock
 * band tail still depends on group composition, which the lane certificate
 * checks on every regrouped call.
 * A run uses them only if, for its scoring parameters, no routable 8/16-bit
 * task can wrap (T = 127 / 32767, B = -128 / -32768; sequences shorter than
 * T + 1):
 *  - a, b, o >= 0, e >= 1, and a, b, o+e <= T;
 *  - m11 - (o+e) >= 1 - b - (o+e) >= B, and for N 1 - 1 - (o+e) >= B;
 *  - the stock wrappers' first-column values h0 - o_del - k*e_del for
 *    k <= T-1, computed without clamping, are >= B for every h0 >= hmin =
 *    min_seed_len * a: every seed is at least min_seed_len long (checked per
 *    block in mem_chain2aln) and a right extension starts from at least its
 *    seed's score;
 *  - every other value lies in [0, h0 + a*min(len1, len2)] <= T (routing),
 *    or, for E/F/m11 - (o+e), in [1 - b - (o+e), T].
 * Otherwise (or on non-AVX-512 builds) the stock schedule and order are used
 * for the whole run. */
int bsw_params_no_wrap(const mem_opt_t *opt)
{
#if !__AVX512BW__
    return 0;
#else
    const int64_t a = opt->a, b = opt->b, amb = 1;
    const int64_t oi = opt->o_ins, ei = opt->e_ins, od = opt->o_del, ed = opt->e_del;
    if (a < 0 || b < 0 || oi < 0 || od < 0 || ei < 1 || ed < 1) return 0;
    if (opt->min_seed_len < 1) return 0;
    const int64_t hmin = (int64_t) opt->min_seed_len * a;
    const int64_t T[2] = {127, 32767}, B[2] = {-128, -32768};
    for (int k = 0; k < 2; k++) {
        if (a > T[k] || b > T[k] || oi + ei > T[k] || od + ed > T[k]) return 0;
        if (1 - b - (oi + ei) < B[k] || 1 - b - (od + ed) < B[k]) return 0;
        if (1 - amb - (oi + ei) < B[k] || 1 - amb - (od + ed) < B[k]) return 0;
        if (hmin - od - (T[k] - 1) * ed < B[k]) return 0;
    }
    return 1;
#endif
}


// Order of the tasks given to the 8/16-bit kernels: by (len2 / 4, len1)
// instead of stock's len1 alone.  Lanes of one SIMD group then have similar
// query lengths and therefore similar bands, so fewer computed lane-cells are
// outside a lane's band (about 14% less kernel time on GRCh38 tasks).
// Grouping can change results even with F[ncol] zeroed and wrap-free arithmetic,
// so this order is used only in regrouped blocks, whose calls all pass the lane
// certificate.
// On the second band try, stock passes pairArray == tempArray (the retries
// are collected in seqPairArrayAux).  Stock's len1 sort is harmless there
// because the retries are already in len1 order; here they are not, so a
// separate scratch array is used.
inline void sortPairsQlen(SeqPair *pairArray, int32_t count, SeqPair *tempArray, int32_t *hist,
                          bool regroup)
{
    if (!regroup) { sortPairsLen(pairArray, count, tempArray, hist); return; }   // stock
    std::vector<SeqPair> scratch;
    if (tempArray == pairArray) { scratch.resize(count); tempArray = scratch.data(); }
    sortPairsLen(pairArray, count, tempArray, hist);        // by len1 (stable)
    const int nb = (MAX_SEQ_LEN16 >> 2) + 1;                // hist has >= nb + 1 entries
    for (int i = 0; i <= nb; i++) hist[i] = 0;
    for (int i = 0; i < count; i++) hist[(pairArray[i].len2 >> 2) + 1]++;
    for (int i = 1; i <= nb; i++) hist[i] += hist[i - 1];
    for (int i = 0; i < count; i++) tempArray[hist[pairArray[i].len2 >> 2]++] = pairArray[i];
    for (int i = 0; i < count; i++) pairArray[i] = tempArray[i];
}

// Region entries of one ALN block, one per seed, in a per-thread array kept
// for the life of the thread. mem_chain2aln_across_reads_V2 points each read's
// region array into it (zeroed, as calloc gave), and mem_kernel2_core copies
// the entries left after dedup into an exactly sized array before the block
// ends. Seed-sized arrays were the largest source of page faults: each was
// calloc'ed per read and lived until the batch's SAM stage.
struct RegionScratch {
    mem_alnreg_t *a = nullptr;
    size_t capacity = 0;
    ~RegionScratch() { free(a); }
};
static thread_local RegionScratch region_scratch;

static mem_alnreg_t *region_scratch_reserve(size_t count)
{
    if (count > region_scratch.capacity) {
        size_t capacity = region_scratch.capacity ? region_scratch.capacity : 65536;
        while (capacity < count) capacity *= 2;
        auto *grown = (mem_alnreg_t *) malloc(capacity * sizeof(mem_alnreg_t));
        if (!grown) err_fatal_simple("out of memory allocating alignment regions");
        free(region_scratch.a);
        region_scratch.a = grown;
        region_scratch.capacity = capacity;
    }
    if (count) memset(region_scratch.a, 0, count * sizeof(mem_alnreg_t));
    return region_scratch.a;
}

/* Restructured BSW parent function */
#define FAC 8
#define PFD 2
void mem_chain2aln_across_reads_V2(const mem_opt_t *opt, const bntseq_t *bns,
                                   const uint8_t *pac, bseq1_t *seq_, int nseq,
                                   mem_chain_v* chain_ar, mem_alnreg_v *av_v,
                                   mem_cache *mmc, uint8_t *ref_string, int tid)
{
    SeqPair *seqPairArrayAux      = mmc->seqPairArrayAux[tid];
    SeqPair *seqPairArrayLeft128  = mmc->seqPairArrayLeft128[tid];
    SeqPair *seqPairArrayRight128 = mmc->seqPairArrayRight128[tid];
    int64_t *wsize_pair = &(mmc->wsize[tid]);

    uint8_t *seqBufLeftRef  = mmc->seqBufLeftRef[tid*CACHE_LINE];
    uint8_t *seqBufRightRef = mmc->seqBufRightRef[tid*CACHE_LINE];
    uint8_t *seqBufLeftQer  = mmc->seqBufLeftQer[tid*CACHE_LINE];
    uint8_t *seqBufRightQer = mmc->seqBufRightQer[tid*CACHE_LINE];
    int64_t *wsize_buf_ref = &(mmc->wsize_buf_ref[tid*CACHE_LINE]);
    int64_t *wsize_buf_qer = &(mmc->wsize_buf_qer[tid*CACHE_LINE]);

    // int32_t *lim_g = mmc->lim + (BATCH_SIZE + 32) * tid;
    int32_t *lim_g = mmc->lim[tid];

    mem_seed_t *s;
    int64_t l_pac = bns->l_pac, rmax[8] __attribute__((aligned(64)));
    // std::vector<int8_t> nexitv(nseq, 0);

    int numPairsLeft = 0, numPairsRight = 0;
    int numPairsLeft1 = 0, numPairsRight1 = 0;
    int numPairsLeft128 = 0, numPairsRight128 = 0;
    int numPairsLeft16 = 0, numPairsRight16 = 0;

    int64_t leftRefOffset = 0, rightRefOffset = 0;
    int64_t leftQerOffset = 0, rightQerOffset = 0;

    size_t srt_size = MAX_SEEDS_PER_READ;
    mech_scratch &scratch = *mmc->scratch[tid];
    uint64_t *srt = (uint64_t *) scratch.sort_one.reserve_elements(srt_size, sizeof(uint64_t));
    uint32_t *srtgg = (uint32_t*) scratch.sorted.reserve_elements(
        mech_mul(mech_mul(size_t(nseq), size_t(SEEDS_PER_READ)), size_t(FAC)), sizeof(uint32_t));

    size_t spos = 0;
    int seed_len_min = INT_MAX;    // shortest seed of the block (bsw_params_no_wrap)

    // Exact-read table: a pair whose two reads have a table entry at a
    // full-length exact seed skips extension and gets one synthetic region
    // per read (see exact_table.h and mem_sam_block). The other reads' lanes
    // are then regrouped, so every kernel call checks the certificate below.
    exact_table::Local &fast_local = exact_table::local();
    fast_local.fast.assign(nseq, 0);
    fast_local.uncertified = false;
    std::vector<mem_alnreg_t> fast_region;
    bool any_fast = false;
    {
        const exact_table::Table &table = exact_table::get(bns, pac);
        if (table.bytes && !fast_local.disabled && exact_table::usable(opt, table) && !(nseq & 1)) {
            fast_region.assign(nseq, mem_alnreg_t());
            std::vector<char> hit(nseq, 0);
            for (int l = 0; l < nseq; l++) {
                const int l_query = seq_[l].l_seq;
                if (l_query != table.length) continue;
                const mem_seed_t *full = nullptr;
                for (size_t j = 0; j < chain_ar[l].n && !full; j++)
                    for (int i = 0; i < chain_ar[l].a[j].n; ++i) {
                        const mem_seed_t *t = &chain_ar[l].a[j].seeds[i];
                        if (t->qbeg == 0 && t->len == l_query) { full = t; break; }
                    }
                if (!full) continue;
                const int xs = exact_table::lookup(table, full->rbeg);
                if (xs < 0) continue;
                mem_alnreg_t &r = fast_region[l];
                r = exact_table::make_region(opt, bns, full->rbeg, l_query, xs);
                if (mem_approx_mapq_se(opt, &r) != 60) continue;
                hit[l] = 1;
            }
            for (int l = 0; l < nseq; l++)
                if (hit[l] && hit[l ^ 1]) { fast_local.fast[l] = 1; any_fast = true; }
        }
        // A read whose seeding stopped at the exact match must take this path.
        for (int l = 0; l < nseq; l++)
            if (chain_ar[l].m == 0 && chain_ar[l].n == 1 && !fast_local.fast[l]) {
                fprintf(stderr, "[exact-table] an exact-table read reached extension unseeded\n");
                exit(EXIT_FAILURE);
            }
    }

    // Region scratch for the block: one entry per seed, and one for each
    // exact-table read's synthetic region.
    size_t region_total = 0;
    for (int l = 0; l < nseq; l++) {
        if (fast_local.fast[l]) { region_total += 1; continue; }
        for (size_t j = 0; j < chain_ar[l].n; j++) region_total += chain_ar[l].a[j].n;
    }
    mem_alnreg_t *region_next = region_scratch_reserve(region_total);

    // uint64_t timUP = __rdtsc();
    for (int l=0; l<nseq; l++)
    {
        int max = 0;
        const uint8_t *rseq = 0;

        uint32_t *srtg = srtgg;
        lim_g[l+1] = 0;

        const uint8_t *query = (uint8_t *) seq_[l].seq;
        int l_query = seq_[l].l_seq;

        mem_chain_v *chn = &chain_ar[l];
        mem_alnreg_v *av = &av_v[l];  // alignment
        mem_chain_t *c;

        _mm_prefetch((const char*) query, _MM_HINT_NTA);

        // aln mem allocation
        // Shared staging: the reversed query, the forward query and each
        // chain's reversed and forward reference windows are written once.
        // A task's bytes are a suffix of one of them, so every task sees the
        // same len1/len2 bytes as with a private copy.
        int64_t left_query_base = -1, right_query_base = -1;
        if (fast_local.fast[l]) {
            av->a = region_next++;
            av->m = av->n = 1;
            av->a[0] = fast_region[l];
            continue;
        }
        av->m = 0;
        for (int j=0; j<chn->n; j++) {
            c = &chn->a[j]; av->m += c->n;
        }
        av->a = region_next;
        region_next += av->m;

        // aln mem allocation ends
        for (int j=0; j<chn->n; j++)
        {
            c = &chn->a[j];
            assert(c->seqid == l);

            int64_t tmp = 0;
            if (c->n == 0) continue;

            _mm_prefetch((const char*) (srtg + spos + 64), _MM_HINT_NTA);
            _mm_prefetch((const char*) (lim_g), _MM_HINT_NTA);

            // get the max possible span
            rmax[0] = l_pac<<1; rmax[1] = 0;

            for (int i = 0; i < c->n; ++i) {
                int64_t b, e;
                const mem_seed_t *t = &c->seeds[i];
                b = t->rbeg - (t->qbeg + cal_max_gap(opt, t->qbeg));
                e = t->rbeg + t->len + ((l_query - t->qbeg - t->len) +
                                        cal_max_gap(opt, l_query - t->qbeg - t->len));

                tmp = rmax[0];
                rmax[0] = tmp < b? rmax[0] : b;
                rmax[1] = (rmax[1] > e)? rmax[1] : e;
                if (t->len > max) max = t->len;
            }

            rmax[0] = rmax[0] > 0? rmax[0] : 0;
            rmax[1] = rmax[1] < l_pac<<1? rmax[1] : l_pac<<1;
            if (rmax[0] < l_pac && l_pac < rmax[1])
            {
                if (c->seeds[0].rbeg < l_pac) rmax[1] = l_pac;
                else rmax[0] = l_pac;
            }

            /* retrieve the reference sequence */
            {
                int rid = 0;
                // free rseq
                rseq = bns_fetch_seq_v2(bns, pac, &rmax[0],
                                        c->seeds[0].rbeg,
                                        &rmax[1], &rid, ref_string,
                                        (uint8_t*) seqPairArrayAux);
                assert(c->rid == rid);
            }

            if (rseq) _mm_prefetch((const char*) rseq, _MM_HINT_NTA);

            // Reference windows shared by this chain's tasks: reversed
            // [rmax0, left_end) and forward [right_begin, rmax1).
            int64_t left_end = -1, right_begin = INT64_MAX;
            bool shared_ok = true;
            for (int i = 0; i < c->n; ++i) {
                const mem_seed_t *t = &c->seeds[i];
                if (t->qbeg) {
                    if (t->rbeg < rmax[0] || t->rbeg > rmax[1]) shared_ok = false;
                    left_end = left_end > t->rbeg ? left_end : t->rbeg;
                }
                if (t->qbeg + t->len != l_query) {
                    const int64_t b = t->rbeg + t->len;
                    if (b < rmax[0] || b > rmax[1]) shared_ok = false;
                    right_begin = right_begin < b ? right_begin : b;
                }
            }
            int64_t left_ref_base = -1, right_ref_base = -1;
            if (shared_ok && left_end >= 0) {
                const int64_t n = left_end - rmax[0];
                left_ref_base = leftRefOffset;
                leftRefOffset = bsw_buffer_end(leftRefOffset, n);
                bsw_grow_buffers(seqBufLeftRef, seqBufRightRef, *wsize_buf_ref, leftRefOffset);
                mmc->seqBufLeftRef[tid*CACHE_LINE] = seqBufLeftRef;
                mmc->seqBufRightRef[tid*CACHE_LINE] = seqBufRightRef;
                uint8_t *rs = seqBufLeftRef + left_ref_base;
                if (rseq) {
                    for (int64_t i = 0; i < n; ++i) rs[i] = rseq[n - 1 - i];
                } else {
                    pac_aln::fill<true>(pac, l_pac, rmax[0], left_end, rs);
                }
            }
            if (shared_ok && right_begin != INT64_MAX) {
                const int64_t n = rmax[1] - right_begin;
                right_ref_base = rightRefOffset;
                rightRefOffset = bsw_buffer_end(rightRefOffset, n);
                bsw_grow_buffers(seqBufLeftRef, seqBufRightRef, *wsize_buf_ref, rightRefOffset);
                mmc->seqBufLeftRef[tid*CACHE_LINE] = seqBufLeftRef;
                mmc->seqBufRightRef[tid*CACHE_LINE] = seqBufRightRef;
                uint8_t *rs = seqBufRightRef + right_ref_base;
                if (rseq) {
                    std::memcpy(rs, rseq + (right_begin - rmax[0]), n);
                } else {
                    pac_aln::fill<false>(pac, l_pac, right_begin, rmax[1], rs);
                }
            }
            // _mm_prefetch((const char*) rseq + 64, _MM_HINT_NTA);

            // assert(c->n < MAX_SEEDS_PER_READ);  // temp
            if (c->n > srt_size) {
                srt_size = mech_add(size_t(c->n), 10);
                srt = (uint64_t *) scratch.sort_one.reserve_elements(srt_size, sizeof(uint64_t));
            }

            for (int i = 0; i < c->n; ++i)
                srt[i] = (uint64_t)c->seeds[i].score<<32 | i;

            if (c->n > 1)
                ks_introsort_64(c->n, srt);

            // Preserve every seed collected earlier in this block. Capacity
            // belongs to the worker and can exceed this block's initial size.
            srtgg = (uint32_t *) scratch.sorted.reserve_elements(
                mech_add(spos, size_t(c->n)), sizeof(uint32_t), spos);
            srtg = srtgg;

            for (int i = 0; i < c->n; ++i)
                srtg[spos++] = srt[i];

            lim_g[l+1] += c->n;

            // uint64_t tim = __rdtsc();
            for (int k=c->n-1; k >= 0; k--)
            {
                s = &c->seeds[(uint32_t)srt[k]];
                if (s->len < seed_len_min) seed_len_min = s->len;

                mem_alnreg_t *a;
                // a = kv_pushp(mem_alnreg_t, *av);
                a = &av->a[av->n++];
                memset(a, 0, sizeof(mem_alnreg_t));

                s->aln = av->n-1;

                a->w = opt->w;
                a->score = a->truesc = -1;
                a->rid = c->rid;
                a->frac_rep = c->frac_rep;
                a->seedlen0 = s->len;
                a->c = c; //ptr
                a->rb = a->qb = a->re = a->qe = H0_;

                tprof[PE19][tid] ++;

                int flag = 0;
                std::pair<int, int> pr;
                if (s->qbeg)  // left extension
                {
                    SeqPair sp;
                    sp.h0 = s->len * opt->a;
                    sp.seqid = c->seqid;
                    sp.regid = av->n - 1;

                    if (numPairsLeft >= *wsize_pair) {
                        fprintf(stderr, "[0000][%0.4d] Re-allocating seqPairArrays, in Left\n", tid);
                        *wsize_pair +=  1024;
                        // assert(*wsize_pair > numPairsLeft);
                        *wsize_pair += numPairsLeft + 1024;
                        seqPairArrayAux = (SeqPair *) realloc(seqPairArrayAux,
                                                              (*wsize_pair + MAX_LINE_LEN)
                                                              * sizeof(SeqPair));
                        if (!seqPairArrayAux) err_fatal_simple("out of memory growing auxiliary BSW pairs");
                        mmc->seqPairArrayAux[tid] = seqPairArrayAux;
                        seqPairArrayLeft128 = (SeqPair *) realloc(seqPairArrayLeft128,
                                                                  (*wsize_pair + MAX_LINE_LEN)
                                                                  * sizeof(SeqPair));
                        if (!seqPairArrayLeft128) err_fatal_simple("out of memory growing left BSW pairs");
                        mmc->seqPairArrayLeft128[tid] = seqPairArrayLeft128;
                        seqPairArrayRight128 = (SeqPair *) realloc(seqPairArrayRight128,
                                                                   (*wsize_pair + MAX_LINE_LEN)
                                                                   * sizeof(SeqPair));
                        if (!seqPairArrayRight128) err_fatal_simple("out of memory growing right BSW pairs");
                        mmc->seqPairArrayRight128[tid] = seqPairArrayRight128;
                    }


                    tmp = s->rbeg - rmax[0];
                    if (left_ref_base >= 0) {
                        if (left_query_base < 0) {
                            left_query_base = leftQerOffset;
                            leftQerOffset = bsw_buffer_end(leftQerOffset, l_query);
                            bsw_grow_buffers(seqBufLeftQer, seqBufRightQer, *wsize_buf_qer, leftQerOffset);
                            mmc->seqBufLeftQer[tid*CACHE_LINE] = seqBufLeftQer;
                            mmc->seqBufRightQer[tid*CACHE_LINE] = seqBufRightQer;
                            uint8_t *qs = seqBufLeftQer + left_query_base;
                            for (int i = 0; i < l_query; ++i) qs[i] = query[l_query - 1 - i];
                        }
                        sp.idq = bsw_buffer_end(left_query_base, l_query - s->qbeg);
                        sp.idr = bsw_buffer_end(left_ref_base, left_end - s->rbeg);
                    } else {
                    sp.idq = leftQerOffset;
                    sp.idr = leftRefOffset;

                    leftQerOffset = bsw_buffer_end(leftQerOffset, s->qbeg);
                    bsw_grow_buffers(seqBufLeftQer, seqBufRightQer, *wsize_buf_qer, leftQerOffset);
                    mmc->seqBufLeftQer[tid*CACHE_LINE] = seqBufLeftQer;
                    mmc->seqBufRightQer[tid*CACHE_LINE] = seqBufRightQer;

                    uint8_t *qs = seqBufLeftQer + sp.idq;
                    for (int i = 0; i < s->qbeg; ++i) qs[i] = query[s->qbeg - 1 - i];

                    tmp = s->rbeg - rmax[0];
                    leftRefOffset = bsw_buffer_end(leftRefOffset, tmp);
                    bsw_grow_buffers(seqBufLeftRef, seqBufRightRef, *wsize_buf_ref, leftRefOffset);
                    mmc->seqBufLeftRef[tid*CACHE_LINE] = seqBufLeftRef;
                    mmc->seqBufRightRef[tid*CACHE_LINE] = seqBufRightRef;

                    uint8_t *rs = seqBufLeftRef + sp.idr;
                    if (rseq) {
                        for (int64_t i = 0; i < tmp; ++i) rs[i] = rseq[tmp - 1 - i];
                    } else {
                        pac_aln::fill<true>(pac, l_pac, rmax[0], s->rbeg, rs);
                    }
                    }

                    sp.len2 = s->qbeg;
                    sp.len1 = tmp;
                    int minval = sp.h0 + min_(sp.len1, sp.len2) * opt->a;

                    if (sp.len1 < MAX_SEQ_LEN8 && sp.len2 < MAX_SEQ_LEN8 && minval < MAX_SEQ_LEN8) {
                        numPairsLeft128++;
                    }
                    else if (sp.len1 < MAX_SEQ_LEN16 && sp.len2 < MAX_SEQ_LEN16 && minval < MAX_SEQ_LEN16){
                        numPairsLeft16++;
                    }
                    else {
                        numPairsLeft1++;
                    }

                    seqPairArrayLeft128[numPairsLeft] = sp;
                    numPairsLeft ++;
                    a->qb = s->qbeg; a->rb = s->rbeg;
                }
                else
                {
                    flag = 1;
                    a->score = a->truesc = s->len * opt->a, a->qb = 0, a->rb = s->rbeg;
                }

                if (s->qbeg + s->len != l_query)  // right extension
                {
                    int64_t qe = s->qbeg + s->len;
                    int64_t re = s->rbeg + s->len - rmax[0];
                    assert(re >= 0);
                    SeqPair sp;

                    sp.h0 = H0_; //random number
                    sp.seqid = c->seqid;
                    sp.regid = av->n - 1;

                    if (numPairsRight >= *wsize_pair)
                    {
                        fprintf(stderr, "[0000] [%0.4d] Re-allocating seqPairArrays Right\n", tid);
                        *wsize_pair += 1024;
                        // assert(*wsize_pair > numPairsRight);
                        *wsize_pair += numPairsLeft + 1024;
                        seqPairArrayAux = (SeqPair *) realloc(seqPairArrayAux,
                                                              (*wsize_pair + MAX_LINE_LEN)
                                                              * sizeof(SeqPair));
                        if (!seqPairArrayAux) err_fatal_simple("out of memory growing auxiliary BSW pairs");
                        mmc->seqPairArrayAux[tid] = seqPairArrayAux;
                        seqPairArrayLeft128 = (SeqPair *) realloc(seqPairArrayLeft128,
                                                                  (*wsize_pair + MAX_LINE_LEN)
                                                                  * sizeof(SeqPair));
                        if (!seqPairArrayLeft128) err_fatal_simple("out of memory growing left BSW pairs");
                        mmc->seqPairArrayLeft128[tid] = seqPairArrayLeft128;
                        seqPairArrayRight128 = (SeqPair *) realloc(seqPairArrayRight128,
                                                                   (*wsize_pair + MAX_LINE_LEN)
                                                                   * sizeof(SeqPair));
                        if (!seqPairArrayRight128) err_fatal_simple("out of memory growing right BSW pairs");
                        mmc->seqPairArrayRight128[tid] = seqPairArrayRight128;
                    }

                    sp.len2 = l_query - qe;
                    sp.len1 = rmax[1] - rmax[0] - re;

                    if (right_ref_base >= 0) {
                        if (right_query_base < 0) {
                            right_query_base = rightQerOffset;
                            rightQerOffset = bsw_buffer_end(rightQerOffset, l_query);
                            bsw_grow_buffers(seqBufLeftQer, seqBufRightQer, *wsize_buf_qer, rightQerOffset);
                            mmc->seqBufLeftQer[tid*CACHE_LINE] = seqBufLeftQer;
                            mmc->seqBufRightQer[tid*CACHE_LINE] = seqBufRightQer;
                            std::memcpy(seqBufRightQer + right_query_base, query, l_query);
                        }
                        sp.idq = bsw_buffer_end(right_query_base, qe);
                        sp.idr = bsw_buffer_end(right_ref_base, rmax[0] + re - right_begin);
                        tprof[PE23][tid] += sp.len1 + sp.len2;
                    } else {
                    sp.idq = rightQerOffset;
                    sp.idr = rightRefOffset;

                    rightQerOffset = bsw_buffer_end(rightQerOffset, sp.len2);
                    bsw_grow_buffers(seqBufLeftQer, seqBufRightQer, *wsize_buf_qer, rightQerOffset);
                    mmc->seqBufLeftQer[tid*CACHE_LINE] = seqBufLeftQer;
                    mmc->seqBufRightQer[tid*CACHE_LINE] = seqBufRightQer;

                    rightRefOffset = bsw_buffer_end(rightRefOffset, sp.len1);
                    bsw_grow_buffers(seqBufLeftRef, seqBufRightRef, *wsize_buf_ref, rightRefOffset);
                    mmc->seqBufLeftRef[tid*CACHE_LINE] = seqBufLeftRef;
                    mmc->seqBufRightRef[tid*CACHE_LINE] = seqBufRightRef;

                    tprof[PE23][tid] += sp.len1 + sp.len2;

                    uint8_t *qs = seqBufRightQer + sp.idq;
                    uint8_t *rs = seqBufRightRef + sp.idr;

                    for (int i = 0; i < sp.len2; ++i) qs[i] = query[qe + i];

                    if (rseq) {
                        for (int i = 0; i < sp.len1; ++i) rs[i] = rseq[re + i];
                    } else {
                        pac_aln::fill<false>(pac, l_pac, rmax[0] + re, rmax[1], rs);
                    }
                    }

                    int minval = sp.h0 + min_(sp.len1, sp.len2) * opt->a;

                    if (sp.len1 < MAX_SEQ_LEN8 && sp.len2 < MAX_SEQ_LEN8 && minval < MAX_SEQ_LEN8) {
                        numPairsRight128++;
                    }
                    else if(sp.len1 < MAX_SEQ_LEN16 && sp.len2 < MAX_SEQ_LEN16 && minval < MAX_SEQ_LEN16) {
                        numPairsRight16++;
                    }
                    else {
                        numPairsRight1++;
                    }
                    seqPairArrayRight128[numPairsRight] = sp;
                    numPairsRight ++;
                    a->qe = qe; a->re = rmax[0] + re;
                }
                else
                {
                    a->qe = l_query, a->re = s->rbeg + s->len;
                    // seedcov business, this "if" block should be redundant, check and remove.
                    if (a->rb != H0_ && a->qb != H0_)
                    {
                        int i;
                        for (i = 0, a->seedcov = 0; i < c->n; ++i)
                        {
                            const mem_seed_t *t = &c->seeds[i];
                            if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                                t->rbeg >= a->rb && t->rbeg + t->len <= a->re) // seed fully contained
                                a->seedcov += t->len;
                        }
                    }
                }
            }
            // tprof[MEM_ALN2_DOWN1][tid] += __rdtsc() - tim;
        }
    }
    // tprof[MEM_ALN2_UP][tid] += __rdtsc() - timUP;


    // Regrouping (chain heads, task order) only where every task is proven
    // free of signed wraps (bsw_params_no_wrap); otherwise this
    // block runs the stock schedule and order.
    // Regrouped extension (task order, padding, chain heads) is exact only for
    // lanes that pass the lane-independence certificate, which holds under
    // default scoring. Every kernel call of a regrouped block checks X on its
    // lanes at that call's band; if any lane fails, the block is restored and
    // extended again with the stock schedule.
    const bool default_scoring = opt->a == 1 && opt->b == 4 && opt->o_del == 6 && opt->e_del == 1 &&
        opt->o_ins == 6 && opt->e_ins == 1 && opt->pen_clip5 == 5 && opt->pen_clip3 == 5;
    bool regroup = bsw_regroup_enabled() &&
                       default_scoring && !exact_table::local().force_stock &&
                       // the certificate's band domain: w >= 1 through every band retry
                       opt->w >= 1 && ((int64_t)opt->w << (MAX_BAND_TRY - 1)) <= 32767 &&
                       bsw_params_no_wrap(opt) && seed_len_min >= opt->min_seed_len;
    bool regroup_uncertified = false;
    int checked_calls = 0, checked_live_calls = 0;
    // Exact-read table builder: with BWAOPT_EXACT_TABLE_CERT_LOG=<path>, the
    // name of every read with an extension lane that fails the lane certificate (in
    // any kernel call, at that call's band) is appended to <path>. The
    // builder marks those reads ineligible, so every table entry comes from
    // a read whose extension outputs do not depend on its batch.
    // The log starts with the run's options fingerprint and reference hash,
    // and ends with "#complete" when the aligner exits normally; the builder
    // applies a log only after that line is present.
    static FILE *const cert_log = [&] {
        const char *path = getenv("BWAOPT_EXACT_TABLE_CERT_LOG");
        if (!path || !*path) return (FILE *)nullptr;
        FILE *f = fopen(path, "a");
        if (!f) { fprintf(stderr, "cannot open BWAOPT_EXACT_TABLE_CERT_LOG %s\n", path); exit(EXIT_FAILURE); }
        fprintf(f, "#options=%s\n#pac_hash=%s\n", exact_table::options_fingerprint(opt).c_str(),
                exact_table::pac_hash(pac, bns->l_pac).c_str());
        fflush(f);
        exact_table::cert_log_file() = f;   // main_mem closes it with "#complete" on success
        return f;
    }();
    // Test hook: report every lane as failing the certificate.
    static const bool cert_fail_test = [] {
        const char *e = getenv("BWAOPT_EXACT_TABLE_CERT_TEST");
        return e && strcmp(e, "1") == 0;
    }();
    static pthread_mutex_t cert_log_lock = PTHREAD_MUTEX_INITIALIZER;
    auto table_certify = [&](const SeqPair *p, int n, int bits, int w, const uint8_t *ref, const uint8_t *qer) {
        if (!cert_log) return;
        static thread_local lane_x::LaneGuardScratch scratch_t;
        const bool scoring = default_scoring;
        for (int k = 0; k < n; ++k)
            if (cert_fail_test || !scoring ||
                !lane_x::lane_guard(bits, w, opt->zdrop, p[k].len1, p[k].len2, p[k].h0,
                                                ref + p[k].idr, qer + p[k].idq, scratch_t)) {
                pthread_mutex_lock(&cert_log_lock);
                fprintf(cert_log, "%s\n", seq_[p[k].seqid].name);
                fflush(cert_log);
                pthread_mutex_unlock(&cert_log_lock);
            }
    };
    bool in_skip_rerun = false;
    auto regroup_certified = [&](const SeqPair *p, int n, int bits, int w, const uint8_t *ref,
                                 const uint8_t *qer) {
        if (!regroup && !any_fast) return true;
        // Test hook: treat every regrouped block as uncertified (exercises the rerun).
        // Test hook: BWAOPT_BSW_REGROUP_RERUN_TEST=N fails the N-th checked
        // kernel call of each regrouped block (1 = the first).
        static const int force_rerun = [] {
            const char *e = getenv("BWAOPT_BSW_REGROUP_RERUN_TEST");
            return e ? atoi(e) : 0;
        }();
        // Test hook: BWAOPT_BSW_REGROUP_RERUN_LIVE_TEST=N fails the N-th checked call
        // with live tasks, counted only in schedule round BWAOPT_BSW_REGROUP_RERUN_LIVE_ROUND
        // when that is set (0 or 1).
        static const int force_live = [] {
            const char *e = getenv("BWAOPT_BSW_REGROUP_RERUN_LIVE_TEST"); return e ? atoi(e) : 0;
        }();
        static const int force_live_round = [] {
            const char *e = getenv("BWAOPT_BSW_REGROUP_RERUN_LIVE_ROUND"); return e ? atoi(e) : -100;
        }();
        // Every injection is recorded: checked-call number, round, side, width, band try, live tasks.
        auto record = [&](const char *what, int call) {
            fprintf(stderr, "[BSW] injection %s: call %d, round %d, side %s, width %d, band try %d, live tasks %d\n",
                    what, call, bsw_sched_round, ref == seqBufLeftRef ? "left" : "right", bits,
                    w == opt->w ? 0 : 1, n);
        };
        ++checked_calls;
        if (force_rerun > 0 && checked_calls == force_rerun) {
            bsw_path_cnt[BSWP_INJ_CERT]++;
            if (n > 0) bsw_path_cnt[BSWP_INJ_CERT_LIVE]++;
            record("certificate", checked_calls);
            regroup_uncertified = true;
            return false;
        }
        if (force_live > 0 && n > 0 && (force_live_round == -100 || force_live_round == bsw_sched_round) &&
            ++checked_live_calls == force_live) {
            bsw_path_cnt[BSWP_INJ_CERT]++;
            bsw_path_cnt[BSWP_INJ_CERT_LIVE]++;
            record("certificate", checked_calls);
            regroup_uncertified = true;
            return false;
        }
        // Test hook: BWAOPT_BSW_RERUN_CERT_FAIL_TEST=1 fails the first checked call
        // of the stock rerun after a skipped kept seed (only checked with table reads).
        static const bool rerun_cert_fail = [] {
            const char *e = getenv("BWAOPT_BSW_RERUN_CERT_FAIL_TEST"); return e && e[0] == '1';
        }();
        if (rerun_cert_fail && in_skip_rerun && n > 0) {
            bsw_path_cnt[BSWP_INJ_RERUN_CERT]++;
            record("inside skipped-kept rerun", checked_calls);
            in_skip_rerun = false; regroup_uncertified = true; return false;
        }
        static thread_local lane_x::LaneGuardScratch scratch_x;
        for (int k = 0; k < n; ++k)
            if (!lane_x::lane_guard(bits, w, opt->zdrop, p[k].len1, p[k].len2, p[k].h0,
                                    ref + p[k].idr, qer + p[k].idq, scratch_x)) {
                regroup_uncertified = true;
                return false;
            }
        return true;
    };
    // Left and right extension of the tasks in seqPairArrayLeft128[0, numPairsLeft)
    // and seqPairArrayRight128[0, numPairsRight) (the stock code, unchanged).
#if !__AVX512BW__
    std::optional<BandedPairWiseSW> bswStockL, bswStockR;
#endif
    auto bsw_extend = [&](int numPairsLeft, int numPairsRight) {
    if (regroup_uncertified) return;   // the block is extended again with the stock schedule
    // One histogram per worker thread; every sort clears the buckets it reads.
    int32_t *hist = bsw_sort_hist();

    /* Sorting based score is required as that affects the use of SIMD lanes */
    sortPairsLenExt(seqPairArrayLeft128, numPairsLeft, seqPairArrayAux, hist,
                    numPairsLeft128, numPairsLeft16, numPairsLeft1, opt->a);
    assert(numPairsLeft == (numPairsLeft128 + numPairsLeft16 + numPairsLeft1));


    // SWA
    // uint64_t timL = __rdtsc();
    int nthreads = 1;

    // Now, process all the collected seq-pairs
    // First, left alignment, move out these calls
#if __AVX512BW__
    BandedPairWiseSW &bswLeft = bsw_get(mmc, tid, 0, opt);    // stock: constructed here per call
    BandedPairWiseSW &bswRight = bsw_get(mmc, tid, 1, opt);
    // Test hook BWAOPT_BSW_POISON_TEST=1: before any kernel call of the block,
    // overwrite everything a call could read from earlier calls (task arrays
    // past the live counts, the auxiliary array, the kernels' scratch rows).
    // Under canonical padding the output must not change.
    {
        static const bool poison = [] { const char *e = getenv("BWAOPT_BSW_POISON_TEST"); return e && e[0] == '1'; }();
        if (poison) {
            bsw_path_cnt[BSWP_POISON]++;
            const size_t cap = (size_t)*wsize_pair + MAX_LINE_LEN;
            const uint8_t v = (uint8_t)(0x5b + 37 * (numPairsLeft + numPairsRight));
            memset((void *)(seqPairArrayLeft128 + numPairsLeft), v, (cap - numPairsLeft) * sizeof(SeqPair));
            memset((void *)(seqPairArrayRight128 + numPairsRight), v ^ 0xff, (cap - numPairsRight) * sizeof(SeqPair));
            memset((void *)seqPairArrayAux, v ^ 0x3c, cap * sizeof(SeqPair));
            bswLeft.poison_scratch(v); bswRight.poison_scratch(v ^ 0x55);
        }
    }
#else
    // Other ISAs: stock construction point; the objects live until the
    // function returns, as stock's locals (bsw_stock_objs below).
    bswStockL.reset(); bswStockR.reset();
    bswStockL.emplace(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, opt->zdrop,
                      opt->pen_clip5, opt->mat, opt->a, opt->b, nthreads);
    bswStockR.emplace(opt->o_del, opt->e_del, opt->o_ins, opt->e_ins, opt->zdrop,
                      opt->pen_clip3, opt->mat, opt->a, opt->b, nthreads);
    BandedPairWiseSW &bswLeft = *bswStockL;
    BandedPairWiseSW &bswRight = *bswStockR;
#endif

    int i;
    // Left
    SeqPair *pair_ar = seqPairArrayLeft128 + numPairsLeft128 + numPairsLeft16;
    SeqPair *pair_ar_aux = seqPairArrayAux;
    int nump = numPairsLeft1;

    // scalar
    for ( i=0; i<MAX_BAND_TRY; i++)
    {
        bsw_band_try = i;   // counters only
        int32_t w = opt->w << i;
        // uint64_t tim = __rdtsc();
        bswLeft.scalarBandedSWAWrapper(pair_ar,
                                       seqBufLeftRef,
                                       seqBufLeftQer,
                                       nump,
                                       nthreads,
                                       w);
        // tprof[PE5][tid] += nump;
        // tprof[PE6][tid] ++;
        // tprof[MEM_ALN2_B][tid] += __rdtsc() - tim;

        int num = 0;
        for (int l=0; l<nump; l++)
        {
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev
            int prev = a->score;
            a->score = sp->score;

            if (a->score == prev || sp->max_off < (w >> 1) + (w >> 2) ||
                i+1 == MAX_BAND_TRY)
            {
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip5) {
                    a->qb -= sp->qle; a->rb -= sp->tle;
                    a->truesc = a->score;
                } else {
                    a->qb = 0; a->rb -= sp->gtle;
                    a->truesc = sp->gscore;
                }

                a->w = max_(a->w, w);
                if (a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i){
                        const mem_seed_t *t = &(a->c->seeds[i]);
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }

            } else {
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }


    //****************** Left - vector int16 ***********************
    assert(numPairsLeft == (numPairsLeft128 + numPairsLeft16 + numPairsLeft1));

    pair_ar = seqPairArrayLeft128 + numPairsLeft128;
    pair_ar_aux = seqPairArrayAux;

    nump = numPairsLeft16;
    for ( i=0; i<MAX_BAND_TRY; i++)
    {
        bsw_band_try = i;   // counters only
        int32_t w = opt->w << i;
        // int64_t tim = __rdtsc();
#if ((!__AVX512BW__) && (!__AVX2__) && (!__SSE2__))
        bswLeft.scalarBandedSWAWrapper(pair_ar, seqBufLeftRef, seqBufLeftQer, nump, nthreads, w);
#else
        if (!regroup_certified(pair_ar, nump, 16, w, seqBufLeftRef, seqBufLeftQer)) return;
        table_certify(pair_ar, nump, 16, w, seqBufLeftRef, seqBufLeftQer);
        sortPairsQlen(pair_ar, nump, seqPairArrayAux, hist, regroup);
        bswLeft.getScores16(pair_ar,
                            seqBufLeftRef,
                            seqBufLeftQer,
                            nump,
                            nthreads,
                            w);
#endif

        tprof[PE5][tid] += nump;
        tprof[PE6][tid] ++;
        // tprof[MEM_ALN2_B][tid] += __rdtsc() - tim;

        int num = 0;
        for (int l=0; l<nump; l++)
        {
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev

            int prev = a->score;
            a->score = sp->score;


            if (a->score == prev || sp->max_off < (w >> 1) + (w >> 2) ||
                i+1 == MAX_BAND_TRY)
            {
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip5) {
                    a->qb -= sp->qle; a->rb -= sp->tle;
                    a->truesc = a->score;
                } else {
                    a->qb = 0; a->rb -= sp->gtle;
                    a->truesc = sp->gscore;
                }

                a->w = max_(a->w, w);
                if (a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i){
                        const mem_seed_t *t = &(a->c->seeds[i]);
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }

    //****************** Left - vector int8 ***********************
    pair_ar = seqPairArrayLeft128;
    pair_ar_aux = seqPairArrayAux;

    nump = numPairsLeft128;
    for ( i=0; i<MAX_BAND_TRY; i++)
    {
        bsw_band_try = i;   // counters only
        int32_t w = opt->w << i;
        // int64_t tim = __rdtsc();

#if ((!__AVX512BW__) && (!__AVX2__) && (!__SSE2__))
        bswLeft.scalarBandedSWAWrapper(pair_ar, seqBufLeftRef, seqBufLeftQer, nump, nthreads, w);
#else
        if (!regroup_certified(pair_ar, nump, 8, w, seqBufLeftRef, seqBufLeftQer)) return;
        table_certify(pair_ar, nump, 8, w, seqBufLeftRef, seqBufLeftQer);
        sortPairsQlen(pair_ar, nump, seqPairArrayAux, hist, regroup);
        bswLeft.getScores8(pair_ar,
                           seqBufLeftRef,
                           seqBufLeftQer,
                           nump,
                           nthreads,
                           w);
#endif

        tprof[PE1][tid] += nump;
        tprof[PE2][tid] ++;
        // tprof[MEM_ALN2_D][tid] += __rdtsc() - tim;

        int num = 0;
        for (int l=0; l<nump; l++)
        {
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev

            int prev = a->score;
            a->score = sp->score;

            if (a->score == prev || sp->max_off < (w >> 1) + (w >> 2) ||
                i+1 == MAX_BAND_TRY)
            {
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip5) {
                    a->qb -= sp->qle; a->rb -= sp->tle;
                    a->truesc = a->score;
                } else {
                    a->qb = 0; a->rb -= sp->gtle;
                    a->truesc = sp->gscore;
                }

                a->w = max_(a->w, w);
                if (a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i){
                        const mem_seed_t *t = &(a->c->seeds[i]);
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }

    // tprof[CLEFT][tid] += __rdtsc() - timL;

    // uint64_t timR = __rdtsc();
    // **********************************************************
    // Right, scalar
    for (int l=0; l<numPairsRight; l++) {
        mem_alnreg_t *a;
        SeqPair *sp = &seqPairArrayRight128[l];
        a = &(av_v[sp->seqid].a[sp->regid]); // prev
        sp->h0 = a->score;
    }

    sortPairsLenExt(seqPairArrayRight128, numPairsRight, seqPairArrayAux,
                    hist, numPairsRight128, numPairsRight16, numPairsRight1, opt->a);

    assert(numPairsRight == (numPairsRight128 + numPairsRight16 + numPairsRight1));

    pair_ar = seqPairArrayRight128 + numPairsRight128 + numPairsRight16;
    pair_ar_aux = seqPairArrayAux;
    nump = numPairsRight1;

    for ( i=0; i<MAX_BAND_TRY; i++)
    {
        bsw_band_try = i;   // counters only
        int32_t w = opt->w << i;
        // tim = __rdtsc();
        bswRight.scalarBandedSWAWrapper(pair_ar,
                        seqBufRightRef,
                        seqBufRightQer,
                        nump,
                        nthreads,
                        w);
        // tprof[PE7][tid] += nump;
        // tprof[PE8][tid] ++;
        // tprof[MEM_ALN2_C][tid] += __rdtsc() - tim;
        int num = 0;

        for (int l=0; l<nump; l++)
        {
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev
            int prev = a->score;
            a->score = sp->score;

            // no further banding
            if (a->score == prev || sp->max_off < (w >> 1) + (w >> 2) ||
                i+1 == MAX_BAND_TRY)
            {
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip3) {
                    a->qe += sp->qle, a->re += sp->tle;
                    a->truesc += a->score - sp->h0;
                } else {
                    int l_query = seq_[sp->seqid].l_seq;
                    a->qe = l_query, a->re += sp->gtle;
                    a->truesc += sp->gscore - sp->h0;
                }
                a->w = max_(a->w, w);
                if (a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i) {
                        const mem_seed_t *t = &a->c->seeds[i];
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }

    // ************************* Right - vector int16 **********************
    pair_ar = seqPairArrayRight128 + numPairsRight128;
    pair_ar_aux = seqPairArrayAux;
    nump = numPairsRight16;

    for ( i=0; i<MAX_BAND_TRY; i++)
    {
        bsw_band_try = i;   // counters only
        int32_t w = opt->w << i;
        // uint64_t tim = __rdtsc();
#if ((!__AVX512BW__) && (!__AVX2__) && (!__SSE2__))
        bswRight.scalarBandedSWAWrapper(pair_ar, seqBufRightRef, seqBufRightQer, nump, nthreads, w);
#else
        if (!regroup_certified(pair_ar, nump, 16, w, seqBufRightRef, seqBufRightQer)) return;
        table_certify(pair_ar, nump, 16, w, seqBufRightRef, seqBufRightQer);
        sortPairsQlen(pair_ar, nump, seqPairArrayAux, hist, regroup);
        bswRight.getScores16(pair_ar,
                             seqBufRightRef,
                             seqBufRightQer,
                             nump,
                             nthreads,
                             w);
#endif

        tprof[PE7][tid] += nump;
        tprof[PE8][tid] ++;
        // tprof[MEM_ALN2_C][tid] += __rdtsc() - tim;

        int num = 0;

        for (int l=0; l<nump; l++)
        {
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev
            //OutScore *o = outScoreArray + l;
            int prev = a->score;
            a->score = sp->score;

            // no further banding
            if (a->score == prev || sp->max_off < (w >> 1) + (w >> 2) ||
                i+1 == MAX_BAND_TRY)
            {
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip3) {
                    a->qe += sp->qle, a->re += sp->tle;
                    a->truesc += a->score - sp->h0;
                } else {
                    int l_query = seq_[sp->seqid].l_seq;
                    a->qe = l_query, a->re += sp->gtle;
                    a->truesc += sp->gscore - sp->h0;
                }
                a->w = max_(a->w, w);
                if (a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i) {
                        const mem_seed_t *t = &a->c->seeds[i];
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }


    // ************************* Right, vector int8 **********************
    pair_ar = seqPairArrayRight128;
    pair_ar_aux = seqPairArrayAux;
    nump = numPairsRight128;

    for ( i=0; i<MAX_BAND_TRY; i++)
    {
        bsw_band_try = i;   // counters only
        int32_t w = opt->w << i;
        // uint64_t tim = __rdtsc();

#if ((!__AVX512BW__) && (!__AVX2__) && (!__SSE2__))
        bswRight.scalarBandedSWAWrapper(pair_ar, seqBufRightRef, seqBufRightQer, nump, nthreads, w);
#else
        if (!regroup_certified(pair_ar, nump, 8, w, seqBufRightRef, seqBufRightQer)) return;
        table_certify(pair_ar, nump, 8, w, seqBufRightRef, seqBufRightQer);
        sortPairsQlen(pair_ar, nump, seqPairArrayAux, hist, regroup);
        bswRight.getScores8(pair_ar,
                            seqBufRightRef,
                            seqBufRightQer,
                            nump,
                            nthreads,
                            w);
#endif

        tprof[PE3][tid] += nump;
        tprof[PE4][tid] ++;
        // tprof[MEM_ALN2_E][tid] += __rdtsc() - tim;
        int num = 0;

        for (int l=0; l<nump; l++)
        {
            mem_alnreg_t *a;
            SeqPair *sp = &pair_ar[l];
            a = &(av_v[sp->seqid].a[sp->regid]); // prev
            //OutScore *o = outScoreArray + l;
            int prev = a->score;
            a->score = sp->score;
            // no further banding
            if (a->score == prev || sp->max_off < (w >> 1) + (w >> 2) ||
                i+1 == MAX_BAND_TRY)
            {
                if (sp->gscore <= 0 || sp->gscore <= a->score - opt->pen_clip3) {
                    a->qe += sp->qle, a->re += sp->tle;
                    a->truesc += a->score - sp->h0;
                } else {
                    int l_query = seq_[sp->seqid].l_seq;
                    a->qe = l_query, a->re += sp->gtle;
                    a->truesc += sp->gscore - sp->h0;
                }
                a->w = max_(a->w, w);
                if (a->rb != H0_ && a->qb != H0_ && a->qe != H0_ && a->re != H0_)
                {
                    int i = 0;
                    for (i = 0, a->seedcov = 0; i < a->c->n; ++i) {
                        const mem_seed_t *t = &a->c->seeds[i];
                        if (t->qbeg >= a->qb && t->qbeg + t->len <= a->qe &&
                            t->rbeg >= a->rb && t->rbeg + t->len <= a->re)
                            a->seedcov += t->len;
                    }
                }
            } else {
                pair_ar_aux[num++] = *sp;
            }
        }
        nump = num;
        SeqPair *tmp = pair_ar;
        pair_ar = pair_ar_aux;
        pair_ar_aux = tmp;
    }

    };

    std::vector<char> lazy_ext;   // lazy extension: extended alignment slots
    // Snapshot of everything a regrouped attempt can change, for the stock rerun.
    // Kept per worker thread: fresh vectors per block cost first-touch page faults.
    thread_local std::vector<mem_alnreg_t> regroup_regions;
    // The task arrays are kept beyond their live counts too: kernel calls read
    // padding descriptors (h0, idq, idr) past a call's count, and band retries
    // and sorting use the auxiliary array. A rerun restores all of it, so the
    // stock schedule starts from the state it would have had at this point.
    thread_local std::vector<SeqPair> regroup_left, regroup_right, regroup_aux;
    const size_t pair_cap = (size_t)*wsize_pair + MAX_LINE_LEN;
    const size_t foot_left = std::min(pair_cap, (size_t)numPairsLeft + 128);
    const size_t foot_right = std::min(pair_cap, (size_t)numPairsRight + 128);
    const size_t foot_aux = std::max(foot_left, foot_right);
    if (regroup) {
        regroup_regions.clear();
        for (int l = 0; l < nseq; l++)
            regroup_regions.insert(regroup_regions.end(), av_v[l].a, av_v[l].a + av_v[l].n);
        regroup_left.assign(seqPairArrayLeft128, seqPairArrayLeft128 + foot_left);
        regroup_right.assign(seqPairArrayRight128, seqPairArrayRight128 + foot_right);
        regroup_aux.assign(seqPairArrayAux, seqPairArrayAux + foot_aux);
    }
    if (bsw_path_report_requested()) bsw_path_report_register();
    int schedule;
    if (!regroup) {
        schedule = BSWP_STOCK;
        bsw_extend(numPairsLeft, numPairsRight);
    } else {
        schedule = BSWP_HEAD;
        lazy_ext = bsw_head_extend(opt, seq_, nseq, chain_ar, av_v, srtgg, lim_g,
                        seqPairArrayLeft128, numPairsLeft, seqPairArrayRight128, numPairsRight, bsw_extend);
    }
    bsw_path_cnt[schedule]++;
    bool block_rerun = regroup_uncertified;
    if (regroup_uncertified && any_fast) {
        fast_local.uncertified = true;   // the caller aligns the block again without the table
        return;
    }
    if (regroup_uncertified && regroup) bsw_path_cnt[BSWP_CERT_RERUN]++;
    if (regroup_uncertified) {
        size_t r = 0;
        for (int l = 0; l < nseq; l++) {
            std::copy(regroup_regions.begin() + r, regroup_regions.begin() + r + av_v[l].n, av_v[l].a);
            r += av_v[l].n;
        }
        std::copy(regroup_left.begin(), regroup_left.end(), seqPairArrayLeft128);
        std::copy(regroup_right.begin(), regroup_right.end(), seqPairArrayRight128);
        std::copy(regroup_aux.begin(), regroup_aux.end(), seqPairArrayAux);
        lazy_ext.clear();
        regroup = false;
        regroup_uncertified = false;
        bsw_extend(numPairsLeft, numPairsRight);
    }
    // tprof[CRIGHT][tid] += __rdtsc() - timR;

    if (numPairsLeft >= *wsize_pair || numPairsRight >= *wsize_pair)
    {   // refine it!
        fprintf(stderr, "Error: Unexpected behaviour!!!\n");
        fprintf(stderr, "Error: assert failed for seqPair size, "
                "numPairsLeft: %d, numPairsRight %d, lim: %d\nExiting.\n",
                numPairsLeft, numPairsRight, *wsize_pair);
        exit(EXIT_FAILURE);
    }
    /* Discard seeds and hence their alignemnts */

    lim_g[0] = 0;
    for (int l=1; l<nseq; l++)
        lim_g[l] += lim_g[l-1];


    // uint64_t tim = __rdtsc();
    int *lim = (int *) calloc(BATCH_SIZE, sizeof(int));
    if (!lim) err_fatal_simple("out of memory allocating BSW region limits");

#if defined(__AVX512BW__)
    // Also with the chain-head schedule: every seed processed before the current one
    // is purged or kept, and a kept seed was extended (otherwise the check
    // after this loop sends the block back to the stock schedule, discarding
    // this pass), so the kept regions are the ones stock scans.
    const bool use_retained_purge = retained_purge::enabled();
#endif
    // With the chain-head schedule the purge loop may keep a seed that
    // was not extended. Then the block is restored from the snapshot taken
    // before extension and extended and purged again with the stock schedule.
    std::vector<uint32_t> lazy_srt;
    std::vector<size_t> lazy_off;
    if (!lazy_ext.empty() && nseq > 0) {
        lazy_srt.assign(srtgg, srtgg + lim_g[nseq - 1] + lim_g[nseq]);
        lazy_off.assign(nseq + 1, 0);
        for (int l = 0; l < nseq; l++) lazy_off[l + 1] = lazy_off[l] + av_v[l].n;
    }
    for (;;) {
    // Set when the loop is about to keep a seed that was not extended: the
    // pass stops there (its placeholder region is never used) and the block
    // is restored and extended again with the stock schedule.
    bool skipped_kept = false;
    for (int l=0; l<nseq && !skipped_kept; l++)
    {
        if (fast_local.fast[l]) continue;   // synthetic region, no seeds staged
        int s_start = 0, s_end = 0;
        uint32_t *srtg = srtgg + lim_g[l];

        int l_query = seq_[l].l_seq;
        mem_chain_v *chn = &chain_ar[l];
        mem_alnreg_v *av = &av_v[l];  // alignment
        mem_chain_t *c;

#if defined(__AVX512BW__)
        retained_purge::Block *kept = use_retained_purge
            ? retained_purge::prepare(scratch.sort_one, av->n, l_query, opt) : nullptr;
        size_t ordinal = 0;
#endif
        for (int j=0; j<chn->n; j++)
        {
            c = &chn->a[j];
            assert(c->seqid == l);

            s_end = s_start + c->n;

            uint32_t *srt2 = srtg + s_start;
            s_start += c->n;

            int k = 0;
            for (k = c->n-1; k >= 0; k--)
            {
                s = &c->seeds[srt2[k]];
                int i = 0;
                int v = 0;
#if defined(__AVX512BW__)
                if (kept && !retained_purge::valid_seed(ordinal, *av, *s, l_query)) kept = nullptr;
                if (kept) {
                    v = lim[l] - retained_purge::contains<true>(kept, lim[l], opt, s, av->a, l_query);
                } else
#endif
                for (i = 0; i < av->n && v < lim[l]; ++i)  // test whether extension has been made before
                {
                    mem_alnreg_t *p = &av->a[i];
                    if (p->qb == -1 && p->qe == -1) {
                        continue;
                    }

                    int64_t rd;
                    int qd, w, max_gap;
                    if (s->rbeg < p->rb || s->rbeg + s->len > p->re || s->qbeg < p->qb
                        || s->qbeg + s->len > p->qe) {
                        v++; continue; // not fully contained
                    }

                    if (s->len - p->seedlen0 > .1 * l_query) { v++; continue;}
                    // qd: distance ahead of the seed on query; rd: on reference
                    qd = s->qbeg - p->qb; rd = s->rbeg - p->rb;
                    // the maximal gap allowed in regions ahead of the seed
                    max_gap = cal_max_gap(opt, qd < rd? qd : rd);
                    w = max_gap < p->w? max_gap : p->w; // bounded by the band width
                    if (qd - rd < w && rd - qd < w) break; // the seed is "around" a previous hit
                    // similar to the previous four lines, but this time we look at the region behind
                    qd = p->qe - (s->qbeg + s->len); rd = p->re - (s->rbeg + s->len);
                    max_gap = cal_max_gap(opt, qd < rd? qd : rd);
                    w = max_gap < p->w? max_gap : p->w;
                    if (qd - rd < w && rd - qd < w) break;

                    v++;
                }

                // the seed is (almost) contained in an existing alignment;
                // further testing is needed to confirm it is not leading
                // to a different aln
                if (v < lim[l])
                {
                    for (v = k + 1; v < c->n; ++v)
                    {
                        const mem_seed_t *t;
                        if (srt2[v] == UINT_MAX) continue;
                        t = &c->seeds[srt2[v]];
                        //if (t->done == H0_) continue;  //check for interferences!!!
                        // only check overlapping if t is long enough;
                        // TODO: more efficient by early stopping
                        if (t->len < s->len * .95) continue;
                        if (s->qbeg <= t->qbeg && s->qbeg + s->len - t->qbeg >= s->len>>2 &&
                            t->qbeg - s->qbeg != t->rbeg - s->rbeg) break;
                        if (t->qbeg <= s->qbeg && t->qbeg + t->len - s->qbeg >= s->len>>2 &&
                            s->qbeg - t->qbeg != s->rbeg - t->rbeg) break;
                    }
                    if (v == c->n) {                  // no overlapping seeds; then skip extension
                        mem_alnreg_t *ar = &(av_v[l].a[s->aln]);
                        ar->qb = ar->qe = -1;         // purge the alingment
                        srt2[k] = UINT_MAX;
                        tprof[PE18][tid]++;
#if defined(__AVX512BW__)
                        ++ordinal;
#endif
                        continue;
                    }
                }
                if (!lazy_ext.empty() && !lazy_ext[lazy_off[l] + s->aln]) { skipped_kept = true; break; }
#if defined(__AVX512BW__)
                if (kept && !retained_purge::valid_region(av->a[ordinal], l_query)) kept = nullptr;
                if (kept) retained_purge::append(kept, lim[l], ordinal, av->a[ordinal]);
                ++ordinal;
#endif
                lim[l]++;
            }
            if (skipped_kept) break;
        }
    }
    if (!skipped_kept) break;
    bsw_lazy_reruns.fetch_add(1, std::memory_order_relaxed);
    bsw_path_cnt[BSWP_SKIP_RERUN]++;
    block_rerun = true;
    in_skip_rerun = true;
    bsw_sched_round = -2;
    {
        static pthread_once_t once = PTHREAD_ONCE_INIT;
        pthread_once(&once, []() { atexit(bsw_lazy_rerun_report); });
    }
    size_t r = 0;
    for (int l = 0; l < nseq; l++) {
        std::copy(regroup_regions.begin() + r, regroup_regions.begin() + r + av_v[l].n, av_v[l].a);
        r += av_v[l].n;
    }
    std::copy(regroup_left.begin(), regroup_left.end(), seqPairArrayLeft128);
    std::copy(regroup_right.begin(), regroup_right.end(), seqPairArrayRight128);
    std::copy(regroup_aux.begin(), regroup_aux.end(), seqPairArrayAux);
    std::copy(lazy_srt.begin(), lazy_srt.end(), srtgg);
    memset(lim, 0, BATCH_SIZE * sizeof(int));
    lazy_ext.clear();
    regroup = false;
    bsw_extend(numPairsLeft, numPairsRight);
    in_skip_rerun = false;
    bsw_sched_round = -1;
    if (regroup_uncertified && any_fast) {   // as after the first extension
        bsw_path_cnt[BSWP_SKIP_RERUN_CERT]++;
        fast_local.uncertified = true;
        free(lim);
        return;
    }
    }
    // Sorting buffers are retained by this worker.
    // srt is retained by this worker.
    if (!block_rerun) bsw_path_cnt[schedule + (BSWP_HEAD_DONE - BSWP_HEAD)]++;
    free(lim);
    // tprof[MEM_ALN2_DOWN][tid] += __rdtsc() - tim;
}
