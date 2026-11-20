// Region dedup/sort equivalence vs verbatim copies of the stock (ks_introsort-based)
// mem_sort_dedup_patch and mem_mark_primary_se:
//  1. BSW-style calls with real patching (mem_patch_reg on a synthetic reference)
//  2. rescue sequences (no-op skip, single-insertion and cached paths) driven exactly
//     like rescue_dedup() in bwamem_pair.cpp, with ties, degenerate regions,
//     inconsistent rids and non-default -G / mask_level_redun
//  3. the deterministic negative -G regression (a certified "fixed point" is not one)
//  4. mem_mark_primary_se with mixed is_alt
//  5. fixed-point decisions compared with binary-search and direct predecessor oracles
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <algorithm>
#include <random>
#include <vector>
#include "common.h"
#include "kvec.h"
#include "utils.h"
#include "ksort.h"
#include "rescue_insert.h"

extern int mem_patch_reg(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac,
                         uint8_t *query, const mem_alnreg_t *a, const mem_alnreg_t *b, int *_w);
extern int mem_sort_dedup_patch(const mem_opt_t*, const bntseq_t*, const uint8_t*, uint8_t*, int, mem_alnreg_t*);
extern int mem_sort_dedup_rescue(const mem_opt_t*, int, mem_alnreg_t*, int, const void*, int*);
extern void mem_sort_dedup_cache_reset();

/* ---------------- stock copies (upstream 97978f9, src/bwamem.cpp) ---------------- */
#define alnreg_slt2(a, b) ((a).re < (b).re)
KSORT_INIT(s_ars2, mem_alnreg_t, alnreg_slt2)
#define alnreg_slt(a, b) ((a).score > (b).score || ((a).score == (b).score && ((a).rb < (b).rb || ((a).rb == (b).rb && (a).qb < (b).qb))))
KSORT_INIT(s_ars, mem_alnreg_t, alnreg_slt)
#define alnreg_hlt(a, b)  ((a).score > (b).score || ((a).score == (b).score && ((a).is_alt < (b).is_alt || ((a).is_alt == (b).is_alt && (a).hash < (b).hash))))
KSORT_INIT(s_ars_hash, mem_alnreg_t, alnreg_hlt)
#define alnreg_hlt2(a, b) ((a).is_alt < (b).is_alt || ((a).is_alt == (b).is_alt && ((a).score > (b).score || ((a).score == (b).score && (a).hash < (b).hash))))
KSORT_INIT(s_ars_hash2, mem_alnreg_t, alnreg_hlt2)

static int stock_dedup(const mem_opt_t *opt, const bntseq_t *bns, const uint8_t *pac, uint8_t *query, int n, mem_alnreg_t *a)
{
    int m, i, j;
    if (n <= 1) return n;
    ks_introsort(s_ars2, n, a);
    for (i = 0; i < n; ++i) a[i].n_comp = 1;
    for (i = 1; i < n; ++i) {
        mem_alnreg_t *p = &a[i];
        if (p->rid != a[i-1].rid || p->rb >= a[i-1].re + opt->max_chain_gap) continue;
        for (j = i - 1; j >= 0 && p->rid == a[j].rid && p->rb < a[j].re + opt->max_chain_gap; --j) {
            mem_alnreg_t *q = &a[j];
            int64_t or_, oq, mr, mq;
            int score, w;
            if (q->qe == q->qb) continue;
            or_ = q->re - p->rb;
            oq = q->qb < p->qb? q->qe - p->qb : p->qe - q->qb;
            mr = q->re - q->rb < p->re - p->rb? q->re - q->rb : p->re - p->rb;
            mq = q->qe - q->qb < p->qe - p->qb? q->qe - q->qb : p->qe - p->qb;
            if (or_ > opt->mask_level_redun * mr && oq > opt->mask_level_redun * mq) {
                if (p->score < q->score) { p->qe = p->qb; break; }
                else q->qe = q->qb;
            } else if (q->rb < p->rb && (score = mem_patch_reg(opt, bns, pac, query, q, p, &w)) > 0) {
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
    for (i = 0, m = 0; i < n; ++i) if (a[i].qe > a[i].qb) { if (m != i) a[m++] = a[i]; else ++m; }
    n = m;
    ks_introsort(s_ars, n, a);
    for (i = 1; i < n; ++i) if (a[i].score == a[i-1].score && a[i].rb == a[i-1].rb && a[i].qb == a[i-1].qb) a[i].qe = a[i].qb;
    for (i = 1, m = 1; i < n; ++i) if (a[i].qe > a[i].qb) { if (m != i) a[m++] = a[i]; else ++m; }
    return m;
}

static void stock_mark_core(const mem_opt_t *opt, int n, mem_alnreg_t *a, int_v *z)
{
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
            if (e_min > b_max) {
                int min_l = a[i].qe - a[i].qb < a[j].qe - a[j].qb? a[i].qe - a[i].qb : a[j].qe - a[j].qb;
                if (e_min - b_max >= min_l * opt->mask_level) {
                    if (a[j].sub == 0) a[j].sub = a[i].score;
                    if (a[j].score - a[i].score <= tmp && (a[j].is_alt || !a[i].is_alt)) ++a[j].sub_n;
                    break;
                }
            }
        }
        if (k == z->n) kv_push(int, *z, i);
        else a[i].secondary = z->a[k];
    }
}

static int stock_mark_primary_se(const mem_opt_t *opt, int n, mem_alnreg_t *a, int64_t id)
{
    int i, n_pri;
    int_v z = {0,0,0};
    if (n == 0) return 0;
    for (i = n_pri = 0; i < n; ++i) {
        a[i].sub = a[i].alt_sc = 0, a[i].secondary = a[i].secondary_all = -1, a[i].hash = hash_64(id+i);
        if (!a[i].is_alt) ++n_pri;
    }
    ks_introsort(s_ars_hash, n, a);
    stock_mark_core(opt, n, a, &z);
    for (i = 0; i < n; ++i) {
        mem_alnreg_t *p = &a[i];
        p->secondary_all = i;
        if (!p->is_alt && p->secondary >= 0 && a[p->secondary].is_alt) p->alt_sc = a[p->secondary].score;
    }
    if (n_pri >= 0 && n_pri < n) {
        kv_resize(int, z, n);
        if (n_pri > 0) ks_introsort(s_ars_hash2, n, a);
        for (i = 0; i < n; ++i) z.a[a[i].secondary_all] = i;
        for (i = 0; i < n; ++i) {
            if (a[i].secondary >= 0) {
                a[i].secondary_all = z.a[a[i].secondary];
                if (a[i].is_alt) a[i].secondary = INT_MAX;
            } else a[i].secondary_all = -1;
        }
        if (n_pri > 0) {
            for (i = 0; i < n_pri; ++i) a[i].sub = 0, a[i].secondary = -1;
            stock_mark_core(opt, n_pri, a, &z);
        }
    } else {
        for (i = 0; i < n; ++i) a[i].secondary_all = a[i].secondary;
    }
    free(z.a);
    return n_pri;
}
/* ------------------------------------------------------------------------------- */

static int same(const std::vector<mem_alnreg_t> &x, const std::vector<mem_alnreg_t> &y) {
    return x.size() == y.size() && (x.empty() || !memcmp(x.data(), y.data(), x.size() * sizeof(mem_alnreg_t)));
}

/* rescue driver, mirrors rescue_dedup()/the insertion in mem_matesw_batch_post */
struct Rescue {
    const mem_opt_t *opt; int fx = 0; int key;
    void dedup(std::vector<mem_alnreg_t> &M, int ins_idx /* -1: none */, int had_fx_before_insert) {
        if (ins_idx < 0 && fx) return;              // provable no-op
        int newi = (ins_idx >= 0 && had_fx_before_insert)? ins_idx : -1;
        int n = mem_sort_dedup_rescue(opt, (int)M.size(), M.data(), newi, &key, &fx);
        M.resize(n);
    }
};

static bool binary_search_fixed_point(const std::vector<mem_alnreg_t> &regions) {
    int n = (int)regions.size(), run = 0;
    for (const auto &p : regions)
        if (!(p.re > p.rb && p.qe > p.qb)) return false;
    for (int i = 1; i < n; ++i) {
        if (i >= 2 && regions[i-1].rid != regions[i-2].rid) run = i - 1;
        int lo = 0, hi = i;
        while (lo < hi) {
            int mid = (lo + hi) / 2;
            if (regions[mid].re > regions[i].rb) hi = mid;
            else lo = mid + 1;
        }
        if (lo < i && (regions[i-1].rid != regions[i].rid || run > lo)) return false;
    }
    return true;
}

static bool all_predecessors_fixed_point(const std::vector<mem_alnreg_t> &regions) {
    for (size_t i = 0; i < regions.size(); ++i) {
        const auto &p = regions[i];
        if (p.re <= p.rb || p.qe <= p.qb) return false;
        for (size_t j = 0; j < i; ++j)
            if (regions[j].rid != p.rid && regions[j].re > p.rb) return false;
    }
    return true;
}

static bool check_fixed_point(const mem_opt_t *opt, const std::vector<mem_alnreg_t> &input,
                              bool expected) {
    auto stock = input, actual = input;
    stock.resize(stock_dedup(opt, nullptr, nullptr, nullptr, (int)stock.size(), stock.data()));
    mem_sort_dedup_cache_reset();
    Rescue rescue;
    rescue.opt = opt;
    rescue.dedup(actual, -2, 0);
    if (rescue.fx != expected || !same(stock, actual)) {
        printf("FAIL fixed point: n=%zu G=%d mlr=%.2f result=%d expected=%d identity=%d\n",
               input.size(), opt->max_chain_gap, opt->mask_level_redun, rescue.fx, expected,
               same(stock, actual));
        return false;
    }
    return true;
}

static int test_fixed_point_predicate() {
    mem_opt_t *opt = mem_opt_init();
    opt->max_chain_gap = 0;
    opt->mask_level_redun = 0.0f;
    int tested = 0;
    for (int n = 0, cases = 1; n <= 4; ++n, cases *= 18) {
        for (int ordinal = 0; ordinal < cases; ++ordinal) {
            int digits = ordinal;
            std::vector<mem_alnreg_t> regions(n);
            for (int i = 0; i < n; ++i) {
                int kind = digits % 18;
                digits /= 18;
                auto &p = regions[i];
                p.rid = kind % 2;
                p.re = 20 + 10 * (kind / 6);
                p.rb = p.re - 10 * (kind / 2 % 3);
                p.qb = i * 16;
                p.qe = p.qb + 8;
                p.score = 80 - i;
            }
            // Distinct scores and disjoint query intervals keep every region.
            std::stable_sort(regions.begin(), regions.end(), [](const auto &a, const auto &b) {
                return a.re < b.re;
            });
            const bool expected = all_predecessors_fixed_point(regions);
            if (binary_search_fixed_point(regions) != expected) {
                printf("FAIL fixed-point oracles disagree: n=%d case=%d\n", n, ordinal);
                free(opt);
                return 1;
            }
            if (!check_fixed_point(opt, regions, n <= 1 || expected)) {
                printf("  exhaustive case %d\n", ordinal);
                free(opt);
                return 1;
            }
            ++tested;
        }
    }

    std::vector<mem_alnreg_t> regions(2);
    regions[0].re = regions[0].qe = 10;
    regions[0].score = 20;
    regions[1] = regions[0];
    regions[1].rid = 1;  // Duplicate score/rb/qb key is removed in the final sort.
    bool ok = check_fixed_point(opt, regions, false);

    regions[1].rb = 10;
    regions[1].re = 20;
    regions[1].qb = regions[1].qe;  // An invalid query span is filtered out.
    ok = check_fixed_point(opt, regions, true) && ok;
    regions[1].qe = 20;
    opt->max_chain_gap = -1;
    ok = check_fixed_point(opt, regions, false) && ok;
    opt->max_chain_gap = 0;
    for (float mask : {-.1f, 1.0f, 1.2f}) {
        opt->mask_level_redun = mask;
        ok = check_fixed_point(opt, regions, false) && ok;
    }
    free(opt);
    if (!ok) return 1;
    printf("  fixed-point certification matches both oracles (%d generated lists plus guard cases)\n", tested);
    return 0;
}

static int g_consistent = 0;
static void rnd(mem_alnreg_t &r, std::mt19937_64 &g, int span) {
    memset(&r, 0, sizeof r);
    int rid = g() % 3; int64_t off = rid * 100000;
    r.rb = 1000 + off + g() % span; int rl = 20 + g() % 160; if (g() % 10 == 0) rl = 150; r.re = r.rb + rl;
    if (g() % 4 == 0) r.re = (g() % 2) ? r.re : r.rb + 151;
    if (g() % 60 == 0 && !g_consistent) r.re = r.rb;
    r.qb = g() % 40; r.qe = r.qb + 19 + g() % (151 - r.qb - 19 + 1); if (r.qe > 151) r.qe = 151;
    r.rid = rid; r.score = 19 + g() % 40; if (g() % 3 == 0) r.score = 60;
    r.csub = g() % 30; r.seedcov = g() % 100; r.secondary = -1; r.hash = g(); r.is_alt = (g() % 7 == 0);
}

static int test_rescue_sequences(mem_opt_t *opt, long iters, std::mt19937_64 &g, long *steps) {
    for (long it = 0; it < iters; ++it) {
        g_consistent = (it % 2 == 0);
        int n = 1 + g() % 120; int span = 50 + g() % (it % 2 ? 400 : 20000);
        std::vector<mem_alnreg_t> S(n), M;
        for (int i = 0; i < n; ++i) rnd(S[i], g, span);
        M = S;
        mem_sort_dedup_cache_reset();
        Rescue R; R.opt = opt;
        S.resize(stock_dedup(opt, 0, 0, 0, n, S.data()));
        R.dedup(M, -2 /* first call: always run */, 0);
        if (!same(S, M)) { printf("FAIL rescue init it=%ld\n", it); return 1; }
        int nsteps = 1 + g() % 40;
        for (int st = 0; st < nsteps; ++st) {
            if (g() % 4 == 0) { // dedup with nothing inserted: stock runs it again
                S.resize(stock_dedup(opt, 0, 0, 0, (int)S.size(), S.data()));
                R.dedup(M, -1, 0);
                if (!same(S, M)) { printf("FAIL rescue noinsert it=%ld st=%d G=%d mlr=%.2f\n", it, st, opt->max_chain_gap, opt->mask_level_redun); return 1; }
                continue;
            }
            mem_alnreg_t b; rnd(b, g, span);
            if (g() % 4 == 0 && M.size()) { b = M[g() % M.size()]; b.csub = 55; b.score += (int)(g() % 3) - 1; if (g() % 2) { b.re += (int)(g() % 3) - 1; if (b.re <= b.rb) b.re = b.rb + 1; } }
            if (g() % 3 == 0 && M.size()) { int x = g() % M.size(); b.re = M[x].re; if (it % 2 == 0) { b.rid = M[x].rid; b.rb = b.re - 10 - g() % 140; } else if (b.re <= b.rb) b.rb = b.re - 30; }
            int m0 = (int)M.size(), i;
            S.push_back(b); M.push_back(b);
            for (i = 0; i < m0; ++i) if (M[i].score < b.score) break;
            int tmp = i; for (i = m0; i > tmp; --i) { M[i] = M[i-1]; S[i] = S[i-1]; } M[i] = b; S[i] = b;
            S.resize(stock_dedup(opt, 0, 0, 0, m0 + 1, S.data()));
            R.dedup(M, tmp, R.fx);
            if (!same(S, M)) { printf("FAIL rescue insert it=%ld st=%d G=%d mlr=%.2f\n", it, st, opt->max_chain_gap, opt->mask_level_redun); return 1; }
            ++*steps;
        }
    }
    return 0;
}

/* Native pre-insertion pilot, driven through a single TLS cache shared by two
 * mates. Each operation compares the complete ordered result with stock. */
using Insert = rescue_insert_result;

static void raw_add(std::vector<mem_alnreg_t> &a, const mem_alnreg_t &p)
{
    auto at = std::find_if(a.begin(), a.end(), [&](const mem_alnreg_t &q) { return q.score < p.score; });
    a.insert(at, p);
}

struct InsertPair {
    const mem_opt_t *opt;
    mem_alnreg_v a[2] = {};
    std::vector<mem_alnreg_t> expected[2];
    const mem_alnreg_v *fx = nullptr;
    uint64_t routes[(int)Insert::count] = {};

    explicit InsertPair(const mem_opt_t *opt_) : opt(opt_) {}
    ~InsertPair() { free(a[0].a); free(a[1].a); }

    void load(int mate, const std::vector<mem_alnreg_t> &input) {
        auto &v = a[mate];
        free(v.a);
        v = {};
        expected[mate] = input;
        for (auto &p : input) kv_push(mem_alnreg_t, v, p);
        if (v.n) kv_resize(mem_alnreg_t, v, v.n);
    }

    void new_pair(const std::vector<mem_alnreg_t> &x, const std::vector<mem_alnreg_t> &y = {}) {
        fx = nullptr;
        mem_sort_dedup_cache_reset();
        load(0, x);
        load(1, y);
    }

    void stock(int mate) {
        auto &v = expected[mate];
        v.resize(stock_dedup(opt, nullptr, nullptr, nullptr, (int)v.size(), v.data()));
    }

    bool identity(int mate) const {
        auto &v = expected[mate];
        return a[mate].n == v.size() &&
               (v.empty() || !memcmp(a[mate].a, v.data(), v.size() * sizeof(v[0])));
    }

    void dedup(int mate, int new_idx = -1) {
        auto &v = a[mate];
        if (new_idx < 0 && fx == &v) return;
        int fixed = 0;
        v.n = mem_sort_dedup_rescue(opt, (int)v.n, v.a, new_idx, &v, &fixed);
        fx = fixed ? &v : nullptr;
    }

    bool orientation(int mate) {
        stock(mate);
        dedup(mate);
        return identity(mate);
    }

    bool insert(int mate, const mem_alnreg_t &p, Insert want = Insert::count) {
        auto &v = a[mate];
        const bool one_insert = fx == &v;
        const mem_alnreg_v before = v;
        Insert via = Insert::unproven;
        if (one_insert) via = mem_rescue_insert(opt, &v, p);
        ++routes[(int)via];
        if (want != Insert::count && want != via) {
            printf("FAIL insert route %d expected %d, old list %zu\n", (int)via, (int)want, before.n);
            return false;
        }
        if (via != Insert::survivor) {
            if (before.n != v.n || before.m != v.m || before.a != v.a || !identity(mate)) {
                puts("FAIL declined probe changed list");
                return false;
            }
            kv_push(mem_alnreg_t, v, p);
            size_t i = 0;
            for (; i + 1 < v.n && v.a[i].score >= p.score; ++i) {}
            for (size_t j = v.n - 1; j > i; --j) v.a[j] = v.a[j - 1];
            v.a[i] = p;
            fx = nullptr;
            dedup(mate, one_insert ? (int)i : -1);
        }
        raw_add(expected[mate], p);
        stock(mate);
        if (identity(mate)) return true;
        printf("FAIL full-field pre-insertion result route=%d old list %zu mate=%d\n", (int)via, before.n, mate);
        return false;
    }
};

static mem_alnreg_t region(int rb, int re, int qb, int qe, int score, int rid = 0)
{
    mem_alnreg_t p;
    memset(&p, 0, sizeof p);
    p.rb = rb; p.re = re; p.qb = qb; p.qe = qe; p.score = score; p.rid = rid;
    p.n_comp = 41; p.truesc = score - 1; p.hash = 3 * score + qb; p.secondary = -1;
    p.seedcov = qe - qb; p.csub = score - 2; p.w = 12;
    return p;
}

static bool test_preinsert(std::mt19937_64 &g)
{
    auto *opt = mem_opt_init();
    InsertPair pair(opt);
    const auto a = region(0, 10, 0, 10, 30);
    const auto b = region(10, 20, 10, 20, 10);
    // The candidate first deletes b, then loses to a.
    pair.new_pair({a,b});
    if (!pair.orientation(0) || !pair.insert(0, region(0, 21, 0, 21, 20), Insert::redundant)
        || pair.a[0].n != 1 || pair.a[0].a[0].score != 30
        || !pair.insert(0, region(30, 40, 0, 10, 15), Insert::no_cache)) return false;

    // Both tie classes preserve native raw score-only insertion and all fields.
    pair.new_pair({a,b});
    if (!pair.orientation(0) || !pair.insert(0, region(5, 10, 40, 45, 15), Insert::end_tie)) return false;
    pair.new_pair({a,b});
    if (!pair.orientation(0) || !pair.insert(0, region(0, 12, 0, 12, 30), Insert::redundant)) return false;

    // The immediate different-rid successor is disjoint. The second is not.
    const std::vector<mem_alnreg_t> repeated = {a, region(30, 40, 30, 40, 18, 1),
        region(19, 45, 50, 60, 17, 1), region(51, 60, 0, 10, 16), region(61, 70, 0, 10, 15, 1)};
    pair.new_pair(repeated);
    if (!pair.orientation(0) || !pair.insert(0, region(17, 20, 60, 63, 21), Insert::rid_geometry)) return false;
    pair.new_pair(repeated);
    if (!pair.orientation(0) || !pair.insert(0, region(10, 19, 60, 69, 21), Insert::survivor)) return false;

    // A disjoint early successor cannot hide a late long-span conflict.
    pair.new_pair({region(17, 20, 20, 23, 15), region(21, 30, 30, 39, 13), region(0, 90, 100, 115, 40)});
    if (!pair.orientation(0) || !pair.insert(0, region(0, 15, 100, 115, 10), Insert::redundant)) return false;

    // Old singleton n_comp is untouched by the entry no-op.
    pair.new_pair({a}, {a,b});
    if (!pair.orientation(0) || pair.a[0].a[0].n_comp != 41
        || !pair.insert(0, region(30, 50, 0, 20, 13), Insert::no_cache)
        || !pair.orientation(1) || pair.a[1].m != 2
        || !pair.insert(1, region(24, 32, 4, 12, 50), Insert::survivor) || pair.a[1].m != 4
        || !pair.insert(1, region(33, 40, 8, 15, 5), Insert::survivor)
        || !pair.insert(1, region(20, 24, 10, 14, 5), Insert::survivor)
        || !pair.insert(0, region(51, 60, 3, 12, 5), Insert::unproven)
        || !pair.insert(0, region(62, 72, 7, 17, 27), Insert::survivor)) return false;
    if (mem_rescue_insert(opt, &pair.a[1], region(72, 80, 0, 8, 1)) != Insert::no_cache) return false;
    mem_sort_dedup_cache_reset();
    if (mem_rescue_insert(opt, &pair.a[0], region(75, 80, 0, 5, 1)) != Insert::no_cache) return false;

    pair.new_pair({a,b});
    if (!pair.orientation(0) || !pair.insert(0, region(-1, 9, 40, 50, 11), Insert::unsupported)) return false;
    opt->max_chain_gap = -50;
    pair.new_pair({a,b});
    if (!pair.orientation(0) || !pair.insert(0, region(30, 40, 30, 40, 25), Insert::unproven)) return false;
    opt->max_chain_gap = 10000;
    opt->mask_level_redun = 1.2f;
    pair.new_pair({a,b});
    if (!pair.orientation(0) || !pair.insert(0, region(30, 40, 30, 40, 25), Insert::unproven)) return false;
    opt->mask_level_redun = .95f;

    int steps = 0;
    for (int repeat = 0; repeat < 1800; ++repeat) {
        std::vector<mem_alnreg_t> rows[2];
        g_consistent = (repeat % 2 == 0);
        const int span = repeat % 2 ? 180 : 15000;
        for (auto &list : rows) {
            list.resize(g() % 96);
            for (auto &r : list) rnd(r, g, span);
        }
        pair.new_pair(rows[0], rows[1]);
        if (!pair.orientation(0) || !pair.orientation(1)) return false;
        int mate = 1;
        for (int i = 0; i < 36; ++i) {
            if (g() % 7 == 0) mate ^= 1;
            if (g() % 4 == 0 && !pair.orientation(mate)) return false;
            mem_alnreg_t candidate;
            rnd(candidate, g, span);
            if (!pair.insert(mate, candidate)) {
                printf("  generated pair %d insertion %d\n", repeat, i);
                return false;
            }
            ++steps;
        }
    }
    free(opt);
    printf("  pre-insert full-field/order matches directed and %d generated insertions; routes:", steps);
    for (int i = 0; i < (int)Insert::count; ++i)
        printf(" %d=%llu", i, (unsigned long long)pair.routes[i]);
    printf("\n");
    return pair.routes[(int)Insert::survivor] && pair.routes[(int)Insert::redundant];
}

static int test_negative_gap_regression() {
    mem_opt_t *opt = mem_opt_init();
    opt->mask_level_redun = .95f; opt->max_chain_gap = -50;
    // regions in score order: A(rb0,re100,qb10,qe110,s73) B(50,150,10,110,72) C(130,150,10,30,20) D(80,100,0,20,19) E(130,150,20,40,19)
    const int v[5][5] = {{0,100,10,110,73},{50,150,10,110,72},{130,150,10,30,20},{80,100,0,20,19},{130,150,20,40,19}};
    std::vector<mem_alnreg_t> x(5);
    for (int i = 0; i < 5; ++i) { memset(&x[i], 0, sizeof x[i]); x[i].rb = v[i][0]; x[i].re = v[i][1]; x[i].qb = v[i][2]; x[i].qe = v[i][3]; x[i].score = v[i][4]; x[i].rid = 0; x[i].secondary = -1; }
    std::vector<mem_alnreg_t> S = x, M = x;
    S.resize(stock_dedup(opt, 0, 0, 0, (int)S.size(), S.data()));
    int n1 = (int)S.size();
    S.resize(stock_dedup(opt, 0, 0, 0, (int)S.size(), S.data()));     // stock: second call removes C
    if ((int)S.size() >= n1) { printf("FAIL regression precondition: second stock call removed nothing\n"); return 1; }
    mem_sort_dedup_cache_reset();
    Rescue R; R.opt = opt;
    R.dedup(M, -2, 0);
    if (R.fx) { printf("FAIL negative -G output certified as fixed point\n"); return 1; }
    R.dedup(M, -1, 0);
    if (!same(S, M)) { printf("FAIL negative -G regression: result differs from stock\n"); return 1; }
    free(opt);
    printf("  negative -G regression OK (stock %d -> %d regions on the second call)\n", n1, (int)S.size());
    return 0;
}

/* BSW-style dedup with real patching on a synthetic single-contig reference */
static int test_patching(std::mt19937_64 &g, long *patched) {
    mem_opt_t *opt = mem_opt_init();
    const int64_t L = 200000;
    std::vector<uint8_t> genome(L); for (auto &c : genome) c = g() % 4;
    std::vector<uint8_t> pac(L/4 + 1, 0);
    for (int64_t k = 0; k < L; ++k) pac[k>>2] |= genome[k] << ((~k & 3) << 1);
    bntseq_t bns; memset(&bns, 0, sizeof bns);
    bntann1_t ann; memset(&ann, 0, sizeof ann); ann.offset = 0; ann.len = (int32_t)L;
    bns.l_pac = L; bns.n_seqs = 1; bns.anns = &ann;
    for (int it = 0; it < 20000; ++it) {
        int qlen = 150 + g() % 100;
        int64_t pos = 1000 + g() % (L - 3000);
        std::vector<uint8_t> q(qlen);
        for (int k = 0; k < qlen; ++k) q[k] = (g() % 30 == 0)? g() % 4 : genome[pos + k];
        int n = 1 + g() % 12; std::vector<mem_alnreg_t> x(n);
        for (int i = 0; i < n; ++i) {
            mem_alnreg_t &r = x[i]; memset(&r, 0, sizeof r);
            int qb = g() % (qlen - 30), qe = qb + 20 + g() % (qlen - qb - 20 + 1);
            int64_t shift = (g() % 3 == 0)? (int64_t)(g() % 7) - 3 : 0;            // small indel-like offsets
            if (g() % 5 == 0) shift = (int64_t)(g() % 2001) - 1000;              // unrelated hit
            r.qb = qb; r.qe = qe; r.rb = pos + qb + shift; r.re = pos + qe + shift;
            if (r.rb < 0) { r.rb = 0; } if (r.re <= r.rb) r.re = r.rb + 1;
            r.rid = 0; r.score = (qe - qb) - (int)(g() % 5); r.truesc = r.score; r.w = g() % 20;
            r.seedcov = g() % 50; r.sub = g() % 20; r.csub = g() % 20; r.secondary = -1; r.is_alt = (g() % 9 == 0);
        }
        std::vector<mem_alnreg_t> S = x, M = x;
        S.resize(stock_dedup(opt, &bns, pac.data(), q.data(), n, S.data()));
        M.resize(mem_sort_dedup_patch(opt, &bns, pac.data(), q.data(), n, M.data()));
        if (!same(S, M)) { printf("FAIL patching it=%d\n", it); return 1; }
        for (auto &r : M) if (r.n_comp > 1) { ++*patched; break; }
        // mixed is_alt primary marking on the result
        std::vector<mem_alnreg_t> S2 = M, M2 = M;
        int64_t id = g() % 1000000;
        int ps = stock_mark_primary_se(opt, (int)S2.size(), S2.data(), id);
        int pm = mem_mark_primary_se(opt, (int)M2.size(), M2.data(), id);
        if (ps != pm || !same(S2, M2)) { printf("FAIL mark_primary it=%d\n", it); return 1; }
    }
    free(opt);
    return 0;
}

static int test_mark_primary_random(std::mt19937_64 &g) {
    mem_opt_t *opt = mem_opt_init();
    for (int it = 0; it < 50000; ++it) {
        int n = 1 + g() % 200; std::vector<mem_alnreg_t> x(n);
        for (int i = 0; i < n; ++i) { rnd(x[i], g, 5000); x[i].score = 19 + g() % 6; x[i].is_alt = (it % 3 == 0)? 1 : (g() % 3 == 0); }
        std::vector<mem_alnreg_t> S = x, M = x;
        int64_t id = (int64_t)(g() % 4000000);
        int ps = stock_mark_primary_se(opt, n, S.data(), id), pm = mem_mark_primary_se(opt, n, M.data(), id);
        if (ps != pm || !same(S, M)) { printf("FAIL mark_primary random it=%d\n", it); return 1; }
    }
    free(opt);
    return 0;
}

int main() {
    std::mt19937_64 g(11);
    if (test_fixed_point_predicate()) return 1;
    if (test_negative_gap_regression()) return 1;
    long patched = 0;
    if (test_patching(g, &patched)) return 1;
    if (patched == 0) { printf("FAIL patching path never merged regions\n"); return 1; }
    printf("  patching dedup + mixed is_alt mark_primary OK (%ld lists merged by mem_patch_reg)\n", patched);
    if (test_mark_primary_random(g)) return 1;
    printf("  mark_primary (random, mixed is_alt) OK\n");
    struct { int G; float mlr; long it; } cfg[] = { {10000, .95f, 12000}, {-50, .95f, 3000}, {0, .95f, 2000}, {100, .5f, 2000},
                                                     {10000, 0.f, 1500}, {10000, 1.f, 1500}, {10000, 1.2f, 1500}, {10000, -.1f, 1000} };
    for (auto &c : cfg) {
        mem_opt_t *opt = mem_opt_init(); opt->max_chain_gap = c.G; opt->mask_level_redun = c.mlr;
        long steps = 0;
        if (test_rescue_sequences(opt, c.it, g, &steps)) return 1;
        printf("  rescue sequences OK: -G %d, mask_level_redun %.2f (%ld insertion steps)\n", c.G, c.mlr, steps);
        free(opt);
    }
    if (mem_rescue_insert_enabled() && !test_preinsert(g)) return 1;
    printf("dedup_test OK\n");
    return 0;
}
