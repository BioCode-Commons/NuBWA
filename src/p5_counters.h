/* Opt-in SAM-stage / mate-rescue counters.  Compiled out unless -DP5_COUNTERS=1.
 * Diagnostic only; never affects alignment output. */
#ifndef P5_COUNTERS_H
#define P5_COUNTERS_H

#ifndef P5_COUNTERS
#define P5_COUNTERS 0
#endif

#if P5_COUNTERS
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <mutex>


enum {
    P5C_PAIRS = 0,          // pairs entering mem_sam_pe_batch_post
    P5C_CAND_PRE,           // (end, candidate) iterations in pre
    P5C_CAND_ALLSKIP_PRE,   // ... of which all 4 orientations skipped in pre
    P5C_SW_PRE,             // rescue SWs scheduled in pre (batched kswv)
    P5C_SW_PRE_UNCERTAIN,   // ... of which near an earlier candidate of the same end
    P5C_SW_POST,            // rescue SWs whose result post needs
    P5C_SW_POST_FALLBACK,   // ... of which not scheduled in pre (scalar ksw fallback)
    P5C_SW_WASTED,          // scheduled in pre but never used by post
    P5C_SW_WASTED_CERTAIN,  // ... of which classified as certain in pre (must be 0)
    P5C_SW_ADDED,           // post: SW result inserted into the mate's region list
    P5C_FETCH_PRE,          // reference fetches in pre
    P5C_FETCH_PRE_BYTES,
    P5C_FETCH_POST,         // reference fetches in post
    P5C_FETCH_POST_BYTES,
    P5C_DEDUP_CALLS,        // mem_sort_dedup_patch calls from rescue post
    P5C_DEDUP_NOINSERT,     // ... with no region inserted since the previous rescue dedup of the same list
    P5C_DEDUP_N,            // sum of input n
    P5C_DEDUP_REMOVED,      // sum of removed regions
    P5C_DEDUP_INSERT1,      // ... run as fixed point + one insertion (mem_sort_dedup_insert)
    P5C_SORT_ARS2,          // ks_introsort(mem_ars2) calls with n>=2 inside mem_sort_dedup_patch
    P5C_SORT_ARS2_N,
    P5C_SORT_ARS2_SORTED,   // input already strictly sorted
    P5C_SORT_ARS2_TIES,     // input contains equal keys
    P5C_SORT_ARS,           // ks_introsort(mem_ars) calls with n>=2 inside mem_sort_dedup_patch
    P5C_SORT_ARS_N,
    P5C_SORT_ARS_SORTED,
    P5C_SORT_ARS_TIES,
    P5C_DEDUP_N_GE17,       // dedup calls with n >= 17 (introsort recursion beyond one partition)
    P5C_KSWV_OBJ,           // kswv objects constructed
    P5C_KSWV_BATCHES,       // kswvBatchWrapper8/16 calls
    P5C_KSWV_LANES8_P0,     // 8-bit lanes executed (phase 0, incl. padding)
    P5C_KSWV_PAIRS8_P0,     // 8-bit real pairs (phase 0)
    P5C_KSWV_PAIRS8_P1,     // 8-bit real pairs (phase 1, start pos)
    P5C_KSWV_PAIRS16,       // 16-bit real pairs (both phases)
    P5C_REV_MALLOC,         // reverse-complement buffer mallocs
    P5C_T_PRE,              // rdtsc ticks: mem_sam_pe_batch_pre loop (incl. sort_classify)
    P5C_T_KSW,              // rdtsc ticks: mem_sam_pe_batch (kswv, both phases)
    P5C_T_POST_RESCUE,      // rdtsc ticks: rescue part of mem_sam_pe_batch_post
    P5C_T_POST_OTHER,       // rdtsc ticks: rest of post (primary marking, pairing, SAM)
    P5C_T_DEDUP,            // rdtsc ticks: rescue dedup calls (part of post_rescue)
    P5C_T_SKIPCHK,          // rdtsc ticks: orientation skip checks in post (part of post_rescue)
    P5C_T_DEDUP_INS1,       // rdtsc ticks: mem_sort_dedup_insert calls (part of ticks_dedup)
    P5C_DEDUP_N2,           // sum of n^2 over rescue dedups (skew)
    P5C_DEDUP_NMAX,         // max n (max, not sum)
    P5C_DEDUP_CACHED1,      // insertion dedups that used the cached end order
    P5C_DEDUP_CACHED2,      // ... and the merge instead of the second sort
    P5C_N
};

static const char *p5c_names[P5C_N] = {
    "pairs", "cand_pre", "cand_allskip_pre", "sw_pre", "sw_pre_uncertain", "sw_post",
    "sw_post_fallback", "sw_wasted", "sw_wasted_certain", "sw_added",
    "fetch_pre", "fetch_pre_bytes", "fetch_post", "fetch_post_bytes",
    "dedup_calls", "dedup_noinsert", "dedup_n", "dedup_removed", "dedup_insert1",
    "sort_ars2", "sort_ars2_n", "sort_ars2_sorted", "sort_ars2_ties",
    "sort_ars", "sort_ars_n", "sort_ars_sorted", "sort_ars_ties", "dedup_n_ge17",
    "kswv_obj", "kswv_batches", "kswv_lanes8_p0", "kswv_pairs8_p0", "kswv_pairs8_p1",
    "kswv_pairs16", "rev_malloc", "ticks_pre", "ticks_ksw", "ticks_post_rescue",
    "ticks_post_other", "ticks_dedup", "ticks_skipchk", "ticks_dedup_ins1", "dedup_n2", "dedup_nmax", "dedup_cached1", "dedup_cached2"
};

struct p5c_block { uint64_t v[P5C_N]; uint64_t pad[8]; };

inline std::mutex &p5c_mutex() { static std::mutex m; return m; }
inline p5c_block &p5c_total() { static p5c_block b = {}; return b; }

inline void p5c_merge(p5c_block &dst, const p5c_block &src)
{
    for (int i = 0; i < P5C_N; ++i)
        dst.v[i] = i == P5C_DEDUP_NMAX ? (dst.v[i] > src.v[i] ? dst.v[i] : src.v[i]) : dst.v[i] + src.v[i];
}

// kt_for joins workers before reporting. No per-OS-thread blocks are retained.
inline void p5c_dump()
{
    std::lock_guard<std::mutex> g(p5c_mutex());
    fprintf(stderr, "[P5C] counters\n");
    for (int i = 0; i < P5C_N; ++i)
        fprintf(stderr, "[P5C] %-20s %llu\n", p5c_names[i], (unsigned long long) p5c_total().v[i]);
}

struct p5c_thread {
    p5c_block *b;
    p5c_thread() : b((p5c_block*) calloc(1, sizeof(p5c_block))) {
        if (!b) { fprintf(stderr, "Cannot allocate P5 counters\n"); abort(); }
        // Register after constructing the shared state, before TLS destruction.
        static std::once_flag once;
        std::call_once(once, []() { (void)p5c_mutex(); (void)p5c_total(); atexit(p5c_dump); });
    }
    ~p5c_thread() {
        std::lock_guard<std::mutex> g(p5c_mutex());
        p5c_merge(p5c_total(), *b);
        free(b);
    }
};
inline p5c_block *p5c_get()
{
    static thread_local p5c_thread t;
    return t.b;
}
#define P5C_ADD(i, x) (p5c_get()->v[(i)] += (uint64_t)(x))
#include <x86intrin.h>
#define P5C_TICK(var) uint64_t var = __rdtsc()
#define P5C_ONLY(...) __VA_ARGS__
#else
#define P5C_ADD(i, x) ((void)0)
#define P5C_TICK(var)
#define P5C_ONLY(...)
#endif

#endif
