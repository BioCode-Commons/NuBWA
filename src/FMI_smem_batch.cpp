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
*****************************************************************************************/

/*
 * Interleaved (latency-tolerant) SMEM search.
 *
 * The stock kernels in FMI_search.cpp walk one read at a time; every
 * forward/backward extension step needs one or two random 64-byte cp_occ
 * lines from a multi-GB table, so each step stalls on DRAM + TLB latency.
 *
 * Here every thread keeps up to K independent "slots" (state machines), one
 * per read (pass 1 / pass 3) or per re-seeding item (pass 2).  A slot runs
 * until its next step needs cp_occ lines, issues the prefetches for those
 * lines and yields to the next slot (round-robin).  By the time the slot is
 * resumed the lines are (usually) in L1, and K misses are in flight.
 *
 * Each slot executes exactly the same arithmetic as the stock code for its
 * item, so the SMEMs are identical.  Because slots finish out of order, every
 * item's outputs are buffered and then emitted in the stock order:
 *   pass 1: round-major (all reads' 1st SMEM search, then 2nd, ...), reads in
 *           index order within a round (exactly what the stock active-list
 *           loop in getSMEMsAllPosOneThread produces);
 *   pass 2: item order;
 *   pass 3: read order, positions in increasing order within a read.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <vector>
#include <algorithm>
#include <thread>
#include <atomic>
#include <chrono>
#include <mutex>
#include "FMI_search.h"
#include "index_memory.h"

// The SIMD occurrence count needs AVX-512BW (512-bit vpshufb/vpsadbw); other
// builds (sse41/sse42/avx/avx2) always use the scalar batched path.
#if __AVX512BW__
#define SMEM_HAVE_SIMD 1
#else
#define SMEM_HAVE_SIMD 0
#endif

#define SMEM_BATCH_K_DEFAULT 16
#define SMEM_BATCH_K_MAX 256

int FMI_search::smem_batch_k()
{
    static int k = []() {
        int v = SMEM_BATCH_K_DEFAULT;
        const char *e = getenv("BWAOPT_SMEM_K");
        if (e != NULL && *e) {
            v = atoi(e);
            if (v < 1) v = 1;
            if (v > SMEM_BATCH_K_MAX) v = SMEM_BATCH_K_MAX;
        }
        return v;
    }();
    return k;
}

// BWAOPT_SMEM_SIMD=0 selects the scalar occurrence counting (default: SIMD
// when the build has AVX-512BW; always scalar otherwise).
int FMI_search::smem_simd()
{
    static int v = []() {
        if (!SMEM_HAVE_SIMD) return 0;
        const char *e = getenv("BWAOPT_SMEM_SIMD");
        return (e != NULL && *e) ? (atoi(e) != 0) : 1;
    }();
    return v;
}

int FMI_search::smem_simd_built()
{
    return SMEM_HAVE_SIMD;
}

// BWAOPT_SMEM_KMER_PASSES=<mask>: passes that use the k-mer table
// (bit 0: pass 1, bit 1: pass 2, bit 2: pass 3; default 7).
int FMI_search::smem_kmer_passes()
{
    static int v = []() {
        const char *e = getenv("BWAOPT_SMEM_KMER_PASSES");
        return (e != NULL && *e) ? (atoi(e) & 7) : 7;
    }();
    return v;
}

// Test-only A/B variant of the calling thread (see BWAOPT_SMEM_ROTATE in
// bwamem.cpp): bit 0 = no k-mer table, bits 4-6 = K override (8,12,24,32,4,48,64).
static thread_local int tls_smem_variant = 0;
void FMI_search::smem_set_variant(int v)
{
    tls_smem_variant = v;
}

namespace {

enum { KIND_ALLPOS = 0, KIND_ONEPOS = 1, KIND_SEED = 2 };
enum { PH_FWD = 0, PH_BWD = 1, PH_TAB = 2 };

// Pass 1: one non-empty SMEM search ("round") of a read: its ordinal among
// the read's rounds and the number of SMEMs it produced.
struct RoundRec {
    int32_t round;
    int32_t count;
};

struct SmemSlot {
    SMEM smem;              // current forward SMEM / pass-3 seed
    SMEM *prev;             // prev array (passes 1/2), sized for the current item
    std::vector<SMEM> *out; // per-slot outputs of the current item
    std::vector<RoundRec> *rounds; // pass 1: non-empty rounds of the current read
    int32_t sid;            // index of this slot's buffers in SmemScratch
    int32_t round;          // pass 1: ordinal of the current round
    int32_t numPrev;
    int32_t item;
    int32_t rid;
    int32_t offset;
    int32_t len;
    int32_t minIntv;
    int32_t x;
    int32_t j;
    int32_t nextX;
    int32_t phase;
    int32_t roundStart;     // pass 1: out->size() at the start of the current round
    int32_t tabLen;         // PH_TAB: number of leading ACGT bases covered by the table
    uint32_t code;          // PH_TAB: 2-bit code of those bases (first base most significant)
};

// Per-thread scratch, kept across blocks (kt_for recreates the worker threads
// for every batch, so this lives for one batch) but trimmed to
// SMEM_SCRATCH_BUDGET bytes after every call.
#define SMEM_SCRATCH_BUDGET (4L << 20)

template<typename T> static inline size_t vbytes(const std::vector<T> &v)
{
    return v.capacity() * sizeof(T);
}
template<typename T> static inline void vfree(std::vector<T> &v)
{
    std::vector<T>().swap(v);
}

struct SmemScratch {
    std::vector<std::vector<SMEM> > slotPrev;     // passes 1/2 only, sized per item
    std::vector<std::vector<SMEM> > slotOut;
    std::vector<std::vector<RoundRec> > slotRounds; // pass 1 only
    std::vector<SMEM> arena;        // finished items' outputs, contiguous per item
    std::vector<int64_t> itemStart; // per item: start in arena
    std::vector<int32_t> itemCount; // per item: #outputs
    std::vector<RoundRec> roundArena;    // pass 1: non-empty rounds, contiguous per read
    std::vector<int32_t> itemRoundStart; // pass 1
    std::vector<int32_t> itemNumRounds;  // pass 1
    std::vector<int32_t> activeList;     // pass 1 emission
    std::vector<int64_t> cursor;         // pass 1 emission
    std::vector<int32_t> roundCursor;    // pass 1 emission

    size_t bytes() const {
        size_t b = vbytes(slotPrev) + vbytes(slotOut) + vbytes(slotRounds) + vbytes(arena) +
                   vbytes(itemStart) + vbytes(itemCount) + vbytes(roundArena) +
                   vbytes(itemRoundStart) + vbytes(itemNumRounds) + vbytes(activeList) +
                   vbytes(cursor) + vbytes(roundCursor);
        for (size_t i = 0; i < slotPrev.size(); i++) b += vbytes(slotPrev[i]);
        for (size_t i = 0; i < slotOut.size(); i++) b += vbytes(slotOut[i]);
        for (size_t i = 0; i < slotRounds.size(); i++) b += vbytes(slotRounds[i]);
        return b;
    }
    void trim() {
        if (bytes() <= (size_t)SMEM_SCRATCH_BUDGET) return;
        vfree(slotPrev); vfree(slotOut); vfree(slotRounds); vfree(arena);
        vfree(itemStart); vfree(itemCount); vfree(roundArena); vfree(itemRoundStart);
        vfree(itemNumRounds); vfree(activeList); vfree(cursor); vfree(roundCursor);
    }
};

thread_local SmemScratch tls_smem;

#define SMEM_INLINE __attribute__((always_inline))
#define PF_LINE(cp, idx) _mm_prefetch((const char *)(&(cp)[(idx) >> CP_SHIFT]), _MM_HINT_T0)

/* ---- k-mer forward-interval table ----
 * Level L (1 <= L <= kmer_k, kmer_k <= SMEM_KT_K) holds, for every L-mer P (2-bit code, first
 * base most significant), the forward SMEM interval (k, l, s) that the
 * stepwise kernels hold after extending P[0] forward with P[1..L-1]:
 *   level 1: k = count[a], l = count[3-a], s = count[a+1] - count[a]
 *   level L+1 = forward extension of level L, computed with the stock
 *               FMI_search::backwardExt exactly as the kernels do
 *               (swap k/l, backwardExt with 3-a, swap back).
 * Every value is what the stepwise extension produces, including intervals
 * that are already empty (s == 0) before length L; such entries are still
 * extended, as the pass-3 kernel would do.
 * Entries are 16 bytes: a = k | s[0:24) << 40, b = l | s[24:40) << 40. */

#define KT_M40 ((1ULL << 40) - 1)
static const int64_t KT_OFF[SMEM_KT_K + 2] = {
    0, 0, 4, 20, 84, 340, 1364, 5460, 21844, 87380, 349524, 1398100, 5592404, 22369620
};

static inline void kt_get(const uint64_t *kt, int64_t idx, SMEM &o)
{
    uint64_t a = kt[2 * idx], b = kt[2 * idx + 1];
    o.k = (int64_t)(a & KT_M40);
    o.l = (int64_t)(b & KT_M40);
    o.s = (int64_t)((a >> 40) | ((b >> 40) << 24));
}
// Entry of level i for a prefix of tabLen bases with code `code`.
static inline int64_t kt_idx(uint32_t code, int tabLen, int i)
{
    return KT_OFF[i] + (int64_t)(code >> (2 * (tabLen - i)));
}
// Number of leading ACGT bases of q[x..len) (capped at ktk) and their code.
static inline int kt_prefix(const uint8_t *q, int32_t x, int32_t len, int ktk, uint32_t *code)
{
    int lim = len - x;
    if (lim > ktk) lim = ktk;
    uint32_t c = 0;
    int L = 0;
    for (; L < lim; L++) {
        uint8_t b = q[x + L];
        if (b > 3) break;
        c = (c << 2) | b;
    }
    *code = c;
    return L;
}
/* Work counters for analysis builds (-DSMEM_STATS); compiled out otherwise. */
enum { ST_ITEMS, ST_FWDC, ST_TABF, ST_TABLV, ST_BWDSTEP, ST_BWDOPS, ST_BWDLINES,
       ST_SEEDF, ST_SEEDTAB, ST_SEEDTAB_LOOP, ST_SEEDTAB_STOP, ST_SEEDTAB_STOP_EMPTY,
       ST_TABF_STOP, ST_N };
#ifdef SMEM_STATS
static std::atomic<uint64_t> g_smem_st[3][ST_N];
static const char *st_names[ST_N] = {"items", "fwd_computed", "fwd_table_starts", "fwd_table_levels",
    "bwd_steps", "bwd_ops", "bwd_distinct_lines", "seed_fwd_computed",
    "seed_table_starts", "seed_table_level_loop", "seed_table_stops", "seed_table_stops_empty",
    "fwd_table_stops"};
static void smem_stats_print()
{
    for (int k = 0; k < 3; k++) {
        fprintf(stderr, "[SMEM-STATS] pass%d", k + 1);
        for (int i = 0; i < ST_N; i++) fprintf(stderr, " %s=%lu", st_names[i], (unsigned long)g_smem_st[k][i].load());
        fprintf(stderr, "\n");
    }
}
#define STAT(i, v) (st[(i)] += (v))
#else
#define STAT(i, v) ((void)0)
#endif
#define PF_KT(kt, idx) _mm_prefetch((const char *)(&(kt)[2 * (idx)]), _MM_HINT_T0)

} // namespace

void FMI_search::build_kmer_table(int nthreads)
{
    kmer_k = 0;
    kmer_tab = NULL;
    const char *e = getenv("BWAOPT_SMEM_KMER");
    if (e != NULL && *e && atoi(e) == 0) {
        fprintf(stderr, "[SMEM-KT] k-mer table: disabled (BWAOPT_SMEM_KMER=0)\n");
        return;
    }
    const char *impl = getenv("BWAOPT_SMEM_IMPL");
    if (impl != NULL && strcmp(impl, "stock") == 0) {
        fprintf(stderr, "[SMEM-KT] k-mer table: not built (stock SMEM kernels)\n");
        return;
    }
    // every k, l, s is in [0, reference_seq_len]; the packing needs < 2^40
    if (reference_seq_len <= 0 || (uint64_t)reference_seq_len >= (1ULL << 40)) {
        fprintf(stderr, "[SMEM-KT] k-mer table: disabled (reference too long)\n");
        return;
    }
    int K = SMEM_KT_K_DEFAULT;
    const char *ek = getenv("BWAOPT_SMEM_KMER_K");
    if (ek != NULL && *ek) {
        K = atoi(ek);
        if (K < 2 || K > SMEM_KT_K) {
            fprintf(stderr, "ERROR: BWAOPT_SMEM_KMER_K must be 2..%d\n", SMEM_KT_K);
            exit(EXIT_FAILURE);
        }
    }
    auto t0 = std::chrono::steady_clock::now();
    const int64_t total = KT_OFF[K + 1];
    const size_t bytes = (size_t)total * 16;
    uint64_t *tab = (uint64_t *)index_malloc(bytes);
    {
        const size_t huge = 2UL << 20;
        madvise(tab, ((bytes + huge - 1) / huge) * huge,
                index_thp_enabled() ? MADV_HUGEPAGE : MADV_NOHUGEPAGE);
    }
    std::atomic<bool> bad(false);
    auto put = [&](int64_t idx, const SMEM &v) {
        if (v.k < 0 || v.l < 0 || v.s < 0 || (uint64_t)v.k > KT_M40 ||
            (uint64_t)v.l > KT_M40 || (uint64_t)v.s > KT_M40) {
            bad.store(true, std::memory_order_relaxed);
            return;
        }
        uint64_t s = (uint64_t)v.s;
        tab[2 * idx] = (uint64_t)v.k | ((s & 0xFFFFFF) << 40);
        tab[2 * idx + 1] = (uint64_t)v.l | ((s >> 24) << 40);
    };
    for (int a = 0; a < 4; a++) {
        SMEM v;
        v.k = count[a];
        v.l = count[3 - a];
        v.s = count[a + 1] - count[a];
        put(KT_OFF[1] + a, v);
    }
    int nt = nthreads < 1 ? 1 : (nthreads > 64 ? 64 : nthreads);
    for (int L = 1; L < K; L++) {
        const int64_t np = KT_OFF[L + 1] - KT_OFF[L];  // 4^L parents
        auto work = [&](int64_t p0, int64_t p1) {
            const int D = 16;
            for (int64_t p = p0; p < p1; p++) {
                if (p + D < p1) {
                    SMEM q;
                    kt_get(tab, KT_OFF[L] + p + D, q);
                    PF_LINE(cp_occ, q.l);
                    PF_LINE(cp_occ, q.l + q.s);
                }
                SMEM par;
                kt_get(tab, KT_OFF[L] + p, par);
                for (int a = 0; a < 4; a++) {
                    // forward extension, exactly as in the SMEM kernels
                    SMEM smem_ = par;
                    smem_.k = par.l;
                    smem_.l = par.k;
                    SMEM r = backwardExt(smem_, 3 - a);
                    SMEM c = r;
                    c.k = r.l;
                    c.l = r.k;
                    put(KT_OFF[L + 1] + p * 4 + a, c);
                }
            }
        };
        int use = (np >= 4096) ? nt : 1;
        if (use == 1) {
            work(0, np);
        } else {
            std::vector<std::thread> th;
            int64_t chunk = (np + use - 1) / use;
            for (int i = 0; i < use; i++) {
                int64_t p0 = i * chunk, p1 = std::min(np, p0 + chunk);
                if (p0 < p1) th.emplace_back(work, p0, p1);
            }
            for (auto &x : th) x.join();
        }
    }
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (bad.load()) {
        free(tab);
        fprintf(stderr, "[SMEM-KT] k-mer table: disabled (value out of range)\n");
        return;
    }
    kmer_tab = tab;
    kmer_k = K;
    const char *ev = getenv("BWAOPT_SMEM_KMER_VERIFY");
    if (ev != NULL && *ev && atoi(ev) != 0) verify_kmer_table(nt);
    fprintf(stderr, "[SMEM-KT] k-mer table: k=%d, %.1f MiB, built in %.2f s with %d threads\n",
            K, bytes / 1048576.0, sec, nt);
}

#if SMEM_HAVE_SIMD
/* SIMD occurrence counting for both checkpoints of one backward extension.
 * cp_occ lines are 64B: cp_count[4] (int64) followed by one_hot_bwt_str[4].
 * 512-bit: lanes 0-3 = sp line, lanes 4-7 = ep line. */
static inline __m512i popcnt_epi64_512(__m512i v)
{
#if defined(__AVX512VPOPCNTDQ__)
    return _mm512_popcnt_epi64(v);
#else
    const __m512i lut = _mm512_set4_epi32(0x04030302, 0x03020201, 0x03020201, 0x02010100);
    const __m512i m4 = _mm512_set1_epi8(0x0f);
    __m512i lo = _mm512_and_si512(v, m4);
    __m512i hi = _mm512_and_si512(_mm512_srli_epi16(v, 4), m4);
    __m512i c = _mm512_add_epi8(_mm512_shuffle_epi8(lut, lo), _mm512_shuffle_epi8(lut, hi));
    return _mm512_sad_epu8(c, _mm512_setzero_si512());
#endif
}

static inline SMEM bwd_ext_simd(const CP_OCC *cp_occ, const uint64_t *one_hot_mask_array,
                                const int64_t *count, int64_t sentinel_index,
                                SMEM smem, int a)
{
    int64_t sp = (int64_t)smem.k;
    int64_t ep = (int64_t)smem.k + (int64_t)smem.s;
    const CP_OCC *Lsp = &cp_occ[sp >> CP_SHIFT];
    const CP_OCC *Lep = &cp_occ[ep >> CP_SHIFT];
    __m512i cnt = _mm512_inserti64x4(
        _mm512_castsi256_si512(_mm256_load_si256((const __m256i *)Lsp->cp_count)),
        _mm256_load_si256((const __m256i *)Lep->cp_count), 1);
    __m512i bits = _mm512_inserti64x4(
        _mm512_castsi256_si512(_mm256_load_si256((const __m256i *)Lsp->one_hot_bwt_str)),
        _mm256_load_si256((const __m256i *)Lep->one_hot_bwt_str), 1);
    __m512i msk = _mm512_inserti64x4(
        _mm512_castsi256_si512(_mm256_set1_epi64x((long long)one_hot_mask_array[sp & CP_MASK])),
        _mm256_set1_epi64x((long long)one_hot_mask_array[ep & CP_MASK]), 1);
    __m512i occ = _mm512_add_epi64(cnt, popcnt_epi64_512(_mm512_and_si512(bits, msk)));
    __m256i occ_sp = _mm512_castsi512_si256(occ);
    __m256i occ_ep = _mm512_extracti64x4_epi64(occ, 1);
    __m256i s = _mm256_sub_epi64(occ_ep, occ_sp);
    __m256i k = _mm256_add_epi64(_mm256_loadu_si256((const __m256i *)count), occ_sp);
    // e[b] = sum_{c > b} s[c]
    const __m256i z = _mm256_setzero_si256();
    __m256i t = _mm256_blend_epi32(_mm256_permute4x64_epi64(s, _MM_SHUFFLE(3, 3, 2, 1)), z, 0xC0);
    __m256i t2 = _mm256_add_epi64(t, _mm256_blend_epi32(_mm256_permute4x64_epi64(t, _MM_SHUFFLE(3, 3, 2, 1)), z, 0xC0));
    __m256i e = _mm256_add_epi64(t2, _mm256_blend_epi32(_mm256_permute4x64_epi64(t2, _MM_SHUFFLE(3, 3, 3, 2)), z, 0xF0));
    int64_t sentinel_offset = 0;
    if ((smem.k <= sentinel_index) && ((smem.k + smem.s) > sentinel_index)) sentinel_offset = 1;
    __m256i l = _mm256_add_epi64(e, _mm256_set1_epi64x(smem.l + sentinel_offset));
    __m256i idx = _mm256_set1_epi64x(((int64_t)(2 * a + 1) << 32) | (int64_t)(2 * a));
    smem.k = _mm_cvtsi128_si64(_mm256_castsi256_si128(_mm256_permutevar8x32_epi32(k, idx)));
    smem.l = _mm_cvtsi128_si64(_mm256_castsi256_si128(_mm256_permutevar8x32_epi32(l, idx)));
    smem.s = _mm_cvtsi128_si64(_mm256_castsi256_si128(_mm256_permutevar8x32_epi32(s, idx)));
    return smem;
}

#else
// Never called: smem_simd() is 0 in non-AVX512BW builds.
static inline SMEM bwd_ext_simd(const CP_OCC *, const uint64_t *, const int64_t *, int64_t,
                                SMEM smem, int)
{
    abort();
    return smem;
}
#endif

/* Same arithmetic as FMI_search::backwardExt, inlined here. */
#define BWD_EXT_INLINE(out_, in_, a_)                                         \
    do {                                                                      \
        if (SIMD) {                                                           \
            (out_) = bwd_ext_simd(cp_occ, one_hot_mask_array, count,          \
                                  sentinel_index, (in_), (a_));               \
            break;                                                            \
        }                                                                     \
        SMEM smem__ = (in_);                                                  \
        int64_t k__[4], l__[4], s__[4];                                       \
        for (int b__ = 0; b__ < 4; b__++) {                                   \
            int64_t sp = (int64_t)(smem__.k);                                 \
            int64_t ep = (int64_t)(smem__.k) + (int64_t)(smem__.s);           \
            GET_OCC(sp, b__, occ_id_sp, y_sp, occ_sp, one_hot_bwt_str_c_sp, match_mask_sp); \
            GET_OCC(ep, b__, occ_id_ep, y_ep, occ_ep, one_hot_bwt_str_c_ep, match_mask_ep); \
            k__[b__] = count[b__] + occ_sp;                                   \
            s__[b__] = occ_ep - occ_sp;                                       \
        }                                                                     \
        int64_t sentinel_offset__ = 0;                                        \
        if ((smem__.k <= sentinel_index) && ((smem__.k + smem__.s) > sentinel_index)) \
            sentinel_offset__ = 1;                                            \
        l__[3] = smem__.l + sentinel_offset__;                                \
        l__[2] = l__[3] + s__[3];                                             \
        l__[1] = l__[2] + s__[2];                                             \
        l__[0] = l__[1] + s__[1];                                             \
        smem__.k = k__[(a_)];                                                 \
        smem__.l = l__[(a_)];                                                 \
        smem__.s = s__[(a_)];                                                 \
        (out_) = smem__;                                                      \
    } while (0)

template<int KIND, int SIMD>
void FMI_search::smemBatchedDriver(const uint8_t *enc_qdb,
                                   int32_t *query_pos_array,
                                   const int32_t *intv_array,
                                   const int32_t *rid_array,
                                   int32_t numItems,
                                   const bseq1_t *seq_,
                                   const int32_t *query_cum_len_ar,
                                   int32_t max_readlength,
                                   int32_t minSeedLen,
                                   SMEM *matchArray,
                                   int64_t *numOut)
{
    SmemScratch &S = tls_smem;
    const int variant = tls_smem_variant;
    static const int kVar[8] = {0, 8, 12, 24, 32, 4, 48, 64};
    const int K = ((variant >> 4) & 7) ? kVar[(variant >> 4) & 7] : smem_batch_k();
    const CP_OCC *cp = cp_occ;
    const uint64_t *kt = kmer_tab;
#ifdef SMEM_STATS
    uint64_t st[ST_N] = {0};
    static std::once_flag st_once;
    std::call_once(st_once, []() { atexit(smem_stats_print); });
#endif
    const int ktk = kmer_k;
    const bool useKT = (ktk >= 2) && (ktk <= SMEM_KT_K) && (kt != NULL) && !(variant & 1) &&
                       ((smem_kmer_passes() >> KIND) & 1);

    (void)max_readlength;  // prev arrays are sized per item
    if ((int)S.slotOut.size() < K) S.slotOut.resize(K);
    if (KIND != KIND_SEED && (int)S.slotPrev.size() < K) S.slotPrev.resize(K);
    if (KIND == KIND_ALLPOS && (int)S.slotRounds.size() < K) S.slotRounds.resize(K);
    S.arena.clear();
    if ((int)S.itemStart.size() < numItems) {
        S.itemStart.resize(numItems);
        S.itemCount.resize(numItems);
    }
    if (KIND == KIND_ALLPOS) {
        S.roundArena.clear();
        if ((int)S.itemRoundStart.size() < numItems) {
            S.itemRoundStart.resize(numItems);
            S.itemNumRounds.resize(numItems);
        }
    }

    SmemSlot slots[SMEM_BATCH_K_MAX];
    for (int s = 0; s < K; s++) {
        slots[s].sid = s;
        slots[s].prev = NULL;
        slots[s].out = &S.slotOut[s];
        slots[s].rounds = (KIND == KIND_ALLPOS) ? &S.slotRounds[s] : NULL;
    }
    // prev[] holds at most one entry per forward step from x plus the final
    // SMEM: (len - x) + 1 entries.
    auto ensurePrev = [&](SmemSlot &t, int32_t need) {
        std::vector<SMEM> &v = S.slotPrev[t.sid];
        if ((int64_t)v.size() < (int64_t)need) v.resize(need);
        t.prev = v.data();
    };

    // ------------------------------------------------------------------
    // State-machine helpers.  Each "prepare" function either issues the
    // prefetches needed for the slot's next memory step and returns false
    // (slot pending), or finishes the current (sub)task and returns true.
    // ------------------------------------------------------------------

    // ---- KIND_ALLPOS / KIND_ONEPOS: one SMEM search from position x ----
    auto finishOnePos = [&](SmemSlot &t) SMEM_INLINE {
        if (t.numPrev != 0) {
            SMEM smem = t.prev[0];
            if (((smem.n - smem.m + 1) >= minSeedLen))
                t.out->push_back(smem);
            t.numPrev = 0;
        }
    };
    auto bwdPrepare = [&](SmemSlot &t) SMEM_INLINE -> bool {
        const uint8_t *q = enc_qdb + t.offset;
        if (t.j < 0 || q[t.j] > 3 || t.numPrev == 0) {
            finishOnePos(t);
            return true;
        }
        const int pT = t.numPrev;
        for (int p = 0; p < pT; p++) {
            PF_LINE(cp, t.prev[p].k);
            PF_LINE(cp, t.prev[p].k + t.prev[p].s);
        }
#ifdef SMEM_STATS
        {
            int64_t ln[2 * 512]; int nl = 0;
            for (int p = 0; p < pT && nl < 1000; p++) {
                int64_t c2[2] = {t.prev[p].k >> CP_SHIFT, (t.prev[p].k + t.prev[p].s) >> CP_SHIFT};
                for (int h = 0; h < 2; h++) {
                    bool f = false;
                    for (int u = 0; u < nl; u++) if (ln[u] == c2[h]) { f = true; break; }
                    if (!f) ln[nl++] = c2[h];
                }
            }
            STAT(ST_BWDLINES, nl);
        }
#endif
        return false;
    };
    auto endFwd = [&](SmemSlot &t) SMEM_INLINE -> bool {
        if (t.smem.s >= t.minIntv) {
            t.prev[t.numPrev] = t.smem;
            t.numPrev++;
        }
        SMEM *prev = t.prev;
        int numPrev = t.numPrev;
        for (int p = 0; p < (numPrev / 2); p++) {
            SMEM temp = prev[p];
            prev[p] = prev[numPrev - p - 1];
            prev[numPrev - p - 1] = temp;
        }
        t.phase = PH_BWD;
        t.j = t.x - 1;
        return bwdPrepare(t);
    };
    auto fwdPrepare = [&](SmemSlot &t) SMEM_INLINE -> bool {
        if (t.j < t.len) {
            const uint8_t *q = enc_qdb + t.offset;
            t.nextX = t.j + 1;
            if (q[t.j] < 4) {
                PF_LINE(cp, t.smem.l);
                PF_LINE(cp, t.smem.l + t.smem.s);
                return false;
            }
        }
        return endFwd(t);
    };
    // Start an SMEM search at t.x.  Returns true if it finished without
    // needing memory (ambiguous base, or only cached work).
    auto startOnePos = [&](SmemSlot &t) SMEM_INLINE -> bool {
        const uint8_t *q = enc_qdb + t.offset;
        int x = t.x;
        t.nextX = x + 1;
        uint8_t a = q[x];
        if (a < 4) {
            t.smem.rid = t.rid;
            t.smem.m = x;
            t.smem.n = x;
            t.smem.k = count[a];
            t.smem.l = count[3 - a];
            t.smem.s = count[a + 1] - count[a];
            t.numPrev = 0;
            if (useKT) {
                uint32_t code;
                int L = kt_prefix(q, x, t.len, ktk, &code);
                if (L >= 2) {
                    t.code = code;
                    t.tabLen = L;
                    t.phase = PH_TAB;
                    for (int i = std::max(2, L - 5); i <= L; i++)
                        PF_KT(kt, kt_idx(code, L, i));
                    return false;
                }
            }
            t.phase = PH_FWD;
            t.j = x + 1;
            return fwdPrepare(t);
        }
        return true;
    };
    // PH_TAB: forward steps j = x+1 .. x+tabLen-1 with intervals from the
    // k-mer table instead of backward extensions; same control flow as the
    // PH_FWD step below.
    auto tabFwd = [&](SmemSlot &t) SMEM_INLINE -> bool {
        const int32_t x = t.x;
        const int L = t.tabLen;
        STAT(ST_TABF, 1);
        STAT(ST_TABLV, L - 1);
        SMEM cur = t.smem;
        for (int i = 2; i <= L; i++) {
            int32_t j = x + i - 1;
            SMEM nw = cur;
            kt_get(kt, kt_idx(t.code, L, i), nw);
            nw.n = j;
            t.prev[t.numPrev] = cur;
            t.numPrev += (nw.s != cur.s);
            if (nw.s < t.minIntv) {
                STAT(ST_TABF_STOP, 1);
                t.nextX = j;
                t.smem = cur;
                return endFwd(t);
            }
            cur = nw;
        }
        t.smem = cur;
        t.nextX = x + L;
        t.j = x + L;
        t.phase = PH_FWD;
        return fwdPrepare(t);
    };
    auto fwdStep = [&](SmemSlot &t) SMEM_INLINE -> bool {
        const uint8_t *q = enc_qdb + t.offset;
        STAT(ST_FWDC, 1);
        {
            int j = t.j;
            uint8_t a = q[j];
            SMEM smem_ = t.smem;
            // Forward extension is backward extension with the BWT of reverse complement
            smem_.k = t.smem.l;
            smem_.l = t.smem.k;
            SMEM newSmem_;
            BWD_EXT_INLINE(newSmem_, smem_, 3 - a);
            SMEM newSmem = newSmem_;
            newSmem.k = newSmem_.l;
            newSmem.l = newSmem_.k;
            newSmem.n = j;

            int32_t s_neq_mask = newSmem.s != t.smem.s;
            t.prev[t.numPrev] = t.smem;
            t.numPrev += s_neq_mask;
            if (newSmem.s < t.minIntv) {
                t.nextX = j;
                return endFwd(t);
            }
            t.smem = newSmem;
            t.j = j + 1;
            return fwdPrepare(t);
        }
    };
    auto bwdStep = [&](SmemSlot &t) SMEM_INLINE -> bool {
        const uint8_t *q = enc_qdb + t.offset;
        {
            int j = t.j;
            uint8_t a = q[j];
            SMEM *prev = t.prev;
            int numPrev = t.numPrev;
            int numCurr = 0;
            int curr_s = -1;
            int p;
            STAT(ST_BWDSTEP, 1);
            STAT(ST_BWDOPS, numPrev);
            for (p = 0; p < numPrev; p++) {
                SMEM smem = prev[p];
                SMEM newSmem;
                BWD_EXT_INLINE(newSmem, smem, a);
                newSmem.m = j;
                if ((newSmem.s < t.minIntv) && ((smem.n - smem.m + 1) >= minSeedLen)) {
                    t.out->push_back(smem);
                    break;
                }
                if ((newSmem.s >= t.minIntv) && (newSmem.s != curr_s)) {
                    curr_s = newSmem.s;
                    prev[numCurr++] = newSmem;
                    break;
                }
            }
            p++;
            for (; p < numPrev; p++) {
                SMEM smem = prev[p];
                SMEM newSmem;
                BWD_EXT_INLINE(newSmem, smem, a);
                newSmem.m = j;
                if ((newSmem.s >= t.minIntv) && (newSmem.s != curr_s)) {
                    curr_s = newSmem.s;
                    prev[numCurr++] = newSmem;
                }
            }
            t.numPrev = numCurr;
            if (numCurr == 0)
                return true;  // finishOnePos would be a no-op
            t.j = j - 1;
            return bwdPrepare(t);
        }
    };
    auto stepOnePos = [&](SmemSlot &t) SMEM_INLINE -> bool {
        if (t.phase == PH_TAB) return tabFwd(t);
        if (t.phase == PH_FWD) return fwdStep(t);
        return bwdStep(t);
    };

    // ---- KIND_SEED: pass-3 forward-only seeding over a whole read ----
    // Advance t.x over positions that need no memory; returns true when the
    // read is done, false when a forward step is pending.
    auto seedPrepare = [&](SmemSlot &t) SMEM_INLINE -> bool {
        const uint8_t *q = enc_qdb + t.offset;
        for (;;) {
            // inside a seed: t.j is the next position to extend with
            if (t.j < t.len) {
                t.nextX = t.j + 1;
                if (q[t.j] < 4) {
                    PF_LINE(cp, t.smem.l);
                    PF_LINE(cp, t.smem.l + t.smem.s);
                    return false;
                }
            }
            // seed ended (ambiguous base or end of read): next start
            t.x = t.nextX;
            for (;;) {
                if (t.x >= t.len) return true;
                t.nextX = t.x + 1;
                uint8_t a = q[t.x];
                if (a < 4) {
                    t.smem.rid = t.rid;
                    t.smem.m = t.x;
                    t.smem.n = t.x;
                    t.smem.k = count[a];
                    t.smem.l = count[3 - a];
                    t.smem.s = count[a + 1] - count[a];
                    t.j = t.x + 1;
                    break;
                }
                t.x = t.nextX;
            }
            if (useKT) {
                uint32_t code;
                int L = kt_prefix(q, t.x, t.len, ktk, &code);
                if (L >= 2) {
                    t.code = code;
                    t.tabLen = L;
                    t.phase = PH_TAB;
                    if ((uint32_t)minSeedLen > (uint32_t)L) {
                        PF_KT(kt, kt_idx(code, L, L));
                    } else {
                        for (int i = 2; i <= L; i++)
                            PF_KT(kt, kt_idx(code, L, i));
                    }
                    return false;
                }
            }
        }
    };
    // PH_TAB for pass 3: forward steps j = x+1 .. x+tabLen-1 from the table.
    // While the seed is shorter than minSeedLen no step can end it, so only
    // the last level is needed in that case.
    auto seedTab = [&](SmemSlot &t) SMEM_INLINE -> bool {
        const int32_t x = t.x;
        STAT(ST_SEEDTAB, 1);
        const int L = t.tabLen;
        t.phase = PH_FWD;
        if ((uint32_t)minSeedLen > (uint32_t)L) {
            kt_get(kt, kt_idx(t.code, L, L), t.smem);
            t.smem.n = x + L - 1;
        } else {
            for (int i = 2; i <= L; i++) {
                int32_t j = x + i - 1;
                t.nextX = j + 1;
                kt_get(kt, kt_idx(t.code, L, i), t.smem);
                t.smem.n = j;
                if ((t.smem.s < t.minIntv) && ((t.smem.n - t.smem.m + 1) >= minSeedLen)) {
                    STAT(ST_SEEDTAB_STOP, 1);
                    STAT(ST_SEEDTAB_STOP_EMPTY, t.smem.s == 0);
                    if (t.smem.s > 0)
                        t.out->push_back(t.smem);
                    t.j = t.len;
                    return seedPrepare(t);
                }
            }
            STAT(ST_SEEDTAB_LOOP, 1);
        }
        t.nextX = x + L;
        t.j = x + L;
        return seedPrepare(t);
    };
    auto startSeed = [&](SmemSlot &t) SMEM_INLINE -> bool {
        // emulate "seed ended" at x = 0: set nextX = 0 and j = len
        t.phase = PH_FWD;
        t.nextX = 0;
        t.j = t.len;
        return seedPrepare(t);
    };
    auto seedStep = [&](SmemSlot &t) SMEM_INLINE -> bool {
        const uint8_t *q = enc_qdb + t.offset;
        STAT(ST_SEEDF, 1);
        int j = t.j;
        uint8_t a = q[j];
        SMEM smem_ = t.smem;
        smem_.k = t.smem.l;
        smem_.l = t.smem.k;
        SMEM newSmem_;
        BWD_EXT_INLINE(newSmem_, smem_, 3 - a);
        SMEM newSmem = newSmem_;
        newSmem.k = newSmem_.l;
        newSmem.l = newSmem_.k;
        newSmem.n = j;
        t.smem = newSmem;
        if ((t.smem.s < t.minIntv) && ((t.smem.n - t.smem.m + 1) >= minSeedLen)) {
            if (t.smem.s > 0)
                t.out->push_back(t.smem);
            t.j = t.len;  // break: seed ended, next start at nextX (= j + 1)
            return seedPrepare(t);
        }
        t.j = j + 1;
        return seedPrepare(t);
    };
    auto stepSeed = [&](SmemSlot &t) SMEM_INLINE -> bool {
        if (t.phase == PH_TAB) return seedTab(t);
        return seedStep(t);
    };

    // ---- item management ----
    int32_t nextItem = 0;
    // Pass 1: end of one SMEM search (round) of the read in slot t; start
    // the next one.  Returns true when the read is completely done.
    auto allPosContinue = [&](SmemSlot &t) SMEM_INLINE -> bool {
        for (;;) {
            int32_t c = (int32_t)(t.out->size() - t.roundStart);
            if (c > 0) {
                RoundRec rr;
                rr.round = t.round;
                rr.count = c;
                t.rounds->push_back(rr);
            }
            t.round++;
            t.roundStart = (int32_t)t.out->size();
            t.x = t.nextX;
            if (t.x >= t.len) return true;
            if (!startOnePos(t)) return false;
        }
    };
    auto commit = [&](SmemSlot &t) {
        int32_t it = t.item;
        S.itemStart[it] = (int64_t)S.arena.size();
        S.itemCount[it] = (int32_t)t.out->size();
        S.arena.insert(S.arena.end(), t.out->begin(), t.out->end());
        if (KIND == KIND_ALLPOS) {
            S.itemRoundStart[it] = (int32_t)S.roundArena.size();
            S.itemNumRounds[it] = (int32_t)t.rounds->size();
            S.roundArena.insert(S.roundArena.end(), t.rounds->begin(), t.rounds->end());
        }
        if (KIND == KIND_ONEPOS)
            query_pos_array[it] = t.nextX;
    };
    // Begin item `it` in slot t; returns true if it completed immediately.
    auto begin = [&](SmemSlot &t, int32_t it) -> bool {
        t.item = it;
        t.out->clear();
        if (KIND == KIND_ONEPOS) {
            int32_t rid = rid_array[it];
            t.rid = rid;
            t.len = seq_[rid].l_seq;
            t.offset = query_cum_len_ar[rid];
            t.minIntv = intv_array[it];
            t.x = query_pos_array[it];
            ensurePrev(t, (t.len > t.x ? t.len - t.x : 0) + 1);
            return startOnePos(t);
        } else {
            t.rid = it;
            t.len = seq_[it].l_seq;
            t.offset = query_cum_len_ar[it];
            t.minIntv = (KIND == KIND_ALLPOS) ? 1 : intv_array[it];
            if (KIND == KIND_ALLPOS) {
                t.rounds->clear();
                t.roundStart = 0;
                t.round = 0;
                t.x = 0;
                ensurePrev(t, t.len + 1);
                if (t.x >= t.len) return true;
                if (!startOnePos(t)) return false;
                return allPosContinue(t);
            }
            return startSeed(t);
        }
    };
    // Load the next unfinished item into slot t; returns false if none left.
    auto load = [&](SmemSlot &t) -> bool {
        while (nextItem < numItems) {
            if (!begin(t, nextItem++))
                return true;
            commit(t);
        }
        return false;
    };

    int nActive = 0;
    while (nActive < K && load(slots[nActive]))
        nActive++;

    while (nActive > 0) {
        for (int s = 0; s < nActive; ) {
            SmemSlot &t = slots[s];
            bool done;
            if (KIND == KIND_SEED) {
                done = stepSeed(t);
            } else {
                done = stepOnePos(t);
                if (KIND == KIND_ALLPOS && done)
                    done = allPosContinue(t);
            }
            if (done) {
                commit(t);
                if (!load(t)) {
                    // retire: move the last active slot here (keep its buffers)
                    nActive--;
                    if (s != nActive) {
                        SmemSlot tmp = slots[s];
                        slots[s] = slots[nActive];
                        slots[nActive] = tmp;
                    }
                    continue;
                }
            }
            s++;
        }
    }

#ifdef SMEM_STATS
    st[ST_ITEMS] += numItems;
    for (int i = 0; i < ST_N; i++) g_smem_st[KIND][i] += st[i];
#endif
    // ------------------------------------------------------------------
    // Emit in stock order.
    // ------------------------------------------------------------------
    int64_t n = *numOut;
    const SMEM *arena = S.arena.data();
    if (KIND == KIND_ALLPOS) {
        // Round-major, read order within a round.  Only non-empty rounds
        // are stored; r walks the distinct round ordinals in increasing order.
        S.activeList.clear();
        if ((int)S.cursor.size() < numItems) {
            S.cursor.resize(numItems);
            S.roundCursor.resize(numItems);
        }
        const RoundRec *ra = S.roundArena.data();
        int32_t r = INT32_MAX;
        for (int32_t i = 0; i < numItems; i++) {
            if (S.itemNumRounds[i] > 0) {
                S.activeList.push_back(i);
                S.cursor[i] = S.itemStart[i];
                S.roundCursor[i] = S.itemRoundStart[i];
                if (ra[S.itemRoundStart[i]].round < r) r = ra[S.itemRoundStart[i]].round;
            }
        }
        int32_t *al = S.activeList.data();
        int32_t numActive = (int32_t)S.activeList.size();
        while (numActive > 0) {
            int32_t tail = 0;
            int32_t nextR = INT32_MAX;
            for (int32_t h = 0; h < numActive; h++) {
                int32_t i = al[h];
                int32_t rc = S.roundCursor[i];
                if (ra[rc].round == r) {
                    int32_t c = ra[rc].count;
                    memcpy(&matchArray[n], &arena[S.cursor[i]], c * sizeof(SMEM));
                    n += c;
                    S.cursor[i] += c;
                    rc++;
                    S.roundCursor[i] = rc;
                }
                if (rc < S.itemRoundStart[i] + S.itemNumRounds[i]) {
                    al[tail++] = i;
                    if (ra[rc].round < nextR) nextR = ra[rc].round;
                }
            }
            numActive = tail;
            r = nextR;
        }
    } else {
        for (int32_t i = 0; i < numItems; i++) {
            int32_t c = S.itemCount[i];
            if (c > 0) {
                memcpy(&matchArray[n], &arena[S.itemStart[i]], c * sizeof(SMEM));
                n += c;
            }
        }
    }
    *numOut = n;
    S.trim();
}

#define SMEM_DISPATCH(KIND_, ...)                                   \
    do {                                                            \
        if (SMEM_HAVE_SIMD && smem_simd())                          \
            smemBatchedDriver<KIND_, 1>(__VA_ARGS__);               \
        else smemBatchedDriver<KIND_, 0>(__VA_ARGS__);              \
    } while (0)

void FMI_search::getSMEMsAllPosBatched(const uint8_t *enc_qdb,
                                       int32_t numReads,
                                       const bseq1_t *seq_,
                                       const int32_t *query_cum_len_ar,
                                       int32_t max_readlength,
                                       int32_t minSeedLen,
                                       SMEM *matchArray,
                                       int64_t *__numTotalSmem)
{
    *__numTotalSmem = 0;
    SMEM_DISPATCH(KIND_ALLPOS, enc_qdb, NULL, NULL, NULL, numReads, seq_,
                                   query_cum_len_ar, max_readlength, minSeedLen,
                                   matchArray, __numTotalSmem);
}

void FMI_search::getSMEMsOnePosBatched(const uint8_t *enc_qdb,
                                       int32_t *query_pos_array,
                                       const int32_t *min_intv_array,
                                       const int32_t *rid_array,
                                       int32_t numItems,
                                       const bseq1_t *seq_,
                                       const int32_t *query_cum_len_ar,
                                       int32_t max_readlength,
                                       int32_t minSeedLen,
                                       SMEM *matchArray,
                                       int64_t *__numTotalSmem)
{
    SMEM_DISPATCH(KIND_ONEPOS, enc_qdb, query_pos_array, min_intv_array, rid_array,
                                   numItems, seq_, query_cum_len_ar, max_readlength,
                                   minSeedLen, matchArray, __numTotalSmem);
}

int64_t FMI_search::bwtSeedStrategyBatched(const uint8_t *enc_qdb,
                                           const int32_t *max_intv_array,
                                           int32_t numReads,
                                           const bseq1_t *seq_,
                                           const int32_t *query_cum_len_ar,
                                           int32_t minSeedLen,
                                           SMEM *matchArray)
{
    int32_t max_readlength = 0;
    for (int32_t i = 0; i < numReads; i++)
        if (seq_[i].l_seq > max_readlength) max_readlength = seq_[i].l_seq;
    int64_t n = 0;
    SMEM_DISPATCH(KIND_SEED, enc_qdb, NULL, max_intv_array, NULL, numReads, seq_,
                                 query_cum_len_ar, max_readlength, minSeedLen,
                                 matchArray, &n);
    return n;
}

/* Test hook (BWAOPT_SMEM_KMER_VERIFY=1): exhaustive check of the table.
 * Every k-mer P of every length 1..kmer_k is recomputed independently from
 * scratch, exactly as the kernels walk it: the count-based start interval
 * for P[0], then one forward step per base (swap k/l, backwardExt with 3-a,
 * swap back) with the stock FMI_search::backwardExt, and, in AVX-512BW
 * builds, also with the kernels' bwd_ext_simd.  Each result is compared
 * with the table entry (k, l and s).  Aborts on any mismatch. */
void FMI_search::verify_kmer_table(int nthreads)
{
    const int K = kmer_k;
    auto t0 = std::chrono::steady_clock::now();
    std::atomic<int64_t> bad(0), checked(0), empty(0);
    for (int L = 1; L <= K; L++) {
        const int64_t nk = KT_OFF[L + 1] - KT_OFF[L];
        auto work = [&](int64_t c0, int64_t c1) {
            int64_t b = 0, e = 0;
            for (int64_t c = c0; c < c1; c++) {
                int a0 = (int)((c >> (2 * (L - 1))) & 3);
                SMEM v, w;
                v.k = count[a0];
                v.l = count[3 - a0];
                v.s = count[a0 + 1] - count[a0];
                w = v;
                for (int i = 1; i < L; i++) {
                    int a = (int)((c >> (2 * (L - 1 - i))) & 3);
                    SMEM sv = v; sv.k = v.l; sv.l = v.k;
                    SMEM r = backwardExt(sv, 3 - a);
                    v.k = r.l; v.l = r.k; v.s = r.s;
#if SMEM_HAVE_SIMD
                    SMEM sw = w; sw.k = w.l; sw.l = w.k;
                    SMEM rw = bwd_ext_simd(cp_occ, one_hot_mask_array, count, sentinel_index, sw, 3 - a);
                    w.k = rw.l; w.l = rw.k; w.s = rw.s;
#else
                    w = v;
#endif
                }
                SMEM t;
                kt_get(kmer_tab, KT_OFF[L] + c, t);
                if (t.k != v.k || t.l != v.l || t.s != v.s ||
                    w.k != v.k || w.l != v.l || w.s != v.s) {
                    if (b < 5)
                        fprintf(stderr, "[SMEM-KT] verify MISMATCH L=%d code=%ld table=(%ld,%ld,%ld) "
                                "stepwise=(%ld,%ld,%ld) simd=(%ld,%ld,%ld)\n", L, (long)c,
                                (long)t.k, (long)t.l, (long)t.s, (long)v.k, (long)v.l, (long)v.s,
                                (long)w.k, (long)w.l, (long)w.s);
                    b++;
                }
                e += (v.s == 0);
            }
            bad += b;
            empty += e;
            checked += c1 - c0;
        };
        int use = (nk >= 4096) ? nthreads : 1;
        std::vector<std::thread> th;
        int64_t chunk = (nk + use - 1) / use;
        for (int i = 0; i < use; i++) {
            int64_t c0 = i * chunk, c1 = std::min(nk, c0 + chunk);
            if (c0 < c1) th.emplace_back(work, c0, c1);
        }
        for (auto &x : th) x.join();
    }
    // Informational: the kernels start from the count-based 1-mer interval;
    // report whether one backward step from the full interval agrees.
    int full_ok = 1;
    for (int a = 0; a < 4; a++) {
        SMEM f; f.k = 0; f.l = 0; f.s = reference_seq_len;
        SMEM r = backwardExt(f, a);
        if (r.k != count[a] || r.s != count[a + 1] - count[a] || r.l != count[3 - a]) full_ok = 0;
    }
    fprintf(stderr, "[SMEM-KT] verify: 1-mer intervals from one backward step of the full interval %s the count-based start\n",
            full_ok ? "equal" : "differ from");
    double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    fprintf(stderr, "[SMEM-KT] verify: %ld k-mers (lengths 1..%d), %ld with empty interval, %ld mismatches, %.1f s\n",
            (long)checked.load(), K, (long)empty.load(), (long)bad.load(), sec);
    if (bad.load() != 0) {
        fprintf(stderr, "[SMEM-KT] verify FAILED\n");
        exit(EXIT_FAILURE);
    }
}

/* Replacement for sortSMEMs (qsort with compare_smem: rid asc, m asc, n desc)
 * followed by the per-read ks_introsort(intv_lt1: m asc, n asc) in
 * mem_collect_smem.  The combined result is ordered by (rid, m, n) ascending;
 * only the relative order of entries with equal (rid, m, n) depends on the two
 * algorithms.  Such entries describe the same substring of the same read, so
 * their (k, l, s) agree and the order among them does not change any byte.
 * This is checked for every tie: if two tied entries ever differ, the array
 * is left untouched and the caller runs the stock sort instead.
 * Counting sort by rid (stable) into scratch, then a sort on (m, n) per read. */
namespace {
struct SortScratch {
    std::vector<SMEM> buf;
    std::vector<int64_t> start;
    std::vector<int64_t> cur;
};
thread_local SortScratch tls_sort;

static inline uint64_t smem_key(const SMEM &a)
{
    return ((uint64_t)a.m << 32) | (uint64_t)a.n;
}
}

bool FMI_search::sortSMEMsFast(SMEM *a, int64_t n, int32_t numReads)
{
    if (n <= 1) return true;
    if (numReads <= 0) return false;
    SortScratch &S = tls_sort;
    S.start.assign((size_t)numReads + 1, 0);
    for (int64_t i = 0; i < n; i++) {
        if (a[i].rid >= (uint32_t)numReads) return false;
        S.start[a[i].rid + 1]++;
    }
    for (int32_t r = 0; r < numReads; r++) S.start[r + 1] += S.start[r];
    if ((int64_t)S.buf.size() < n) S.buf.resize(n);
    SMEM *b = S.buf.data();
    S.cur.assign(S.start.begin(), S.start.end() - 1);
    for (int64_t i = 0; i < n; i++) b[S.cur[a[i].rid]++] = a[i];
    auto lt = [](const SMEM &x, const SMEM &y) { return smem_key(x) < smem_key(y); };
    for (int32_t r = 0; r < numReads; r++) {
        int64_t lo = S.start[r], hi = S.start[r + 1];
        int64_t m = hi - lo;
        if (m < 2) continue;
        SMEM *g = b + lo;
        if (m <= 24) {
            for (int64_t i = 1; i < m; i++) {
                SMEM v = g[i];
                uint64_t kv = smem_key(v);
                int64_t j = i;
                while (j > 0 && smem_key(g[j - 1]) > kv) { g[j] = g[j - 1]; j--; }
                g[j] = v;
            }
        } else {
            std::sort(g, g + m, lt);
        }
        for (int64_t i = 1; i < m; i++) {
            if (smem_key(g[i]) == smem_key(g[i - 1]) &&
                (g[i].k != g[i - 1].k || g[i].l != g[i - 1].l || g[i].s != g[i - 1].s))
                return false;
        }
    }
    memcpy(a, b, n * sizeof(SMEM));
    if (S.buf.size() > (1u << 17)) { std::vector<SMEM>().swap(S.buf); }
    return true;
}
