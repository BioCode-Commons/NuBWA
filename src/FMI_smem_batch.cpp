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
#include <atomic>
#include <mutex>
#include <type_traits>
#ifdef BWAOPT_PASS3_TABLE
#include <chrono>
#include <exception>
#include <thread>
#endif
#include "FMI_search.h"
#ifdef BWAOPT_FULL_SA_INDEX
#include "full_fm_index.h"
#endif
#ifdef BWAOPT_CROSS_WITNESS_PILOT
#include "cross_witness.h"
#endif
#ifdef BWAOPT_REPEAT_PREFIX
#include "macro.h"
#include "repeat_prefix.h"
#ifdef BWAOPT_TEXT_SA_INDEX
#include "paired_fm_index.h"
#endif
#endif

#if BWAOPT_HAVE_CROSS_WITNESS
static bool cross_witness_partial_enabled()
{
    static const bool enabled = [] {
        const char *value = std::getenv("BWAOPT_CROSS_WITNESS_PARTIAL");
        return value && value[0] == '1' && value[1] == '\0';
    }();
    return enabled;
}

// The caller has checked the whole span against the attested text length.
static int exact_prefix(const uint8_t *query, const uint8_t *text, int length)
{
    constexpr uint64_t noncanonical = 0xfcfcfcfcfcfcfcfcULL;
    int j = 0;
    for (; j + 8 <= length; j += 8) {
        uint64_t q, t;
        std::memcpy(&q, query + j, 8);
        std::memcpy(&t, text + j, 8);
        const uint64_t difference = (q ^ t) | (q & noncanonical);
        if (difference)
            return j + __builtin_ctzll(difference) / 8; // x86 byte order
    }
    while (j < length && query[j] < 4 && query[j] == text[j]) ++j;
    return j;
}
#endif

// The SIMD occurrence count needs AVX-512BW (512-bit vpshufb/vpsadbw); other
// builds (sse41/sse42/avx/avx2) always use the scalar batched path.
#if __AVX512BW__
#define SMEM_HAVE_SIMD 1
#else
#define SMEM_HAVE_SIMD 0
#endif

#if SMEM_HAVE_SIMD && defined(BWAOPT_FM_VPOPCNTDQ_PILOT) && defined(__GNUC__)
#define SMEM_HAVE_VPOPCNTDQ 1
#else
#define SMEM_HAVE_VPOPCNTDQ 0
#endif

#if defined(BWAOPT_SHORT_PARENT_PILOT) && defined(BWAOPT_PASS3_TABLE) && \
    !defined(BWAOPT_EXPERIMENTAL) && !defined(SMEM_STATS)
#define SMEM_HAVE_SHORT_PARENT 1
#else
#define SMEM_HAVE_SHORT_PARENT 0
#endif

#define SMEM_BATCH_K_DEFAULT 16
#define SMEM_BATCH_K_MAX 256

int FMI_search::smem_batch_k()
{
    static int k = []() {
        int v = SMEM_BATCH_K_DEFAULT;
#ifdef BWAOPT_EXPERIMENTAL
        const char *e = getenv("BWAOPT_SMEM_K");
        if (e != NULL && *e) {
            v = atoi(e);
            if (v < 1) v = 1;
            if (v > SMEM_BATCH_K_MAX) v = SMEM_BATCH_K_MAX;
        }
#endif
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
#ifdef BWAOPT_EXPERIMENTAL
        const char *e = getenv("BWAOPT_SMEM_SIMD");
        return (e != NULL && *e) ? (atoi(e) != 0) : 1;
#else
        return 1;
#endif
    }();
    return v;
}

int FMI_search::smem_simd_built()
{
    return SMEM_HAVE_SIMD;
}

#ifdef BWAOPT_EXPERIMENTAL
// Test-only A/B variant of the calling thread (see BWAOPT_SMEM_ROTATE in
// bwamem.cpp): bits 4-6 = K override (8,12,24,32,4,48,64).
static thread_local int tls_smem_variant = 0;
void FMI_search::smem_set_variant(int v)
{
    tls_smem_variant = v;
}

#endif
namespace {

enum { KIND_ALLPOS = 0, KIND_ONEPOS = 1, KIND_SEED = 2 };
enum { PH_FWD = 0, PH_BWD = 1, PH_SEED_TABLE = 2, PH_REPEAT = 3, PH_WITNESS = 4, PH_ANNOTATION = 5, PH_FULL_LOCATE = 10, PH_FULL_TEXT = 11 };
#ifdef BWAOPT_FULL_SA_INDEX
enum { PH_PREFIX_P1 = 15, PH_PREFIX_SEED = 16 };

// The second result is consumed only by a later, otherwise ordinary step.
// Matching the complete numeric interval and base makes reuse independent of
// parent compaction, query coordinates, and intervening phase transitions.
struct FullPairCache {
    paired_fm::Interval input{}, second{};
    unsigned base = 0;
    bool valid = false;
};

static inline bool full_pair_matches(const FullPairCache &cache, const SMEM &input,
                                     unsigned base, bool reverse = false)
{
    return cache.valid && cache.base == base && cache.input.size == uint64_t(input.s) &&
           cache.input.k == uint64_t(reverse ? input.l : input.k) &&
           cache.input.l == uint64_t(reverse ? input.k : input.l);
}

static bool full_prefix_code(const uint8_t *query, unsigned width, uint32_t &code)
{
    code = 0;
    for (unsigned i = 0; i < width; ++i) {
        if (query[i] >= 4) return false;
        code = (code << 2) | query[i];
    }
    return true;
}
#define HAVE_INTERNAL_TABLE (pass3_table || (pass3_k == 10 && full_index_ && full_index_->seed_table_k() == 10))
#else
#define HAVE_INTERNAL_TABLE (pass3_table != nullptr)
#endif

#if SMEM_HAVE_SHORT_PARENT
constexpr int short_word = 10;
enum { PH_FWD_SHORT = 6, PH_SHORT_TABLE = 7, PH_BWD_SHORT = 8 };

static bool short_parent_enabled(const int64_t *count, int table_k, int min_seed, int max_read)
{
    static const bool enabled = [] {
        const char *value = getenv("BWAOPT_SHORT_PARENT");
        return value && strcmp(value, "1") == 0;
    }();
    if (!enabled || table_k != short_word || min_seed <= short_word || max_read > 255)
        return false;
    // Stock remembers the preceding width in an int during coalescing.
    for (int b = 0; b < 4; ++b)
        if (count[b + 1] - count[b] > INT32_MAX) return false;
    return true;
}
#endif

#if SMEM_HAVE_VPOPCNTDQ
constexpr int RANK_VPOPCNTDQ = 2;

static bool smem_vpopcntdq_enabled()
{
    static const bool enabled = [] {
        const char *value = getenv("BWAOPT_FM_VPOPCNTDQ");
        const bool requested = value && strcmp(value, "1") == 0;
        const bool capable = __builtin_cpu_supports("avx512vpopcntdq") != 0;
#ifdef BWAOPT_FM_VPOPCNTDQ_VERIFY
        const char *override = getenv("BWAOPT_FM_VPOPCNTDQ_FORCE_UNSUPPORTED");
        const bool forced = override && strcmp(override, "1") == 0;
        const bool selected = requested && capable && !forced;
        fprintf(stderr, "[FM-VPOPCNTDQ] requested=%d capable=%d forced=%d selected=%d\n",
                requested, capable, forced, selected);
        return selected;
#else
        return requested && capable;
#endif
    }();
    return enabled;
}
#endif

#ifdef BWAOPT_PASS3_TABLE
template<int K> static inline bool pass3_code(const uint8_t *window, uint32_t &code)
{
    static_assert(K == 10 || K == 11, "unsupported pass-3 table width");
    uint64_t bases;
    memcpy(&bases, window, sizeof bases);
    if (bases & 0xfcfcfcfcfcfcfcfcULL) return false;
    bases = __builtin_bswap64(bases);
    bases = (bases | (bases >> 6)) & 0x000f000f000f000fULL;
    bases = (bases | (bases >> 12)) & 0x000000ff000000ffULL;
    code = (uint32_t)(bases | (bases >> 24)) & 0xffff;
    for (int i = 8; i < K; ++i) {
        if (window[i] > 3) return false;
        code = code * 4 + window[i];
    }
    return true;
}
#endif

#ifdef BWAOPT_REPEAT_PREFIX
struct RepeatNode {
    SMEM interval;
    int first, last;
};

struct RepeatBuild {
    repeat_prefix::TruePositionWalk witness;
    uint64_t text;
    RepeatNode node;
    RepeatNode ancestors[8]; // midpoint tree for at most 255 output intervals
    int depth;
    int next, end;
    bool forward;
};
#endif

// Pass 1: one non-empty SMEM search ("round") of a read: its ordinal among
// the read's rounds and the number of SMEMs it produced.
struct RoundRec {
    int32_t round;
    int32_t count;
};

struct SmemSlot {
#ifdef BWAOPT_FULL_SA_INDEX
    FullPairCache forward_pair, pivot_pair, repeat_pair;
#endif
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
#ifdef BWAOPT_FULL_SA_INDEX
    std::vector<std::vector<FullPairCache> > slotPairs;
#endif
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
#ifdef BWAOPT_FULL_SA_INDEX
        b += vbytes(slotPairs);
        for (const auto &pairs : slotPairs) b += vbytes(pairs);
#endif
        return b;
    }
    void trim() {
        if (bytes() <= (size_t)SMEM_SCRATCH_BUDGET) return;
        vfree(slotPrev); vfree(slotOut); vfree(slotRounds); vfree(arena);
        vfree(itemStart); vfree(itemCount); vfree(roundArena); vfree(itemRoundStart);
        vfree(itemNumRounds); vfree(activeList); vfree(cursor); vfree(roundCursor);
#ifdef BWAOPT_FULL_SA_INDEX
        vfree(slotPairs);
#endif
    }
};

thread_local SmemScratch tls_smem;

#define SMEM_INLINE __attribute__((always_inline))
#define PF_LINE(cp, idx) _mm_prefetch((const char *)(&(cp)[(idx) >> CP_SHIFT]), _MM_HINT_T0)

/* Work counters for analysis builds (-DSMEM_STATS); compiled out otherwise. */
enum { ST_ITEMS, ST_FWDC, ST_BWDSTEP, ST_BWDOPS, ST_BWDLINES, ST_SEEDF,
       ST_FWD_SINGLETON, ST_FWD_SINGLE_MATCH, ST_FWD_SINGLE_SENTINEL,
       ST_REP_LOCATE, ST_REP_MARKS, ST_REP_FULL, ST_REP_PARTIAL, ST_REP_EMPTY,
       ST_REP_OUTPUT, ST_REP_REBUILD, ST_REP_RIGHT_REJECT, ST_REP_LEFT_REJECT, ST_REP_LF, ST_N };
#ifdef SMEM_STATS
static std::atomic<uint64_t> g_smem_st[3][ST_N];
static std::once_flag smem_stats_once;
static const char *st_names[ST_N] = {
    "items", "fwd_computed", "bwd_steps", "bwd_ops", "bwd_distinct_lines", "seed_fwd_computed",
    "fwd_singletons", "fwd_singleton_matches", "fwd_singleton_sentinel",
    "rep_locate", "rep_marks", "rep_full", "rep_partial", "rep_empty",
    "rep_output", "rep_rebuild", "rep_right_reject", "rep_left_reject", "rep_lf"
};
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
} // namespace

#if SMEM_HAVE_SIMD
/* SIMD occurrence counting for both checkpoints of one backward extension.
 * cp_occ lines are 64B: cp_count[4] (int64) followed by one_hot_bwt_str[4].
 * 512-bit: lanes 0-3 = sp line, lanes 4-7 = ep line. */
template<int SIMD>
static inline __m512i popcnt_epi64_512(__m512i v)
{
#if SMEM_HAVE_VPOPCNTDQ
    if constexpr (SIMD == RANK_VPOPCNTDQ) {
        // The driver is selected before entering the native slot loop.
        // Scope the instruction to that specialization at the stock target.
        __m512i result;
        asm("vpopcntq {%1, %0|%0, %1}" : "=v"(result) : "v"(v));
        return result;
    }
#endif
#if defined(__AVX512VPOPCNTDQ__) && !SMEM_HAVE_VPOPCNTDQ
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

template<int SIMD>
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
    __m512i occ = _mm512_add_epi64(cnt, popcnt_epi64_512<SIMD>(_mm512_and_si512(bits, msk)));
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
template<int SIMD>
static inline SMEM bwd_ext_simd(const CP_OCC *, const uint64_t *, const int64_t *, int64_t,
                                SMEM smem, int)
{
    abort();
    return smem;
}
#endif

static inline int64_t checkpoint_rank(const CP_OCC &line, uint64_t mask, int base)
{
    return line.cp_count[base] + _mm_countbits_64(line.one_hot_bwt_str[base] & mask);
}

#ifdef BWAOPT_REPEAT_PREFIX
// Select the witness backend once for this batch. The grouped chaining
// locator applies a low-coordinate projection, which a witness cannot use.
class FMI_search::RepeatLocator {
    const FMI_search &fmi;
#ifdef BWAOPT_TEXT_SA_INDEX
    const paired_fm::TextSamples *samples;
    const paired_fm::LegacyView legacy;
#endif

    void prefetch_legacy(uint64_t row) const {
#if SA_COMPRESSION
        if (row & SA_COMPX_MASK) {
            PF_LINE(fmi.cp_occ, row);
            return;
        }
        row >>= SA_COMPX;
#endif
        _mm_prefetch(reinterpret_cast<const char *>(fmi.sa_ms_byte + row), _MM_HINT_T0);
        _mm_prefetch(reinterpret_cast<const char *>(fmi.sa_ls_word + row), _MM_HINT_T0);
    }

public:
    explicit RepeatLocator(const FMI_search &owner, [[maybe_unused]] bool enabled)
        : fmi(owner)
#ifdef BWAOPT_TEXT_SA_INDEX
        , samples(enabled ? owner.text_samples_.get() : nullptr)
        , legacy(samples ? owner.text_sa_view() : paired_fm::LegacyView{})
#endif
    {}

    bool start(repeat_prefix::TruePositionWalk &walk, uint64_t row) const {
        if (row >= uint64_t(fmi.reference_seq_len)) return false;
        walk = {row, 0, 0, repeat_prefix::TruePositionWalk::Stage::Start};
#ifdef BWAOPT_FULL_SA_INDEX
        if (fmi.full_index_) {
            fmi.full_index_->prefetch(row);
            return true;
        }
#endif
#ifdef BWAOPT_TEXT_SA_INDEX
        if (samples) {
            samples->start_true_position(legacy, walk);
            return true;
        }
#endif
        if (!fmi.sa_ms_byte || !fmi.sa_ls_word) return false;
        prefetch_legacy(row);
        return true;
    }

    repeat_prefix::LocateResult step(repeat_prefix::TruePositionWalk &walk, uint64_t &position) const {
        using Result = repeat_prefix::LocateResult;
#ifdef BWAOPT_FULL_SA_INDEX
        if (fmi.full_index_) {
            position = fmi.full_index_->true_position(walk.row);
            return Result::Found;
        }
#endif
#ifdef BWAOPT_TEXT_SA_INDEX
        if (samples) return samples->step_true_position(legacy, walk, position);
#endif
        if (walk.row == uint64_t(fmi.sentinel_index)) {
            position = walk.distance;
            return Result::Found;
        }
#if SA_COMPRESSION
        if (walk.row & SA_COMPX_MASK) {
            const CP_OCC &tile = fmi.cp_occ[walk.row >> CP_SHIFT];
            const unsigned offset = walk.row & CP_MASK;
            const uint64_t bit = uint64_t(1) << (CP_MASK - offset);
            const unsigned a = 2 * bool((tile.one_hot_bwt_str[2] | tile.one_hot_bwt_str[3]) & bit) +
                               bool((tile.one_hot_bwt_str[1] | tile.one_hot_bwt_str[3]) & bit);
            walk.row = fmi.count[a] + checkpoint_rank(tile, fmi.one_hot_mask_array[offset], a);
            if (walk.row >= uint64_t(fmi.reference_seq_len) ||
                ++walk.distance >= uint64_t(fmi.reference_seq_len)) return Result::Invalid;
            prefetch_legacy(walk.row);
            return Result::Pending;
        }
        const uint64_t slot = walk.row >> SA_COMPX;
#else
        const uint64_t slot = walk.row;
#endif
        position = walk.distance + ((uint64_t(uint8_t(fmi.sa_ms_byte[slot])) << 32) | fmi.sa_ls_word[slot]);
        return position < uint64_t(fmi.reference_seq_len) ? Result::Found : Result::Invalid;
    }
};

#ifdef BWAOPT_REPEAT_VERIFY_LOCATE
bool FMI_search::repeat_witness_position(uint64_t row, uint64_t &position) const
{
    RepeatLocator locator(*this, true);
    repeat_prefix::TruePositionWalk walk;
    if (!locator.start(walk, row)) return false;
    repeat_prefix::LocateResult result;
    do {
        result = locator.step(walk, position);
    } while (result == repeat_prefix::LocateResult::Pending);
    return result == repeat_prefix::LocateResult::Found;
}
#endif
#endif

template<int BASE>
static inline SMEM bwd_ext_rank(const CP_OCC *cp_occ, const uint64_t *masks,
                                const int64_t *count, int64_t sentinel_index, SMEM smem)
{
    const int64_t sp = smem.k;
    const int64_t ep = sp + smem.s;
    const CP_OCC &start = cp_occ[sp >> CP_SHIFT];
    const CP_OCC &end = cp_occ[ep >> CP_SHIFT];
    const uint64_t start_mask = masks[sp & CP_MASK];
    const uint64_t end_mask = masks[ep & CP_MASK];
    const int64_t start_rank = checkpoint_rank(start, start_mask, BASE);
    const int64_t size = checkpoint_rank(end, end_mask, BASE) - start_rank;

    // The four base counts plus the sentinel account for every row in [sp, ep).
    // Use that identity for A and C to count the rows preceding the opposite interval.
    if constexpr (BASE == 0) {
        smem.l += smem.s - size;
    } else if constexpr (BASE == 1) {
        const int64_t a_size = checkpoint_rank(end, end_mask, 0) -
                               checkpoint_rank(start, start_mask, 0);
        smem.l += smem.s - size - a_size;
    } else {
        smem.l += sp <= sentinel_index && sentinel_index < ep;
        if constexpr (BASE == 2)
            smem.l += checkpoint_rank(end, end_mask, 3) - checkpoint_rank(start, start_mask, 3);
    }
    smem.k = count[BASE] + start_rank;
    smem.s = size;
    return smem;
}

/* Same arithmetic as FMI_search::backwardExt, inlined here. */
#define BWD_EXT_INLINE(out_, in_, a_)                                         \
    do {                                                                      \
        if (SIMD) {                                                           \
            (out_) = bwd_ext_simd<SIMD>(cp_occ, one_hot_mask_array, count,    \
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

#ifdef BWAOPT_PASS3_TABLE
void FMI_search::build_pass3_table(int nthreads, int min_seed_len)
{
    const char *setting = getenv("BWAOPT_PASS3_TABLE");
    if (pass3_table) return;
    int k = setting && !strcmp(setting, "10") ? 10 : setting && !strcmp(setting, "11") ? 11 : 0;
#ifdef BWAOPT_FULL_SA_INDEX
    // Keep the short-parent/witness K10 capability independent of the selected
    // prefix width. A selected K10 shares the persisted payload, not a copy.
    if (full_index_) k = 10;
#endif
    if (!k || min_seed_len < k || reference_seq_len <= 0 ||
        uint64_t(reference_seq_len) > pass3_mask) return;
#ifdef BWAOPT_FULL_SA_INDEX
    if (full_index_ && full_index_->seed_table_k() == 10) {
        pass3_k = 10;
        return;
    }
#endif
    static_assert(sizeof(Pass3Entry) == 16, "pass-3 entry layout");
    const auto start = std::chrono::steady_clock::now();
    const uint32_t entries = uint32_t(1) << (2 * k);
    const size_t bytes = size_t(entries) * sizeof(Pass3Entry);
    void *memory = nullptr;
    if (posix_memalign(&memory, 64, bytes) != 0) {
        fprintf(stderr, "[PASS3-TABLE] allocation unavailable for %zu bytes\n", bytes);
        return;
    }
    auto *table = static_cast<Pass3Entry *>(memory);
    const auto first = [&](uint8_t a) {
        SMEM interval{};
        interval.k = count[a];
        interval.l = count[3 - a];
        interval.s = count[a + 1] - count[a];
        return interval;
    };
    const auto stock_forward = [&](SMEM p, uint8_t a) {
        std::swap(p.k, p.l);
        p = backwardExt(p, 3 - a);
        std::swap(p.k, p.l);
        return p;
    };

    // All four forward children reuse the same two checkpoints. Compute the
    // ranks of the opposite interval bounds and use backwardExt's exact
    // sentinel-inclusive offsets. Each child, including an empty one,
    // becomes the next parent. Only the completed K-level is retained.
    const auto fill = [&](auto &self, int depth, uint32_t code, int64_t k_start,
                          int64_t l_start, int64_t width) -> void {
        if (depth == k) {
            table[code] = {uint64_t(k_start) | ((uint64_t(width) & 0xffffff) << 40),
                           uint64_t(l_start) | (uint64_t(width) >> 24 << 40)};
            return;
        }
#ifdef BWAOPT_FULL_SA_INDEX
        if (full_index_) {
            for (unsigned a = 0; a < 4; ++a) {
                const auto child = full_index_->extend(
                    {uint64_t(l_start), uint64_t(k_start), uint64_t(width)}, 3 - a);
                self(self, depth + 1, code * 4 + a, child.l, child.k, child.size);
            }
            return;
        }
#endif
        const int64_t sp = l_start, ep = l_start + width;
        const CP_OCC &low = cp_occ[sp >> CP_SHIFT];
        const CP_OCC &high = cp_occ[ep >> CP_SHIFT];
        const uint64_t low_mask = one_hot_mask_array[sp & CP_MASK];
        const uint64_t high_mask = one_hot_mask_array[ep & CP_MASK];
        int64_t start = k_start + (sp <= sentinel_index && sentinel_index < ep);
        for (int a = 0; a < 4; ++a) {
            const int b = 3 - a;
            const int64_t before = low.cp_count[b] + _mm_countbits_64(low.one_hot_bwt_str[b] & low_mask);
            const int64_t after = high.cp_count[b] + _mm_countbits_64(high.one_hot_bwt_str[b] & high_mask);
            const int64_t size = after - before;
            self(self, depth + 1, code * 4 + a, start, count[b] + before, size);
            start += size;
        }
    };
    constexpr int prefix = 3;
    constexpr int roots = 1 << (2 * prefix);
    const int threads = std::max(1, std::min(roots, nthreads));
    const auto build = [&](int thread) {
        for (int code = roots * thread / threads; code < roots * (thread + 1) / threads; ++code) {
            SMEM root = first(code >> 4);
            root = stock_forward(root, (code >> 2) & 3);
            root = stock_forward(root, code & 3);
            fill(fill, prefix, code, root.k, root.l, root.s);
        }
    };
    std::thread workers[roots - 1];
    int launched = 0;
    for (int i = 1; i < threads; ++i) {
        try {
            workers[launched] = std::thread(build, i);
            ++launched;
        } catch (const std::exception &) {
            build(i);
        }
    }
    build(0);
    for (int i = 0; i < launched; ++i) workers[i].join();
    const double build_ms = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - start).count();

    const char *verify = getenv("BWAOPT_PASS3_TABLE_VERIFY");
    if (verify && !strcmp(verify, "1")) {
        size_t empty = 0;
        for (uint32_t code = 0; code < entries; ++code) {
            uint8_t window[11];
            for (int i = 0; i < k; ++i) window[i] = (code >> (2 * (k - 1 - i))) & 3;
            uint32_t repacked = 0;
            const bool canonical = k == 10 ? pass3_code<10>(window, repacked) :
                                              pass3_code<11>(window, repacked);
            SMEM expected = first(window[0]);
            for (int i = 1; i < k; ++i) expected = stock_forward(expected, window[i]);
            const auto entry = table[code];
            const uint64_t size = (entry.start_low_width >> 40) |
                ((entry.opposite_high_width >> 40) << 24);
            if (!canonical || repacked != code || (entry.start_low_width & pass3_mask) != uint64_t(expected.k) ||
                (entry.opposite_high_width & pass3_mask) != uint64_t(expected.l) || size != uint64_t(expected.s)) {
                fprintf(stderr, "[PASS3-TABLE] verification failed for K=%d code=%u\n", k, code);
                free(table);
                abort();
            }
            empty += size == 0;
        }
        fprintf(stderr, "[PASS3-TABLE] verified K=%d entries=%u empty=%zu\n", k, entries, empty);
    }
    pass3_table = table;
    pass3_k = k;
    fprintf(stderr, "[PASS3-TABLE] K=%d entries=%u bytes=%zu workers=%d build_ms=%.3f\n",
            k, entries, bytes, launched + 1, build_ms);
}
#endif

template<int KIND, int SIMD, int TABLE_K, bool REPEAT>
#if SMEM_HAVE_VPOPCNTDQ
__attribute__((noinline))
#endif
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
                                   int64_t *numOut,
                                   const SMEM *parents,
                                   const int64_t *parent_indices)
{
#if SMEM_HAVE_VPOPCNTDQ && defined(BWAOPT_FM_VPOPCNTDQ_VERIFY)
    static const bool traced = [] {
        fprintf(stderr, "[FM-VPOPCNTDQ-DRIVER] kind=%d rank=%d table=%d repeat=%d\n",
                KIND, SIMD, TABLE_K, REPEAT);
        return true;
    }();
    (void)traced;
#endif
    SmemScratch &S = tls_smem;
#ifdef BWAOPT_EXPERIMENTAL
    const int variant = tls_smem_variant;
    static const int kVar[8] = {0, 8, 12, 24, 32, 4, 48, 64};
    const int K = ((variant >> 4) & 7) ? kVar[(variant >> 4) & 7] : smem_batch_k();
#else
    const int K = SMEM_BATCH_K_DEFAULT;
#endif
    const CP_OCC *cp = cp_occ;
#ifdef BWAOPT_FULL_SA_INDEX
    const auto *full = full_index_.get();
    const unsigned prefix_width = full ? full->seed_table_k() : 0;
    auto fullExtend = [&](SMEM interval, unsigned base, int next_base, FullPairCache &cache) SMEM_INLINE {
        const paired_fm::Interval input{uint64_t(interval.k), uint64_t(interval.l), uint64_t(interval.s)};
        paired_fm::Interval result;
        if (full_pair_matches(cache, interval, base)) {
            result = cache.second;
            cache.valid = false;
        } else if (next_base >= 0 && next_base < 4) {
            const auto pair = full->extend_two(input, base, unsigned(next_base));
            result = pair.first;
            cache.input = pair.first;
            cache.second = pair.second;
            cache.base = unsigned(next_base);
            cache.valid = true;
        } else {
            result = full->extend(input, base);
            cache.valid = false;
        }
        interval.k = result.k; interval.l = result.l; interval.s = result.size;
        return interval;
    };
#endif
    auto prefetchRank = [&](int64_t row) SMEM_INLINE {
#ifdef BWAOPT_FULL_SA_INDEX
        if (full) { full->prefetch_rank(row); return; }
#endif
        PF_LINE(cp, row);
    };
#ifdef BWAOPT_PASS3_TABLE
    auto prefetchShort = [&](uint32_t code) SMEM_INLINE {
#ifdef BWAOPT_FULL_SA_INDEX
        if (!pass3_table && full) { full->prefetch_seed(code); return; }
#endif
        _mm_prefetch(reinterpret_cast<const char *>(pass3_table + code), _MM_HINT_T0);
    };
#endif
#ifdef BWAOPT_P2_PIVOT_PILOT
    constexpr bool pivot_build = SMEM_HAVE_SHORT_PARENT && KIND == KIND_ONEPOS && TABLE_K == 10;
    struct PivotJob {
        SMEM pivot;  // longest lazy suffix q[pivot.m..x] available numerically
        int right_limit;
        bool native_restart;
    };
    enum { PIVOT_LEFT = 12, PIVOT_CATCH_UP = 13, PIVOT_RIGHT = 14 };
    PivotJob pivot_jobs[pivot_build ? SMEM_BATCH_K_MAX : 1];
    static const bool pivot_enabled = [] {
        const char *value = getenv("BWAOPT_P2_PIVOT");
        return value && !strcmp(value, "1");
    }();
#ifdef BWAOPT_P2_PIVOT_AUDIT
    static const bool force_pivot_restart = [] {
        const char *value = getenv("BWAOPT_P2_PIVOT_FORCE_RESTART");
        return value && !strcmp(value, "1");
    }();
    if constexpr (KIND == KIND_ONEPOS)
        std::fprintf(stderr, "[P2-PIVOT-ITEMS] count=%d\n", numItems);
#endif
    auto pivot_transition = [&](const SmemSlot &t, bool right) SMEM_INLINE {
#ifdef BWAOPT_FULL_SA_INDEX
        if (full) {
            const int position = right ? int(t.smem.n) + 1 : t.j;
            const unsigned base = enc_qdb[t.offset + position];
            if (full_pair_matches(t.forward_pair, t.smem, right ? 3 - base : base, right))
                return false;
        }
#endif
        const int64_t bound = right ? t.smem.l : t.smem.k;
        prefetchRank(bound);
        prefetchRank(bound + t.smem.s);
        return false;
    };
    auto pivot_prepare_left = [&](SmemSlot &t) SMEM_INLINE {
        const uint8_t *q = enc_qdb + t.offset;
        if (t.j < 0 || q[t.j] >= 4) {
            if (t.smem.n - t.smem.m + 1 >= minSeedLen) t.out->push_back(t.smem);
            return true;
        }
        t.phase = PIVOT_LEFT;
        return pivot_transition(t, false);
    };
    auto prefetchPivotAnchor = [&](const SmemSlot &t, const SMEM &anchor) SMEM_INLINE {
#ifdef BWAOPT_FULL_SA_INDEX
        const int position = int(anchor.m) - 1;
        if (full && position >= 0 && position < t.len &&
            full_pair_matches(t.pivot_pair, anchor, enc_qdb[t.offset + position])) return;
#endif
        prefetchRank(anchor.k);
        prefetchRank(anchor.k + anchor.s);
    };
#endif
#ifdef SMEM_STATS
    uint64_t st[ST_N] = {0};
    std::call_once(smem_stats_once, []() { atexit(smem_stats_print); });
#endif
    (void)max_readlength;  // prev arrays are sized per item
    if ((int)S.slotOut.size() < K) S.slotOut.resize(K);
    if (KIND != KIND_SEED && (int)S.slotPrev.size() < K) S.slotPrev.resize(K);
#ifdef BWAOPT_FULL_SA_INDEX
    if (full && KIND != KIND_SEED && (int)S.slotPairs.size() < K) S.slotPairs.resize(K);
#endif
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
#ifdef BWAOPT_FULL_SA_INDEX
        if (full && int64_t(S.slotPairs[t.sid].size()) < need) S.slotPairs[t.sid].resize(need);
#endif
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
#if SMEM_HAVE_SHORT_PARENT
    constexpr bool defer = KIND != KIND_SEED && TABLE_K == short_word;
    auto shortInterval = [&](int code, int rid, int begin) SMEM_INLINE {
        SMEM interval{};
        interval.rid = rid;
        interval.m = begin;
        interval.n = begin + short_word - 1;
#ifdef BWAOPT_FULL_SA_INDEX
        if (!pass3_table && full) {
            const auto entry = full->seed_interval(code);
            interval.k = entry.k; interval.l = entry.l; interval.s = entry.size;
            return interval;
        }
#endif
        const Pass3Entry &entry = pass3_table[code];
        interval.k = entry.start_low_width & pass3_mask;
        interval.l = entry.opposite_high_width & pass3_mask;
        interval.s = (entry.start_low_width >> 40) |
            ((entry.opposite_high_width >> 40) << 24);
        return interval;
    };
#endif
    auto bwdPrepare = [&](SmemSlot &t) SMEM_INLINE -> bool {
        const uint8_t *q = enc_qdb + t.offset;
        bool pending = false;
#if SMEM_HAVE_SHORT_PARENT
        if constexpr (defer) {
            if (t.phase == PH_BWD_SHORT) {
                // Current x and final forward end delimit the pending ends.
                const int first = t.x - (short_word - 1);
                const int last = int(t.smem.n) - (short_word - 1);
                if (t.numPrev == 0) {
                    // Empty steps above the first possible activation do no work.
                    while (t.j > last && t.j >= 0 && q[t.j] < 4) --t.j;
                }
                pending = t.j >= first;
                int code = -1;
                if (t.j >= 0 && q[t.j] < 4 && pending && t.j <= last) {
                    uint32_t word;
                    if (t.smem.k >= 0) {
                        // Adjacent activation starts shift one base to the left.
                        word = (uint32_t(t.smem.k) >> 2) | (uint32_t(q[t.j]) << (2 * (short_word - 1)));
                        code = word;
                    } else if (pass3_code<short_word>(q + t.j, word)) {
                        code = word;
                    }
                    if (code >= 0)
                        prefetchShort(code);
                }
                // Forward state is dead. Keep the lookup code and last viable end here.
                t.smem.k = code;
            }
        }
#endif
        if (t.j < 0 || q[t.j] > 3 || (t.numPrev == 0 && !pending)) {
            finishOnePos(t);
            return true;
        }
        const int pT = t.numPrev;
        for (int p = 0; p < pT; p++) {
#ifdef BWAOPT_FULL_SA_INDEX
            if (full && full_pair_matches(S.slotPairs[t.sid][p], t.prev[p], q[t.j])) continue;
#endif
            prefetchRank(t.prev[p].k);
            prefetchRank(t.prev[p].k + t.prev[p].s);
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
#if defined(BWAOPT_P2_PIVOT_PILOT) && SMEM_HAVE_SHORT_PARENT
        if constexpr (pivot_build) {
            auto &job = pivot_jobs[t.sid];
            // Keep the native forward frontier construction and nextX. Take
            // over only with a live parent in the ordinary deferred route.
            if (pivot_enabled && !job.native_restart && t.phase == PH_FWD_SHORT &&
                minSeedLen >= short_word && t.minIntv >= 2 && t.smem.s >= t.minIntv &&
                t.smem.n - t.x + 1 >= short_word) {
                const int a = enc_qdb[t.offset + t.x];
                job.pivot = t.smem;
                job.pivot.n = t.x;
                job.pivot.k = count[a];
                job.pivot.l = count[3 - a];
                job.pivot.s = count[a + 1] - count[a];
                t.j = t.x - 1;
#ifdef BWAOPT_P2_PIVOT_AUDIT
                std::fprintf(stderr, "[P2-PIVOT] admitted read=%d item=%d pivot=%d\n", t.rid, t.item, t.x);
#endif
                return pivot_prepare_left(t);
            }
        }
#endif
        bool keep = true;
#if SMEM_HAVE_SHORT_PARENT
        bool deferred = false;
        if constexpr (defer) {
            deferred = t.phase == PH_FWD_SHORT;
            keep = !deferred || int(t.smem.n) - t.x + 1 >= short_word;
        }
#endif
        if (t.smem.s >= t.minIntv && keep) {
            t.prev[t.numPrev] = t.smem;
            t.numPrev++;
        }
        SMEM *prev = t.prev;
        int numPrev = t.numPrev;
#ifdef BWAOPT_FULL_SA_INDEX
        if (full)
            for (int p = 0; p < numPrev; ++p) S.slotPairs[t.sid][p].valid = false;
#endif
        for (int p = 0; p < (numPrev / 2); p++) {
            SMEM temp = prev[p];
            prev[p] = prev[numPrev - p - 1];
            prev[numPrev - p - 1] = temp;
        }
        t.phase = PH_BWD;
#if SMEM_HAVE_SHORT_PARENT
        if constexpr (defer) {
            if (deferred) {
                t.phase = PH_BWD_SHORT;
                t.smem.k = -1;
            }
        }
#endif
        t.j = t.x - 1;
        return bwdPrepare(t);
    };
#if BWAOPT_HAVE_CROSS_WITNESS
    auto *reuse = cross_witness::block;
    if (reuse && !reuse->reconstruct) {
        reuse->reconstruct = +[](FMI_search *owner, const uint8_t *query, SMEM seed) {
            const unsigned base = query[seed.n];
            SMEM result = seed;
            result.k = owner->count[base];
            result.l = owner->count[3 - base];
            result.s = owner->count[base + 1] - owner->count[base];
            for (int j = int(seed.n) - 1; j >= int(seed.m); --j)
                result = owner->backwardExt(result, query[j]);
            if (result.s != 1 || (seed.k >= 0 && seed.k != result.k)) std::abort();
            return result;
        };
    }
    const bool full_enabled = KIND == KIND_ALLPOS && TABLE_K == 10 && reuse &&
        K == SMEM_BATCH_K_DEFAULT && minSeedLen == 19 && max_readlength <= 255 &&
        pass3_k == 10 &&
#ifdef BWAOPT_FULL_SA_INDEX
        (full || (text_samples_ && text_samples_->stride() == 8)) &&
#else
        text_samples_ && text_samples_->stride() == 8 &&
#endif
        repeat_annotation;
    const bool partial_enabled = full_enabled && cross_witness_partial_enabled();
    constexpr int min_partial_gain = 24;
#ifdef BWAOPT_CROSS_WITNESS_PARTIAL_TRACE
    const bool trace_partial = std::getenv("BWAOPT_CROSS_WITNESS_PARTIAL_TRACE") != nullptr;
#endif

    struct FullJob {
        repeat_prefix::TruePositionWalk walk;
        uint64_t coordinate;
        int resume;
        bool used;
    };
    FullJob full_jobs[KIND == KIND_ALLPOS ? SMEM_BATCH_K_DEFAULT : 1];
    const RepeatLocator full_locator(*this, full_enabled);
#endif
    auto fwdPrepare = [&](SmemSlot &t) SMEM_INLINE -> bool {
#if BWAOPT_HAVE_CROSS_WITNESS
        if constexpr (KIND == KIND_ALLPOS) {
            if (full_enabled && t.x == 0 && t.smem.s == 1 && t.len >= 64 && t.len - t.j >= 32) {
                auto &job = full_jobs[t.sid];
                if (!job.used) {
                    job.used = true;
                    CROSS_WITNESS_COUNT(reuse, p1_tries);
                    if (full_locator.start(job.walk, t.smem.k)) {
                        job.resume = t.phase;
                        t.phase = PH_FULL_LOCATE;
                        return false;
                    }
                }
            }
        }
#endif
        if (t.j < t.len) {
            const uint8_t *q = enc_qdb + t.offset;
            t.nextX = t.j + 1;
            if (q[t.j] < 4) {
#ifdef BWAOPT_FULL_SA_INDEX
                if (full && full_pair_matches(t.forward_pair, t.smem, 3 - q[t.j], true)) return false;
#endif
                prefetchRank(t.smem.l);
                prefetchRank(t.smem.l + t.smem.s);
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
            t.phase = PH_FWD;
            t.j = x + 1;
#ifdef BWAOPT_FULL_SA_INDEX
            t.forward_pair.valid = false;
            if constexpr (KIND == KIND_ALLPOS) {
                uint32_t code;
                // At x=0 there is no backward sweep. A nonempty prefix can
                // skip shorter parents because only the longest can emit.
                if (full && x == 0 && t.minIntv == 1 && t.len - x >= int(prefix_width) &&
                    full_prefix_code(q + x, prefix_width, code)) {
                    t.phase = PH_PREFIX_P1;
                    t.j = code;
                    full->prefetch_seed(code);
                    return false;
                }
            }
#endif
#if SMEM_HAVE_SHORT_PARENT
            if constexpr (defer) {
                if (t.minIntv > 0 && t.smem.s >= t.minIntv) {
                    t.phase = PH_FWD_SHORT;
                    uint32_t code;
                    if (t.len - x >= short_word && pass3_code<short_word>(q + x, code)) {
                        t.phase = PH_SHORT_TABLE;
                        t.j = code;
                        prefetchShort(code);
                        return false;
                    }
                }
            }
#endif
            return fwdPrepare(t);
        }
        return true;
    };
    auto fwdExtend = [&](SMEM interval, int a) SMEM_INLINE {
#ifdef BWAOPT_FULL_SA_INDEX
        if (full) {
            const auto result = full->extend({uint64_t(interval.k), uint64_t(interval.l), uint64_t(interval.s)}, a);
            interval.k = result.k; interval.l = result.l; interval.s = result.size;
            return interval;
        }
#endif
        if constexpr (KIND == KIND_ALLPOS) {
            if (interval.s == 1) {
                STAT(ST_FWD_SINGLETON, 1);
                STAT(ST_FWD_SINGLE_SENTINEL, interval.k == sentinel_index);
                const CP_OCC &checkpoint = cp[interval.k >> CP_SHIFT];
                const int offset = interval.k & CP_MASK;
                const uint64_t bits = checkpoint.one_hot_bwt_str[a];
                if ((bits >> (CP_MASK - offset)) & 1) {
                    // The sole row matched, so the opposite start stays put.
                    STAT(ST_FWD_SINGLE_MATCH, 1);
                    interval.k = count[a] + checkpoint.cp_count[a] +
                        _mm_countbits_64(bits & one_hot_mask_array[offset]);
                    return interval;
                }
            }
        }
        SMEM extended;
        BWD_EXT_INLINE(extended, interval, a);
        return extended;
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
#ifdef BWAOPT_FULL_SA_INDEX
            if (full) {
                const int next = j + 1 < t.len && q[j + 1] < 4 ? 3 - q[j + 1] : -1;
                newSmem_ = fullExtend(smem_, 3 - a, next, t.forward_pair);
            } else
#endif
                newSmem_ = fwdExtend(smem_, 3 - a);
            SMEM newSmem = newSmem_;
            newSmem.k = newSmem_.l;
            newSmem.l = newSmem_.k;
            newSmem.n = j;

            int32_t s_neq_mask = newSmem.s != t.smem.s;
#if SMEM_HAVE_SHORT_PARENT
            if constexpr (defer) {
                if (t.phase != PH_FWD_SHORT || j - t.x >= short_word) {
                    t.prev[t.numPrev] = t.smem;
                    t.numPrev += s_neq_mask;
                }
            } else
#endif
            {
                t.prev[t.numPrev] = t.smem;
                t.numPrev += s_neq_mask;
            }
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
            STAT(ST_BWDSTEP, 1);
            STAT(ST_BWDOPS, numPrev);
            auto extendPrev = [&](auto base) SMEM_INLINE {
                auto extend = [&](SMEM smem, int parent) SMEM_INLINE {
#ifdef BWAOPT_FULL_SA_INDEX
                    if (full) {
                        const int next = j > 0 && q[j - 1] < 4 ? q[j - 1] : -1;
                        return fullExtend(smem, a, next, S.slotPairs[t.sid][parent]);
                    }
#endif
                    if constexpr (KIND == KIND_ONEPOS) {
                        return bwd_ext_rank<decltype(base)::value>(
                            cp, one_hot_mask_array, count, sentinel_index, smem);
                    } else {
                        SMEM newSmem;
                        BWD_EXT_INLINE(newSmem, smem, a);
                        return newSmem;
                    }
                };
                int curr_s = -1;
                int p;
                for (p = 0; p < numPrev; p++) {
                    SMEM smem = prev[p];
                    SMEM newSmem = extend(smem, p);
                    newSmem.m = j;
                    if ((newSmem.s < t.minIntv) && ((smem.n - smem.m + 1) >= minSeedLen)) {
                        t.out->push_back(smem);
                        break;
                    }
                    if ((newSmem.s >= t.minIntv) && (newSmem.s != curr_s)) {
                        curr_s = newSmem.s;
                        prev[numCurr] = newSmem;
#ifdef BWAOPT_FULL_SA_INDEX
                        if (full) S.slotPairs[t.sid][numCurr] = S.slotPairs[t.sid][p];
#endif
                        ++numCurr;
                        break;
                    }
                }
                p++;
                for (; p < numPrev; p++) {
                    SMEM newSmem = extend(prev[p], p);
                    newSmem.m = j;
                    if ((newSmem.s >= t.minIntv) && (newSmem.s != curr_s)) {
                        curr_s = newSmem.s;
                        prev[numCurr] = newSmem;
#ifdef BWAOPT_FULL_SA_INDEX
                        if (full) S.slotPairs[t.sid][numCurr] = S.slotPairs[t.sid][p];
#endif
                        ++numCurr;
                    }
                }
            };
            if constexpr (KIND == KIND_ONEPOS) {
                // All parents at this backward step use the same query base.
                switch (a) {
                    case 0: extendPrev(std::integral_constant<int, 0>{}); break;
                    case 1: extendPrev(std::integral_constant<int, 1>{}); break;
                    case 2: extendPrev(std::integral_constant<int, 2>{}); break;
                    case 3: extendPrev(std::integral_constant<int, 3>{}); break;
                }
            } else {
                extendPrev(std::integral_constant<int, 0>{});
            }
#if SMEM_HAVE_SHORT_PARENT
            if constexpr (defer) {
                if (t.phase == PH_BWD_SHORT) {
                    if (t.smem.k >= 0) {
                        const SMEM candidate = shortInterval(t.smem.k, t.rid, j);
                        if (candidate.s >= t.minIntv && (numCurr == 0 || candidate.s != prev[numCurr - 1].s)) {
                            prev[numCurr] = candidate;
#ifdef BWAOPT_FULL_SA_INDEX
                            if (full) S.slotPairs[t.sid][numCurr].valid = false;
#endif
                            ++numCurr;
                        }
                    }
                    t.numPrev = numCurr;
                    t.j = j - 1;
                    return bwdPrepare(t);
                }
            }
#endif
            t.numPrev = numCurr;
            if (numCurr == 0)
                return true;  // finishOnePos would be a no-op
            t.j = j - 1;
            return bwdPrepare(t);
        }
    };
#ifdef BWAOPT_P2_PIVOT_PILOT
    auto pivot_step = [&](SmemSlot &t) SMEM_INLINE -> bool {
        auto &job = pivot_jobs[t.sid];
        const uint8_t *q = enc_qdb + t.offset;
        const auto restart = [&]() SMEM_INLINE {
#ifdef BWAOPT_P2_PIVOT_AUDIT
            std::fprintf(stderr, "[P2-PIVOT] restart read=%d item=%d pivot=%d rollback=%zu\n",
                         t.rid, t.item, t.x, t.out->size());
#endif
            job.native_restart = true;
            t.out->clear();  // Uncommitted, private output for this item only.
            return startOnePos(t);
        };
        const auto prepend = [&](const SMEM &value, int a, int position, bool anchor) SMEM_INLINE {
#ifdef BWAOPT_FULL_SA_INDEX
            if (full) {
                const int next = position > 0 && q[position - 1] < 4 ? q[position - 1] : -1;
                return fullExtend(value, a, next, anchor ? t.pivot_pair : t.forward_pair);
            }
#endif
            switch (a) {
                case 0: return bwd_ext_rank<0>(cp, one_hot_mask_array, count, sentinel_index, value);
                case 1: return bwd_ext_rank<1>(cp, one_hot_mask_array, count, sentinel_index, value);
                case 2: return bwd_ext_rank<2>(cp, one_hot_mask_array, count, sentinel_index, value);
                default: return bwd_ext_rank<3>(cp, one_hot_mask_array, count, sentinel_index, value);
            }
        };
        if (t.phase == PIVOT_LEFT) {
            SMEM next = prepend(t.smem, q[t.j], t.j, false);
            if (next.s >= t.minIntv) {
                next.m = t.j--;
                t.smem = next;
                return pivot_prepare_left(t);
            }
            if (t.smem.n - t.smem.m + 1 >= minSeedLen) t.out->push_back(t.smem);
#ifdef BWAOPT_P2_PIVOT_AUDIT
            if (force_pivot_restart && !t.out->empty()) return restart();
#endif
            if (t.smem.n == t.x) return true;
            job.right_limit = t.smem.n - 1;
            t.phase = PIVOT_CATCH_UP;
            prefetchPivotAnchor(t, job.pivot);
            return false;
        }
        if (t.phase == PIVOT_CATCH_UP) {
            const int j = job.pivot.m - 1;
            if (j < t.j || q[j] >= 4) return restart();
            SMEM next = prepend(job.pivot, q[j], j, true);
            if (next.s < t.minIntv) return true;
            next.m = j;
            job.pivot = next;
            if (j > t.j) {
                prefetchPivotAnchor(t, next);
                return false;
            }
            t.smem = next;
            if (job.right_limit == t.x) {
                --t.j;
                return pivot_prepare_left(t);
            }
            t.phase = PIVOT_RIGHT;
            return pivot_transition(t, true);
        }

        const int j = t.smem.n + 1;
        if (j > job.right_limit || j >= t.len || q[j] >= 4) return restart();
        SMEM reverse = t.smem;
        std::swap(reverse.k, reverse.l);
        SMEM next;
#ifdef BWAOPT_FULL_SA_INDEX
        if (full) {
            const int following = j < job.right_limit && j + 1 < t.len && q[j + 1] < 4 ? 3 - q[j + 1] : -1;
            next = fullExtend(reverse, 3 - q[j], following, t.forward_pair);
        } else
#endif
            next = fwdExtend(reverse, 3 - q[j]);
        if (next.s >= t.minIntv) {
            std::swap(next.k, next.l);
            next.n = j;
            t.smem = next;
            if (j < job.right_limit) return pivot_transition(t, true);
        }
        --t.j;
        return pivot_prepare_left(t);
    };
#endif
    auto stepOnePos = [&](SmemSlot &t) SMEM_INLINE -> bool {
#ifdef BWAOPT_FULL_SA_INDEX
        if (t.phase == PH_PREFIX_P1) {
            const auto candidate = full->seed_interval(t.j);
            t.phase = PH_FWD;
#if SMEM_HAVE_SHORT_PARENT
            if constexpr (defer) t.phase = PH_FWD_SHORT;
#endif
            t.j = t.x + 1;
            if (candidate.size >= uint64_t(t.minIntv)) {
                t.smem.k = candidate.k; t.smem.l = candidate.l; t.smem.s = candidate.size;
                t.smem.n = t.x + prefix_width - 1;
                t.j = t.nextX = t.x + prefix_width;
            }
            return fwdPrepare(t);
        }
#endif
#ifdef BWAOPT_P2_PIVOT_PILOT
        if constexpr (pivot_build) {
            if (t.phase >= PIVOT_LEFT && t.phase <= PIVOT_RIGHT) return pivot_step(t);
        }
#endif
#if BWAOPT_HAVE_CROSS_WITNESS
        if constexpr (KIND == KIND_ALLPOS) {
            if (t.phase == PH_FULL_LOCATE || t.phase == PH_FULL_TEXT) {
                auto &job = full_jobs[t.sid];
                if (t.phase == PH_FULL_LOCATE) {
                    using Result = repeat_prefix::LocateResult;
                    const auto result = full_locator.step(job.walk, job.coordinate);
                    if (result == Result::Pending) return false;
                    if (result == Result::Found && job.coordinate < reuse->reference->length &&
                        uint64_t(t.len) <= reuse->reference->length - job.coordinate) {
                        const auto *start = reuse->reference->text + job.coordinate;
                        _mm_prefetch(start, _MM_HINT_T0);
                        if (t.len > 64) _mm_prefetch(start + 64, _MM_HINT_T0);
                        if (t.len > 128) _mm_prefetch(start + 128, _MM_HINT_T0);
                        if (t.len > 192) _mm_prefetch(start + 192, _MM_HINT_T0);
                        t.phase = PH_FULL_TEXT;
                        return false;
                    }
                } else {
                    const uint8_t *query = enc_qdb + t.offset;
                    const uint8_t *text = reuse->reference->text + job.coordinate;
                    const int matched = partial_enabled ? exact_prefix(query, text, t.len)
                        : cross_witness::exact_read(query, text, t.len) ? t.len : 0;
                    const bool full = matched == t.len;
                    const bool partial = partial_enabled && !full && matched >= t.j + min_partial_gain;
#ifdef BWAOPT_CROSS_WITNESS_PARTIAL_TRACE
                    if (trace_partial && partial_enabled)
                        std::fprintf(stderr, "[CROSS-PREFIX-PROBE] read=%d pending=%d matched=%d len=%d stop=%s commit=%d\n",
                                     seq_[t.rid].id, t.j, matched, t.len,
                                     full ? "end" : query[matched] >= 4 ? "ambig" : "miss", full || partial);
#endif
                    if (full || partial) {
                        // At x=0 only the longest parent can emit. Extending a
                        // verified singleton does not change its forward row.
                        t.smem.n = matched - 1;
                        t.smem.l = -int64_t(job.coordinate) - 1;
                        t.out->push_back(t.smem);
                        reuse->remember(t.smem, job.coordinate);
                        if (full) CROSS_WITNESS_COUNT(reuse, p1_full);
                        // Canonical failure is itself the next pivot. The
                        // stock ambiguity branch skips the ambiguous base.
                        t.nextX = matched + (!full && query[matched] >= 4);
                        return true;
                    }
                }
                t.phase = job.resume;
                return fwdPrepare(t);
            }
        }
#endif
#if SMEM_HAVE_SHORT_PARENT
        if constexpr (defer) {
            if (t.phase == PH_SHORT_TABLE) {
                const SMEM candidate = shortInterval(t.j, t.rid, t.x);
                t.phase = PH_FWD_SHORT;
                t.j = t.x + 1;
                if (candidate.s >= t.minIntv) {
                    t.smem = candidate;
                    t.j = t.nextX = t.x + short_word;
                }
                return fwdPrepare(t);
            }
            if (t.phase == PH_FWD_SHORT) return fwdStep(t);
        }
#endif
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
#ifdef BWAOPT_FULL_SA_INDEX
                    if (full && full_pair_matches(t.forward_pair, t.smem, 3 - q[t.j], true)) return false;
#endif
                    prefetchRank(t.smem.l);
                    prefetchRank(t.smem.l + t.smem.s);
                    return false;
                }
            }
            // seed ended (ambiguous base or end of read): next start
            t.x = t.nextX;
            for (;;) {
                if (t.x >= t.len) return true;
#if BWAOPT_HAVE_CROSS_WITNESS
                if constexpr (KIND == KIND_SEED && TABLE_K == 10) {
                    if (reuse && repeat_annotation && minSeedLen == 20 && t.minIntv == 20 &&
                        t.len - t.x >= 20) {
                        const auto p = reuse->certify(t.rid, t.x, [&](uint64_t g) {
                            return repeat_annotation->unique_twenty(g);
                        });
                        if (p >= 0) {
                            SMEM hit{};
                            hit.rid = t.rid;
                            hit.m = t.x;
                            hit.n = t.x + 19;
                            hit.k = -p - 1;
                            hit.l = -1;
                            hit.s = 1;
                            t.out->push_back(hit);
                            CROSS_WITNESS_COUNT(reuse, p3_tags);
                            t.x += 20;
                            continue;
                        }
                    }
                }
#endif
                t.nextX = t.x + 1;
                uint8_t a = q[t.x];
                if (a < 4) {
                    t.smem.rid = t.rid;
                    t.smem.m = t.x;
#ifdef BWAOPT_FULL_SA_INDEX
                    t.forward_pair.valid = false;
                    uint32_t prefix_code;
                    if (full && minSeedLen >= int(prefix_width) && t.len - t.x >= int(prefix_width) &&
                        full_prefix_code(q + t.x, prefix_width, prefix_code)) {
                        t.phase = PH_PREFIX_SEED;
                        t.j = prefix_code;
                        full->prefetch_seed(prefix_code);
                        return false;
                    }
#endif
#ifdef BWAOPT_PASS3_TABLE
                    if constexpr (KIND == KIND_SEED && TABLE_K != 0) {
                        uint32_t code;
                        if (t.len - t.x >= TABLE_K && pass3_code<TABLE_K>(q + t.x, code)) {
                            t.phase = PH_SEED_TABLE;
                            t.j = code;  // Native next position is restored after the lookup.
                            prefetchShort(code);
                            return false;
                        }
                    }
#endif
                    t.smem.n = t.x;
                    t.smem.k = count[a];
                    t.smem.l = count[3 - a];
                    t.smem.s = count[a + 1] - count[a];
                    t.j = t.x + 1;
                    break;
                }
                t.x = t.nextX;
            }
        }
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
#ifdef BWAOPT_FULL_SA_INDEX
        if (full) {
            const int next = j + 1 < t.len && q[j + 1] < 4 ? 3 - q[j + 1] : -1;
            newSmem_ = fullExtend(smem_, 3 - a, next, t.forward_pair);
        } else
#endif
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
#ifdef BWAOPT_FULL_SA_INDEX
        if (t.phase == PH_PREFIX_SEED) {
            const auto entry = full->seed_interval(t.j);
            t.phase = PH_FWD;
            t.smem.k = entry.k; t.smem.l = entry.l; t.smem.s = entry.size;
            t.nextX = t.x + prefix_width;
            t.smem.n = t.nextX - 1;
            t.j = t.nextX;
            // Stock never tests termination on the initial single base.
            if (prefix_width > 1 && minSeedLen == int(prefix_width) && t.smem.s < t.minIntv) {
                if (t.smem.s > 0) t.out->push_back(t.smem);
                t.j = t.len;
            }
            return seedPrepare(t);
        }
#endif
#ifdef BWAOPT_PASS3_TABLE
        if constexpr (KIND == KIND_SEED && TABLE_K != 0) {
            if (t.phase == PH_SEED_TABLE) {
                t.phase = PH_FWD;
#ifdef BWAOPT_FULL_SA_INDEX
                if (!pass3_table && full) {
                    const auto entry = full->seed_interval(t.j);
                    t.smem.k = entry.k; t.smem.l = entry.l; t.smem.s = entry.size;
                } else
#endif
                {
                const Pass3Entry &entry = pass3_table[t.j];
                t.smem.k = entry.start_low_width & pass3_mask;
                t.smem.l = entry.opposite_high_width & pass3_mask;
                t.smem.s = (entry.start_low_width >> 40) |
                    ((entry.opposite_high_width >> 40) << 24);
                }
                t.nextX = t.x + TABLE_K;
                t.smem.n = t.nextX - 1;
                t.j = t.nextX;
                // With a minimum of K, the Kth base is the first legal
                // termination. A zero-width interval still advances nextX.
                if (minSeedLen == TABLE_K && t.smem.s < t.minIntv) {
                    if (t.smem.s > 0)
                        t.out->push_back(t.smem);
                    t.j = t.len;
                }
                return seedPrepare(t);
            }
        }
#endif
        return seedStep(t);
    };

#ifdef BWAOPT_REPEAT_PREFIX
    RepeatBuild repeat_builds[REPEAT ? SMEM_BATCH_K_MAX : 1];
    const RepeatLocator locator(*this, REPEAT);
    auto canTryRepeat = [&](const SmemSlot &t, const SMEM &parent) {
        const int left = parent.m, right = parent.n;
        const uint8_t a = enc_qdb[t.offset + t.x];
        return t.minIntv == 2 && parent.s == 1 && left <= t.x && right >= t.x &&
               right < t.len && right - left < int(repeat_prefix::cap) &&
               a < 4 && count[a + 1] - count[a] >= 2;
    };

    auto repeatGeometry = [&](SmemSlot &t, const SMEM &parent) -> bool {
        const int left = parent.m, right = parent.n;
        const uint8_t *q = enc_qdb + t.offset;
        uint64_t text = repeat_builds[t.sid].text;
        uint64_t mark = repeat_annotation->seek(text);
        STAT(ST_REP_MARKS, 1);
        int value = repeat_annotation->value(text, mark);
        if (value <= 0) return false;
        const bool left_boundary = left == 0 || q[left - 1] >= 4;
        const bool right_boundary = right + 1 == t.len || q[right + 1] >= 4;
        int longest = t.x - 1 + std::min(value, right - t.x + 1);
        if (longest == right && !right_boundary) {
            STAT(ST_REP_RIGHT_REJECT, 1);
            return false;
        }

        // Save the same next-start value as the ordinary one-position sweep.
        t.nextX = longest + 1 + (longest == right && right + 1 < t.len);

        auto save = [&](int start, int end) {
            if (end - start + 1 >= minSeedLen) {
                SMEM hit{};
                hit.rid = t.rid;
                hit.m = start;
                hit.n = end;
                t.out->push_back(hit);
            }
        };
        int start = t.x;
        int end = longest;
        while (start > left) {
            --start;
            --text;
            mark = repeat_annotation->previous(mark);
            STAT(ST_REP_MARKS, 1);
            value = repeat_annotation->value(text, mark);
            if (value < 0) {
                t.out->clear();
                return false;
            }
            end = start - 1 + std::min(value, right - start + 1);
            if (end < longest) save(start + 1, longest);
            if (end < t.x) break;
            longest = end;
        }
        if (end >= t.x) {
            if (!left_boundary) {
                STAT(ST_REP_LEFT_REJECT, 1);
                t.out->clear();
                return false;
            }
            save(left, longest);
        }

        STAT(left == 0 && right == t.len - 1 ? ST_REP_FULL : ST_REP_PARTIAL, 1);
        STAT(ST_REP_OUTPUT, t.out->size());
        if (t.out->empty()) STAT(ST_REP_EMPTY, 1);
        return true;
    };

    auto repeatExtend = [&](SmemSlot &t, SMEM interval, int base, int next_base) {
        STAT(ST_REP_REBUILD, 1);
#ifdef BWAOPT_FULL_SA_INDEX
        if (full) return fullExtend(interval, base, next_base, t.repeat_pair);
#endif
        switch (base) {
            case 0: return bwd_ext_rank<0>(cp, one_hot_mask_array, count, sentinel_index, interval);
            case 1: return bwd_ext_rank<1>(cp, one_hot_mask_array, count, sentinel_index, interval);
            case 2: return bwd_ext_rank<2>(cp, one_hot_mask_array, count, sentinel_index, interval);
            default: return bwd_ext_rank<3>(cp, one_hot_mask_array, count, sentinel_index, interval);
        }
    };

    auto prefetchRepeat = [&](SmemSlot &t, RepeatBuild &job) {
#ifdef BWAOPT_FULL_SA_INDEX
        if (full) {
            const unsigned base = enc_qdb[t.offset + job.next];
            if (full_pair_matches(t.repeat_pair, job.node.interval, job.forward ? 3 - base : base)) return;
        }
#endif
        // A forward edge stores the reverse-complement interval while it runs.
        prefetchRank(job.node.interval.k);
        prefetchRank(job.node.interval.k + job.node.interval.s);
    };

    // An output subtree reuses the exact interval for the intersection of
    // its two children. Pause each edge at the next prefetched FM lookup.
    auto scheduleRepeatChild = [&](SmemSlot &t, RepeatBuild &job) -> bool {
        auto &out = *t.out;
        auto &node = job.node;
        if (node.first != node.last) {
            const int mid = (node.first + node.last) / 2;
            job.ancestors[job.depth++] = node;
            job.next = out[node.last].n + 1;
            job.end = out[mid].n;
            job.forward = true;
            node.last = mid;
            std::swap(node.interval.k, node.interval.l);
        } else {
            out[node.first].k = node.interval.k;
            out[node.first].l = node.interval.l;
            out[node.first].s = node.interval.s;
            if (job.depth == 0) return true;
            node = job.ancestors[--job.depth];
            const int mid = (node.first + node.last) / 2;
            job.next = out[node.first].m - 1;
            job.end = out[mid + 1].m;
            job.forward = false;
            node.first = mid + 1;
        }
        prefetchRepeat(t, job);
        return false;
    };

    auto beginRepeat = [&](SmemSlot &t) -> bool {
        if (t.out->empty()) return true;
        const auto &out = *t.out;
        const uint8_t a = enc_qdb[t.offset + out[0].m];
        RepeatBuild &job = repeat_builds[t.sid];
        job.node = {SMEM{}, 0, int(out.size()) - 1};
        job.node.interval.k = count[a];
        job.node.interval.l = count[3 - a];
        job.node.interval.s = count[a + 1] - count[a];
        job.depth = 0;
        job.next = out[0].m + 1;
        job.end = out.back().n;
        job.forward = true;
        t.phase = PH_REPEAT;
#if SMEM_HAVE_SHORT_PARENT
        if constexpr (defer) {
            const int begin = out[0].m;
            uint32_t code;
            if (job.end - begin + 1 >= short_word &&
                pass3_code<short_word>(enc_qdb + t.offset + begin, code)) {
                const SMEM candidate = shortInterval(code, t.rid, begin);
                if (candidate.s > 0) {
                    job.node.interval = candidate;
                    job.next = begin + short_word;
                }
            }
        }
#endif
        if (job.next > job.end) return scheduleRepeatChild(t, job);
        std::swap(job.node.interval.k, job.node.interval.l);
        prefetchRepeat(t, job);
        return false;
    };

    auto stepRepeat = [&](SmemSlot &t) -> bool {
        RepeatBuild &job = repeat_builds[t.sid];
        const int base = enc_qdb[t.offset + job.next];
        int next_base = -1;
#ifdef BWAOPT_FULL_SA_INDEX
        if (full && job.next != job.end) {
            const int next = enc_qdb[t.offset + job.next + (job.forward ? 1 : -1)];
            if (next < 4) next_base = job.forward ? 3 - next : next;
        }
#endif
        job.node.interval = repeatExtend(t, job.node.interval, job.forward ? 3 - base : base, next_base);
        if (job.next == job.end) {
            if (job.forward) std::swap(job.node.interval.k, job.node.interval.l);
            return scheduleRepeatChild(t, job);
        }
        job.next += job.forward ? 1 : -1;
        prefetchRepeat(t, job);
        return false;
    };

    auto beginWitness = [&](SmemSlot &t, const SMEM &parent) {
        RepeatBuild &job = repeat_builds[t.sid];
        if (!locator.start(job.witness, parent.k)) return false;
        STAT(ST_REP_LOCATE, 1);
        t.phase = PH_WITNESS;
        return true;
    };

    auto stepWitness = [&](SmemSlot &t, const SMEM &parent) -> bool {
        using Result = repeat_prefix::LocateResult;
        RepeatBuild &job = repeat_builds[t.sid];
        [[maybe_unused]] const auto distance = job.witness.distance;
        uint64_t pos;
        const Result result = locator.step(job.witness, pos);
        STAT(ST_REP_LF, job.witness.distance - distance);
        if (result == Result::Pending) return false;
        if (result == Result::Invalid) {
            ensurePrev(t, t.len - t.x + 1);
            return startOnePos(t);
        }
#ifdef BWAOPT_REPEAT_VERIFY_LOCATE
        if (pos != uint64_t(get_sa_entry_compressed(parent.k))) abort();
#endif
        const uint64_t text_length = reference_seq_len - 1;
        if (pos >= text_length || parent.n - parent.m + 1 > text_length - pos) {
            ensurePrev(t, t.len - t.x + 1);
            return startOnePos(t);
        }
#if BWAOPT_HAVE_CROSS_WITNESS
        if (TABLE_K == 10 && reuse) reuse->remember(parent, pos);
#endif
        job.text = pos + t.x - parent.m;
        repeat_annotation->prefetch(job.text);
        t.phase = PH_ANNOTATION;
        return false;
    };
#endif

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
#if BWAOPT_HAVE_CROSS_WITNESS && defined(BWAOPT_CROSS_WITNESS_PARTIAL_TRACE)
            if (trace_partial && full_enabled && t.x == 0)
                std::fprintf(stderr, "[CROSS-PREFIX-FIRST] read=%d next=%d count=%d\n", seq_[t.rid].id, t.nextX, c);
#endif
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
        if (KIND == KIND_ONEPOS) {
            query_pos_array[it] = t.nextX;
#ifdef BWAOPT_P2_PIVOT_AUDIT
            std::fprintf(stderr, "[P2-PIVOT-NEXT] item=%d rid=%d pivot=%d next=%d count=%zu\n",
                         t.item, t.rid, t.x, t.nextX, t.out->size());
#endif
        }
    };
    // Begin item `it` in slot t; returns true if it completed immediately.
    auto begin = [&](SmemSlot &t, int32_t it) -> bool {
        t.item = it;
        t.out->clear();
        if (KIND == KIND_ONEPOS) {
#ifdef BWAOPT_P2_PIVOT_PILOT
            if constexpr (pivot_build) pivot_jobs[t.sid].native_restart = false;
#endif
            int32_t rid = rid_array[it];
            t.rid = rid;
            t.len = seq_[rid].l_seq;
            t.offset = query_cum_len_ar[rid];
            t.minIntv = intv_array[it];
            t.x = query_pos_array[it];
#ifdef BWAOPT_REPEAT_PREFIX
            if constexpr (REPEAT) {
                const SMEM &parent = parents[parent_indices[it]];
                if (canTryRepeat(t, parent)) {
#if BWAOPT_HAVE_CROSS_WITNESS
                    if (reuse && cross_witness::tagged(parent)) {
                        const auto p = cross_witness::position(parent);
                        auto &job = repeat_builds[t.sid];
                        job.text = p + t.x - parent.m;
                        repeat_annotation->prefetch(job.text);
                        t.phase = PH_ANNOTATION;
                        CROSS_WITNESS_COUNT(reuse, p2_reused);
                        return false;
                    }
#endif
                    if (beginWitness(t, parent)) return false;
                }
            }
#endif
            ensurePrev(t, (t.len > t.x ? t.len - t.x : 0) + 1);
            return startOnePos(t);
        } else {
            t.rid = it;
            t.len = seq_[it].l_seq;
            t.offset = query_cum_len_ar[it];
            t.minIntv = (KIND == KIND_ALLPOS) ? 1 : intv_array[it];
            if (KIND == KIND_ALLPOS) {
#if BWAOPT_HAVE_CROSS_WITNESS
                if (full_enabled) full_jobs[t.sid].used = false;
#endif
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
#ifdef BWAOPT_REPEAT_PREFIX
                if constexpr (REPEAT) {
                    if (t.phase == PH_REPEAT) {
                        done = stepRepeat(t);
                    } else if (t.phase == PH_WITNESS) {
                        done = stepWitness(t, parents[parent_indices[t.item]]);
                    } else if (t.phase == PH_ANNOTATION) {
#if BWAOPT_HAVE_CROSS_WITNESS && defined(BWAOPT_CROSS_WITNESS_PARTIAL_TRACE)
                        if (trace_partial && reuse) {
                            const auto &parent = parents[parent_indices[t.item]];
                            std::fprintf(stderr, "[CROSS-PREFIX-P2] read=%d item=%d pivot=%d parent=%d,%d text=%lu\n",
                                         seq_[t.rid].id, t.item, t.x, int(parent.m), int(parent.n),
                                         static_cast<unsigned long>(repeat_builds[t.sid].text));
                        }
#endif
                        if (repeatGeometry(t, parents[parent_indices[t.item]])) {
                            done = beginRepeat(t);
                        } else {
                            ensurePrev(t, t.len - t.x + 1);
                            done = startOnePos(t);
                        }
                    } else {
                        done = stepOnePos(t);
                    }
                } else
#endif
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

#if SMEM_HAVE_VPOPCNTDQ
#define SMEM_VPOPCNTDQ_DISPATCH(KIND_, TABLE_, REPEAT_, ...)          \
    if (smem_vpopcntdq_enabled()) {                                 \
        smemBatchedDriver<KIND_, RANK_VPOPCNTDQ, TABLE_, REPEAT_>(__VA_ARGS__); \
        break;                                                      \
    }
#else
#define SMEM_VPOPCNTDQ_DISPATCH(KIND_, TABLE_, REPEAT_, ...)
#endif

#define SMEM_RANK_DISPATCH(KIND_, TABLE_, REPEAT_, ...)              \
    do {                                                            \
        if (SMEM_HAVE_SIMD && smem_simd()) {                        \
            SMEM_VPOPCNTDQ_DISPATCH(KIND_, TABLE_, REPEAT_, __VA_ARGS__) \
            smemBatchedDriver<KIND_, 1, TABLE_, REPEAT_>(__VA_ARGS__); \
        } else {                                                    \
            smemBatchedDriver<KIND_, 0, TABLE_, REPEAT_>(__VA_ARGS__); \
        }                                                           \
    } while (0)

#if SMEM_HAVE_SHORT_PARENT
#define SMEM_SHORT_PARENT_DISPATCH(KIND_, TABLE_, REPEAT_, ...)     \
    if constexpr (KIND_ != KIND_SEED) {                             \
        if (HAVE_INTERNAL_TABLE && short_parent_enabled(count, pass3_k, minSeedLen, max_readlength)) { \
            SMEM_RANK_DISPATCH(KIND_, short_word, REPEAT_, __VA_ARGS__); \
            break;                                                  \
        }                                                           \
    }
#else
#define SMEM_SHORT_PARENT_DISPATCH(KIND_, TABLE_, REPEAT_, ...)
#endif

#define SMEM_DISPATCH(KIND_, TABLE_, REPEAT_, ...)                   \
    do {                                                            \
        SMEM_SHORT_PARENT_DISPATCH(KIND_, TABLE_, REPEAT_, __VA_ARGS__) \
        SMEM_RANK_DISPATCH(KIND_, TABLE_, REPEAT_, __VA_ARGS__);       \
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
    SMEM_DISPATCH(KIND_ALLPOS, 0, false, enc_qdb, NULL, NULL, NULL, numReads, seq_,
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
    SMEM_DISPATCH(KIND_ONEPOS, 0, false, enc_qdb, query_pos_array, min_intv_array, rid_array,
                                   numItems, seq_, query_cum_len_ar, max_readlength,
                                   minSeedLen, matchArray, __numTotalSmem);
}

#ifdef BWAOPT_REPEAT_PREFIX
void FMI_search::getSMEMsOnePosRepeat(const uint8_t *enc_qdb,
                                     int32_t *query_pos_array,
                                     const int32_t *min_intv_array,
                                     const int32_t *rid_array,
                                     int32_t numItems,
                                     const bseq1_t *seq_,
                                     const int32_t *query_cum_len_ar,
                                     int32_t max_readlength,
                                     int32_t minSeedLen,
                                     SMEM *matchArray,
                                     int64_t *numOut,
                                     const SMEM *parents,
                                     const int64_t *parent_indices)
{
    SMEM_DISPATCH(KIND_ONEPOS, 0, true, enc_qdb, query_pos_array, min_intv_array, rid_array,
                  numItems, seq_, query_cum_len_ar, max_readlength, minSeedLen, matchArray,
                  numOut, parents, parent_indices);
}
#endif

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
#ifdef BWAOPT_PASS3_TABLE
    if (HAVE_INTERNAL_TABLE && minSeedLen >= pass3_k) {
        const auto run = [&](auto table_k) {
            constexpr int width = decltype(table_k)::value;
            SMEM_DISPATCH(KIND_SEED, width, false, enc_qdb, NULL, max_intv_array, NULL,
                          numReads, seq_, query_cum_len_ar, max_readlength, minSeedLen, matchArray, &n);
        };
        if (pass3_k == 10)
            run(std::integral_constant<int, 10>{});
        else
            run(std::integral_constant<int, 11>{});
        return n;
    }
#endif
    SMEM_DISPATCH(KIND_SEED, 0, false, enc_qdb, NULL, max_intv_array, NULL, numReads, seq_,
                                 query_cum_len_ar, max_readlength, minSeedLen,
                                 matchArray, &n);
    return n;
}

#undef SMEM_DISPATCH
#undef SMEM_SHORT_PARENT_DISPATCH
#undef SMEM_RANK_DISPATCH
#undef SMEM_VPOPCNTDQ_DISPATCH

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
#if BWAOPT_HAVE_CROSS_WITNESS
            if (cross_witness::block && smem_key(g[i]) == smem_key(g[i - 1])) {
                if (cross_witness::tagged(g[i])) g[i] = cross_witness::numeric(g[i]);
                if (cross_witness::tagged(g[i - 1])) g[i - 1] = cross_witness::numeric(g[i - 1]);
            }
#endif
            if (smem_key(g[i]) == smem_key(g[i - 1]) &&
                (g[i].k != g[i - 1].k || g[i].l != g[i - 1].l || g[i].s != g[i - 1].s))
                return false;
        }
    }
    memcpy(a, b, n * sizeof(SMEM));
    if (S.buf.size() > (1u << 17)) { std::vector<SMEM>().swap(S.buf); }
    return true;
}
