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

Authors: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>
*****************************************************************************************/

#include <stddef.h>
#include "env_default.h"
#include <string.h>
#include <unistd.h>
#include "kswv.h"
#include "limits.h"

#if __AVX512BW__ && !MAINY
#include <new>
#define KSWV8_LAZY_QE 1
#else
#define KSWV8_LAZY_QE 0
#endif


// ------------------------------------------------------------------------------------
// MACROs for vector code
#if MAINY
uint64_t prof[10][112];
#else
extern uint64_t prof[10][112];
#endif

#define AMBIG_ 4  // ambiguous base
// for 16 bit
#define DUMMY1_ 4
#define DUMMY2_ 5
#define DUMMY3 26
#define AMBR16 15
#define AMBQ16 16
// for 8-bit
#define DUMMY8 8
#define DUMMY5 5
#define AMBRQ 0xFF
#define AMBR 4
#define AMBQ 8
#if AMBIG_ != AMBR
#error "the 8-bit SoA fill copies reference bytes unmapped (AMBIG_ == AMBR)"
#endif


// kswv512_u8 fast DP: rows per pass, and mask slots (64 lanes + one pass)
static constexpr int KSWV8_NR = 4;
#define KSWV8_NSLOT (64 + KSWV8_NR)

// -----------------------------------------------------------------------------------
#if __AVX512BW__

#if KSWV8_LAZY_QE
#include <algorithm>
#include <cstdlib>
#include <type_traits>
#include <array>
#define KSWV8_GAPFREE 1

static bool rescue_gapfree_enabled()
{
    static const bool enabled = [] {
        return env_default_on("BWAOPT_RESCUE_GAPFREE");
    }();
    return enabled;
}

static inline bool rescue_gap_is_zero(__m512i value, __m512i floor)
{
    return _mm512_cmpeq_epi8_mask(value, floor) == ~__mmask64(0);
}
#else
#define KSWV8_GAPFREE 0
#endif

#if KSWV8_GAPFREE
#define KSWV8_QUERY_FAMILY 1
#else
#define KSWV8_QUERY_FAMILY 0
#endif

#if KSWV8_LAZY_QE
namespace {

// Independent eight-bit DP lane states only share the slot that holds their
// entry row. The current read and destination slots have separate ownership.
struct RescueCheckpoint8 {
    static_assert(KSWV8_NR == 4, "checkpoint replay uses four rows");
    static constexpr int slots = SIMD_WIDTH8 + 2;
    static constexpr int maxCols = 256;
    static constexpr size_t arenaBytes = size_t(slots) * (maxCols + 1) * SIMD_WIDTH8 * 2;
    static constexpr int tileWidth = 8;
    static_assert((maxCols + tileWidth - 1) / tileWidth <= 32);

    uint8_t *base;
    size_t planeBytes;
    int input = 0, output = -1;
    int freeCount = slots - 1;
    uint8_t freeSlots[slots];
    uint8_t refs[slots]{};
    int8_t winners[SIMD_WIDTH8];
    // Bit t means F is logically -128 in tile t and its backing bytes may be stale.
    uint32_t zeroFTiles[slots];

    RescueCheckpoint8(uint8_t *arena, int cols)
        : base(arena), planeBytes(size_t(cols + 1) * SIMD_WIDTH8)
    {
        for (int i = 0; i < freeCount; ++i) freeSlots[i] = slots - 1 - i;
        memset(winners, -1, sizeof(winners));
    }

    uint8_t *h(int slot) const { return base + size_t(slot) * planeBytes * 2; }
    uint8_t *f(int slot) const { return h(slot) + planeBytes; }

    void begin_pass() {
        assert(freeCount > 0);
        output = freeSlots[--freeCount];
    }

    void retain(uint64_t lanes) {
        refs[input] += __builtin_popcountll(lanes);
        while (lanes) {
            const int lane = __builtin_ctzll(lanes);
            lanes &= lanes - 1;
            const int old = winners[lane];
            if (old >= 0 && --refs[old] == 0 && old != input)
                freeSlots[freeCount++] = old;
            winners[lane] = input;
        }
    }

    void advance() {
        if (refs[input] == 0) freeSlots[freeCount++] = input;
        input = output;
    }
};

#if KSWV8_GAPFREE
alignas(64) constexpr auto rescue_floor_tile = [] {
    std::array<uint8_t, RescueCheckpoint8::tileWidth * SIMD_WIDTH8> bytes{};
    for (auto &byte : bytes) byte = 0x80;
    return bytes;
}();
#endif

// The optional arena shares the lifetime of the native qslot8 allocation,
// without changing the kswv object layout seen by any calling translation unit.
struct alignas(64) RescueScratch8 {
    uint8_t *planes = nullptr;
    bool triedAllocation = false;
#if KSWV8_QUERY_FAMILY
    bool family_ready = false;
#endif

    static RescueScratch8 *from_slots(uint64_t *slots) {
        return reinterpret_cast<RescueScratch8 *>(reinterpret_cast<uint8_t *>(slots) -
                                                   sizeof(RescueScratch8));
    }

    uint8_t *get_planes() {
        if (!triedAllocation) {
            triedAllocation = true;
            planes = static_cast<uint8_t *>(_mm_malloc(RescueCheckpoint8::arenaBytes, 64));
        }
        return planes;
    }
};

#if KSWV8_QUERY_FAMILY
static_assert(sizeof(RescueScratch8) == 64);

struct RescueFamily8 {
    static constexpr unsigned width = SIMD_WIDTH8;
    static constexpr unsigned quarter = 16;
    static constexpr unsigned families = 3;
    static constexpr unsigned slots = 5;
    static constexpr unsigned headers = 2;
    static_assert(width == 64 && families * slots < quarter);

    static bool enabled()
    {
        static const bool on = [] {
            return env_default_on("BWAOPT_RESCUE_QUERY_FAMILY");
        }();
        return on;
    }

    // Header vectors are lane biases and table-construction shuffle indices.
    // The reserved lazy-QE mask area can be borrowed because forward Family
    // only runs with UseQueryMasks false. The native fallback and reverse
    // fill their ordinary masks before using them.
    static bool prepare(uint8_t *workspace, size_t bytes, const SeqPair *pairs,
                        int real, const uint8_t *query, const uint8_t *reference,
                        int rows, int cols)
    {
        if (bytes < (size_t(cols) + headers) * width) return false;
        alignas(64) uint8_t bias[width], selector[width];
        memset(selector, 0x80, sizeof(selector));
        for (unsigned offset = 0; offset < width; offset += quarter) {
            const uint8_t *representative[families];
            unsigned lengths[families];
            unsigned count = 0;
            for (unsigned l = 0; l < quarter; ++l) {
                const unsigned lane = offset + l;
                const int len = lane < unsigned(real) ? pairs[lane].len2 : 0;
                if (len < 0 || len > 249) return false;
                const uint8_t *bases = len ? query + pairs[lane].idq : nullptr;
                unsigned id = 0;
                for (; id < count; ++id) {
                    if (unsigned(len) == lengths[id] &&
                        (bases == representative[id] || !len ||
                         memcmp(bases, representative[id], len) == 0))
                        break;
                }
                if (id == count) {
                    if (count == families) return false;
                    representative[id] = bases;
                    lengths[id] = len;
                    memset(selector + offset + slots*id, l, slots);
                    ++count;
                }
                bias[lane] = slots*id;
            }
        }

        // Values with the high bit set remain masked in the signed DP.
        // Values 5..127 do not have a target slot in this profile.
        __m512i max_ref = _mm512_set1_epi8(-128);
        for (int row = 0; row < rows; ++row)
            max_ref = _mm512_max_epi8(max_ref, _mm512_load_si512(reference + size_t(row)*width));
        if (_mm512_cmpgt_epi8_mask(max_ref, _mm512_set1_epi8(AMBR))) return false;

        _mm512_store_si512(workspace, _mm512_load_si512(bias));
        _mm512_store_si512(workspace + width, _mm512_load_si512(selector));
        return true;
    }

    static void fill(uint8_t *workspace, const uint8_t *raw_query, int cols, __m512i native_scores)
    {
        alignas(64) static constexpr auto target = [] {
            std::array<uint8_t, width> symbols{};
            for (unsigned l = 0; l < width; ++l) symbols[l] = (l % quarter) % slots;
            return symbols;
        }();
        const __m512i symbols = _mm512_load_si512(target.data());
        const __m512i selector = _mm512_load_si512(workspace + width);
        uint8_t *const scores = workspace + headers * width;
        for (int col = 0; col < cols; ++col) {
            const __m512i query = _mm512_load_si512(raw_query + size_t(col)*width);
            const __m512i reps = _mm512_shuffle_epi8(query, selector);
            const __m512i index = _mm512_xor_si512(reps, symbols);
            const __mmask64 non_dummy = _mm512_cmpneq_epi8_mask(reps, _mm512_set1_epi8(DUMMY5));
            _mm512_store_si512(scores + size_t(col)*width,
                               _mm512_maskz_shuffle_epi8(non_dummy, native_scores, index));
        }
    }
};
#endif

} // namespace
#endif

#define MAIN_SAM_CODE8_OPT(s1, s2, h00, h11, e11, f11, f21, max512, sft512) \
    {                                                                   \
        __m512i sbt11, xor11, or11;                                     \
        xor11 = _mm512_xor_si512(s1, s2);                               \
        sbt11 = _mm512_shuffle_epi8(permSft512, xor11);                 \
        __mmask64 cmpq = _mm512_cmpeq_epu8_mask(s2, five512);           \
        sbt11 = _mm512_mask_blend_epi8(cmpq, sbt11, sft512);            \
        or11 =  _mm512_or_si512(s1, s2);                                \
        __mmask64 cmp = _mm512_movepi8_mask(or11);                      \
        __m512i m11 = _mm512_adds_epu8(h00, sbt11);                     \
        m11 = _mm512_mask_blend_epi8(cmp, m11, zero512);                \
        m11 = _mm512_subs_epu8(m11, sft512);                            \
        h11 = _mm512_max_epu8(m11, e11);                                \
        h11 = _mm512_max_epu8(h11, f11);                                \
        __mmask64 cmp0 = _mm512_cmpgt_epu8_mask(h11, imax512);          \
        imax512 = _mm512_max_epu8(imax512, h11);                        \
        iqe512 = _mm512_mask_blend_epi8(cmp0, iqe512, l512);            \
        __m512i gapE512 = _mm512_subs_epu8(h11, oe_ins512);             \
        e11 = _mm512_subs_epu8(e11, e_ins512);                          \
        e11 = _mm512_max_epu8(gapE512, e11);                            \
        __m512i gapD512 = _mm512_subs_epu8(h11, oe_del512);             \
        f21 = _mm512_subs_epu8(f11, e_del512);                          \
        f21 = _mm512_max_epu8(gapD512, f21);                            \
    }

/* kswv512_u8 cell update: the same as MAIN_SAM_CODE8_OPT, with the
 * row/column-invariant masks hoisted. ndm = ~(s2 == DUMMY5) and
 * nz = ~(msb(s1) | msb(s2)). The masked shuffle keeps sft512 in dummy lanes
 * (== the blend), and the zero-masked subtract gives 0 where the blend wrote 0
 * (subs(0, sft) == 0). MODE 0: no dummy/msb lane in this row and column (no
 * masks needed); MODE 1: column has no dummy/msb lane, row mask only; MODE 2:
 * general. SAME_GAP: o_del+e_del == o_ins+e_ins, so the deletion gap term
 * equals the insertion one. The H row is updated in place: H0[j+1] (previous
 * row) is read as the next diagonal before it is overwritten. Every lane value
 * is bit-identical to the original loop. */
#define KSWV8_CELL(SAME_GAP, MODE)                                          \
        {                                                                   \
            __m512i hnext = _mm512_load_si512((__m512i *)(H0 + (j + 1) * SIMD_WIDTH8)); \
            __m512i s2  = _mm512_load_si512((__m512i *)(seq2SoA + (j) * SIMD_WIDTH8)); \
            __m512i f11 = _mm512_load_si512((__m512i *)(F + (j+1) * SIMD_WIDTH8)); \
            __m512i xor11 = _mm512_xor_si512(s1, s2);                       \
            __m512i sbt11, m11;                                             \
            if (MODE == 2) {                                                \
                __mmask64 ndm = colNdm[j];                                  \
                __mmask64 nz = rowNhi & colNhi[j];                          \
                sbt11 = _mm512_mask_shuffle_epi8(sft512, ndm, permSft512, xor11); \
                m11 = _mm512_adds_epu8(h00, sbt11);                         \
                m11 = _mm512_maskz_subs_epu8(nz, m11, sft512);              \
            } else {                                                        \
                sbt11 = _mm512_shuffle_epi8(permSft512, xor11);             \
                m11 = _mm512_adds_epu8(h00, sbt11);                         \
                if (MODE == 1) m11 = _mm512_maskz_subs_epu8(rowNhi, m11, sft512); \
                else m11 = _mm512_subs_epu8(m11, sft512);                   \
            }                                                               \
            __m512i h11 = _mm512_max_epu8(m11, e11);                        \
            h11 = _mm512_max_epu8(h11, f11);                                \
            __mmask64 cmp0 = _mm512_cmpgt_epu8_mask(h11, imax512);          \
            imax512 = _mm512_max_epu8(imax512, h11);                        \
            iqe512 = _mm512_mask_blend_epi8(cmp0, iqe512, l512);            \
            __m512i gapE512 = _mm512_subs_epu8(h11, oe_ins512);             \
            e11 = _mm512_subs_epu8(e11, e_ins512);                          \
            e11 = _mm512_max_epu8(gapE512, e11);                            \
            __m512i gapD512 = SAME_GAP? gapE512 : _mm512_subs_epu8(h11, oe_del512); \
            __m512i f21 = _mm512_subs_epu8(f11, e_del512);                  \
            f21 = _mm512_max_epu8(gapD512, f21);                            \
            _mm512_store_si512((__m512i *)(H0 + (j + 1) * SIMD_WIDTH8), h11); \
            _mm512_store_si512((__m512i *)(F + (j + 1)* SIMD_WIDTH8), f21); \
            l512 = _mm512_add_epi8(l512, one512);                           \
            h00 = hnext;                                                    \
        }

/* One DP row. Columns [0, jfast) have no dummy or padding lane (colNdm and
 * colNhi all ones there), so they need at most the row mask. */
#define KSWV8_ROW_LOOP(SAME_GAP, FULL_ROW)                                  \
    {                                                                       \
        __m512i h00 = _mm512_load_si512((__m512i *)(H0));                   \
        if (FULL_ROW) {                                                     \
            _Pragma("GCC unroll 4")                                         \
            for (j=0; j<jfast; j++) KSWV8_CELL(SAME_GAP, 0)                 \
        } else {                                                            \
            _Pragma("GCC unroll 4")                                         \
            for (j=0; j<jfast; j++) KSWV8_CELL(SAME_GAP, 1)                 \
        }                                                                   \
        for (; j<ncol; j++) KSWV8_CELL(SAME_GAP, 2)                         \
    }

/* Fast kswv512_u8 DP (see kswv512_u8): KSWV8_NR rows per pass over the
 * columns, values in the signed "G" domain G = H - 128 (int8).
 *
 * Stock computes, per lane and cell (all uint8, saturating; sft = shift):
 *   m = subs(adds(Hdiag, score + sft), sft) = clamp(Hdiag + score, 0, 255 - sft)
 *   H = max(m, E, F)
 *   E' = max(subs(H, o_ins + e_ins), subs(E, e_ins))      (F' likewise, del)
 * with m = 0 where the reference or query byte has its msb set, and score 0
 * (adds/subs of sft cancel) in DUMMY5 query columns. In the G domain one
 * signed saturating add gives clamp(Hdiag + score, 0, 255): the lower clamp
 * (H = 0, G = -128) is the same, and the gap terms are the same (subs_epi8
 * floors at G = -128, i.e. H = 0, for penalties in [0, 127]). Only the upper
 * clamp differs (255 instead of 255 - sft). Every computed H is >= every X
 * in its cell, so if no processed row has a lane maximum >= 255 - sft, no
 * X exceeded 255 - sft and every value equals stock's; otherwise the block is
 * recomputed with the exact uint8 kernel (KSWV8_CELL). Masked lanes get
 * G = -128 (H = 0) via the merge-masked add; dummy lanes get score 0 via the
 * zero-masked shuffle. The per-cell "row maximum strictly increased" mask
 * (stock's condition for moving iqe to this column) is stored in the row's
 * mask slot; qe is recovered from it (KSWV8_QE_SLOT).
 *
 * Rows a, b, c, d = i .. i+3 are computed in one pass over the columns: row
 * k+1 takes H(i+k, j-1), H(i+k, j) and F(i+k, j) of row k from registers, so
 * H0/F are loaded and stored once per pass. The per-lane operations and their
 * order are those of the row-by-row loop. */
/* KSWV8_NR, KSWV8_NSLOT: see the top of this file */

#define KSWV8G_SUB(s1, h00, nzrow, MODE, SAME_GAP, CHEAP, PROFILE, e11, fin, imax, qmask, hout, fout) \
        {                                                                   \
            __m512i sc;                                                                             \
            if (PROFILE) {                                                                          \
                sc = _mm512_shuffle_epi8(s2, s1);                                                   \
            } else {                                                                                \
                const __m512i xor11 = _mm512_xor_si512(s1, s2);                                     \
                if (MODE == 2) sc = _mm512_maskz_shuffle_epi8(ndm, perm512, xor11);                 \
                else sc = _mm512_shuffle_epi8(perm512, xor11);                                      \
            }                                                                                       \
            __m512i m11;                                                                            \
            if (MODE == 2) m11 = _mm512_mask_adds_epi8(neg128, (nzrow) & nhi, h00, sc);             \
            else if (MODE == 1) m11 = _mm512_mask_adds_epi8(neg128, nzrow, h00, sc);                \
            else m11 = _mm512_adds_epi8(h00, sc);                                                   \
            if (CHEAP) {                                                    \
                hout = m11;                                                \
                imax = _mm512_max_epi8(imax, hout);                         \
                fout = neg128;                                             \
            } else {                                                       \
                hout = _mm512_max_epi8(m11, e11);                           \
                hout = _mm512_max_epi8(hout, fin);                          \
                if constexpr (UseQueryMasks) {                              \
                    const __mmask64 inc = _mm512_cmpgt_epi8_mask(hout, imax); \
                    _store_mask64((__mmask64 *)(qmask) + j, inc);           \
                }                                                           \
                imax = _mm512_max_epi8(imax, hout);                         \
                __m512i gapE512 = _mm512_subs_epi8(hout, oe_ins512);        \
                e11 = _mm512_subs_epi8(e11, e_ins512);                      \
                e11 = _mm512_max_epi8(gapE512, e11);                        \
                __m512i gapD512 = SAME_GAP? gapE512 : _mm512_subs_epi8(hout, oe_del512); \
                fout = _mm512_subs_epi8(fin, e_del512);                     \
                fout = _mm512_max_epi8(gapD512, fout);                      \
            }                                                              \
        }

#define KSWV8G_LOAD_F _mm512_load_si512((__m512i *)(F + (j+1) * SIMD_WIDTH8))
#define KSWV8G_MASK_LOAD_F _mm512_mask_loadu_epi8(neg128, physical_f, F + (j+1) * SIMD_WIDTH8)
#define KSWV8G_TILE_LOAD_F _mm512_load_si512(tile_f + (j - begin) * SIMD_WIDTH8)
#define KSWV8G_CELL_WITH_F(SAME_GAP, MODE, CHEAP, PROFILE, QUERY, TOP_F, FINISH)                    \
        {                                                                   \
            __m512i hnext = _mm512_load_si512((__m512i *)(H0 + (j + 1) * SIMD_WIDTH8)); \
            __m512i s2 = _mm512_load_si512((QUERY) + j * SIMD_WIDTH8);                  \
            const __m512i f11 = TOP_F;                                    \
            __mmask64 ndm = 0, nhi = 0;                                     \
            if (MODE == 2) { ndm = colNdm[j]; nhi = colNhi[j]; }            \
            __m512i ha, fa, hb, fb, hc, fc, hd, fd;                         \
            KSWV8G_SUB(s1a, h00a, rowNhiA, MODE, SAME_GAP, CHEAP, PROFILE, ea, f11, imaxa, qma, ha, fa) \
            KSWV8G_SUB(s1b, h00b, rowNhiB, MODE, SAME_GAP, CHEAP, PROFILE, eb, fa, imaxb, qmb, hb, fb) \
            if (KSWV8_NR >= 3) KSWV8G_SUB(s1c, h00c, rowNhiC, MODE, SAME_GAP, CHEAP, PROFILE, ec, fb, imaxc, qmc, hc, fc) \
            else { hc = hb; fc = fb; }                                      \
            if (KSWV8_NR >= 4) KSWV8G_SUB(s1d, h00d, rowNhiD, MODE, SAME_GAP, CHEAP, PROFILE, ed, fc, imaxd, qmd, hd, fd) \
            else { hd = hc; fd = fc; }                                      \
            FINISH                                                            \
            h00a = hnext; h00b = ha; h00c = hb; h00d = hc;                  \
        }

#define KSWV8G_CELL(SAME_GAP, MODE, CHEAP, PROFILE, QUERY, FINISH)          \
    KSWV8G_CELL_WITH_F(SAME_GAP, MODE, CHEAP, PROFILE, QUERY, KSWV8G_LOAD_F, FINISH)

#define KSWV8G_SAVE_H                                                       \
    _mm512_store_si512((__m512i *)(Hout + (j + 1) * SIMD_WIDTH8), hd);
#define KSWV8G_SAVE                                                        \
    KSWV8G_SAVE_H                                                         \
    _mm512_store_si512((__m512i *)(Fout + (j + 1) * SIMD_WIDTH8), fd);

#define KSWV8G_PASS(SAME_GAP, FULL_ROWS)                                    \
    {                                                                       \
        if (FULL_ROWS) {                                                    \
            for (j=0; j<jfast; j++) KSWV8G_CELL(SAME_GAP, 0, 0, 0, seq2SoA, KSWV8G_SAVE)                \
        } else {                                                            \
            for (j=0; j<jfast; j++) KSWV8G_CELL(SAME_GAP, 1, 0, 0, seq2SoA, KSWV8G_SAVE)                \
        }                                                                   \
        for (; j<ncol; j++) KSWV8G_CELL(SAME_GAP, 2, 0, 0, seq2SoA, KSWV8G_SAVE)                        \
    }

#if KSWV8_GAPFREE
#define KSWV8G_METADATA                                                   \
    KSWV8G_SAVE                                                           \
    bottom_f = _mm512_max_epi8(bottom_f,fd);

#define KSWV8G_BLOCK(FULL_ROWS, CHEAP, TOP_F, SAVE)                        \
    {                                                                     \
        const int end_fast = std::min(tile_end,jfast);                     \
        if (FULL_ROWS) {                                                  \
            for (; j<end_fast; ++j) KSWV8G_CELL_WITH_F(1, 0, CHEAP, Family, score_input, TOP_F, SAVE)  \
        } else {                                                          \
            for (; j<end_fast; ++j) KSWV8G_CELL_WITH_F(1, 1, CHEAP, Family, score_input, TOP_F, SAVE)  \
        }                                                                 \
        for (; j<tile_end; ++j) KSWV8G_CELL_WITH_F(1, 2, CHEAP, Family, score_input, TOP_F, SAVE)      \
    }
#endif

#if !MAINY && !SORT_PAIRS
#include "rescue_reverse_band.h"
#endif

#define MAIN_SAM_CODE16_OPT(s1, s2, h00, h11, e11, f11, f21, max512)    \
    {                                                                   \
        __m512i sbt11, xor11, or11;                                     \
        xor11 = _mm512_xor_si512(s1, s2);                               \
        sbt11 = _mm512_permutexvar_epi16(xor11, perm512);               \
        __m512i m11 = _mm512_add_epi16(h00, sbt11);                     \
        or11 =  _mm512_or_si512(s1, s2);                                \
        __mmask64 cmp = _mm512_movepi8_mask(or11);                      \
        m11 = _mm512_mask_blend_epi8(cmp, m11, zero512);                \
        h11 = _mm512_max_epi16(m11, e11);                               \
        h11 = _mm512_max_epi16(h11, f11);                               \
        h11 = _mm512_max_epi16(h11, zero512);                           \
        __mmask32 cmp0 = _mm512_cmpgt_epi16_mask(h11, imax512);         \
        imax512 = _mm512_max_epi16(imax512, h11);                       \
        iqe512 = _mm512_mask_blend_epi16(cmp0, iqe512, l512);           \
        __m512i gapE512 = _mm512_sub_epi16(h11, oe_ins512);             \
        e11 = _mm512_sub_epi16(e11, e_ins512);                          \
        e11 = _mm512_max_epi16(gapE512, e11);                           \
        __m512i gapD512 = _mm512_sub_epi16(h11, oe_del512);             \
        f21 = _mm512_sub_epi16(f11, e_del512);                          \
        f21 = _mm512_max_epi16(gapD512, f21);                           \
    }

#endif

// constructor
kswv::kswv(const int o_del, const int e_del, const int o_ins,
           const int e_ins, const int8_t w_match, const int8_t w_mismatch,
           int numThreads, int32_t maxRefLen = MAX_SEQ_LEN_REF_SAM,
           int32_t maxQerLen = MAX_SEQ_LEN_QER_SAM)
{

    this->m = 5;
    this->o_del = o_del;
    this->o_ins = o_ins;
    this->e_del = e_del;
    this->e_ins = e_ins;
    
    this->w_match    = w_match;
    this->w_mismatch = w_mismatch;
    this->w_open     = o_del;  // redundant, used in vector code.
    this->w_extend   = e_del;  // redundant, used in vector code.
    this->w_ambig    = DEFAULT_AMBIG;
    this->g_qmax = max_(w_match, w_mismatch);
    this->g_qmax = max_(this->g_qmax, w_ambig);

    // The fast 8-bit DP needs gap penalties that are valid int8 saturating
    // subtrahends (stock uses them as uint8); otherwise use the exact DP only.
    this->fast8 = o_ins + e_ins >= 0 && o_ins + e_ins <= 127 && e_ins >= 0 && e_ins <= 127 &&
                  o_del + e_del >= 0 && o_del + e_del <= 127 && e_del >= 0 && e_del <= 127;
#ifdef KSWV_TEST_HOOKS
    this->exactReruns8 = 0;
#endif

    this->maxRefLen = maxRefLen + 16;
    this->maxQerLen = maxQerLen + 16;
    
    this->swTicks = 0;
    setupTicks = 0;
    sort1Ticks = 0;
    swTicks = 0;
    sort2Ticks = 0;

    F16     = (int16_t *)_mm_malloc(this->maxQerLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 64);
    H16_0   = (int16_t *)_mm_malloc(this->maxQerLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 64);
    H16_1   = (int16_t *)_mm_malloc(this->maxQerLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 64);
    H16_max = (int16_t *)_mm_malloc(this->maxQerLen * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 64);
    // One spare 64-byte row in front of rowMax: when a 64/32-lane block's
    // longest reference window does not fit the int16_t nrow (stock narrows
    // it), nrow <= 0 and the kernels store their last row at rowMax[-1]. In
    // stock that store is out of bounds (UB); here it lands in the spare row,
    // which is never read, so every other value is computed exactly as stock.
    rowMax16Base = (int16_t *)_mm_malloc((this->maxRefLen + 1) * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 64);
    rowMax16 = rowMax16Base + SIMD_WIDTH16;

    // SoA staging buffers for the batch wrappers: 64 bytes per row/column
    // (SIMD_WIDTH8 x uint8 == SIMD_WIDTH16 x int16).
    this->soaThreads = numThreads;
    soa1 = (uint8_t *)_mm_malloc((size_t)this->maxRefLen * 64 * numThreads, 64);
    soa2 = (uint8_t *)_mm_malloc((size_t)this->maxQerLen * 64 * numThreads, 64);
    colMask8 = (uint64_t *)_mm_malloc((size_t)this->maxQerLen * 2 * sizeof(uint64_t), 64);
    const size_t qslotBytes = size_t(this->maxQerLen) * KSWV8_NSLOT * sizeof(uint64_t);
#if KSWV8_LAZY_QE
    auto *storage = static_cast<uint8_t *>(_mm_malloc(qslotBytes + sizeof(RescueScratch8), 64));
    assert(storage);
    new (storage) RescueScratch8;
    qslot8 = reinterpret_cast<uint64_t *>(storage + sizeof(RescueScratch8));
#else
    qslot8 = (uint64_t *)_mm_malloc(qslotBytes, 64);
#endif
    assert(soa1 != NULL && soa2 != NULL && colMask8 != NULL && qslot8 != NULL);

    F8 = (uint8_t*) F16;
    H8_0 = (uint8_t*) H16_0;
    H8_1 = (uint8_t*) H16_1;
    H8_max = (uint8_t*) H16_max;
    rowMax8 = (uint8_t*) rowMax16;
}

// destructor 
kswv::~kswv() {
    _mm_free(F16); _mm_free(H16_0); _mm_free(H16_max); _mm_free(H16_1);
    _mm_free(rowMax16Base);
    _mm_free(soa1); _mm_free(soa2); _mm_free(colMask8);
#if KSWV8_LAZY_QE
    auto *scratch = RescueScratch8::from_slots(qslot8);
    _mm_free(scratch->planes);
    _mm_free(scratch);
#else
    _mm_free(qslot8);
#endif
}


#if __AVX512BW__
void kswv::getScores8(SeqPair *pairArray,
                      uint8_t *seqBufRef,
                      uint8_t *seqBufQer,
                      kswr_t* aln,                    
                      int32_t numPairs,
                      uint16_t numThreads,
                      int phase)
{
    kswvBatchWrapper8(pairArray, seqBufRef, seqBufQer, aln,
                      numPairs, numThreads, phase);
}

#define PFD_ 2
void kswv::kswvBatchWrapper8(SeqPair *pairArray,
                             uint8_t *seqBufRef,
                             uint8_t *seqBufQer,
                             kswr_t* aln,
                             int32_t numPairs,
                             uint16_t numThreads,
                             int phase)
{
    int64_t st1, st2, st3, st4, st5;
#if RDT
    st1 = __rdtsc();
#endif
    // per-object SoA buffers (allocated once in the constructor)
    assert(numThreads <= this->soaThreads);
    uint8_t *seq1SoA = this->soa1;
    uint8_t *seq2SoA = this->soa2;
    
    assert(seq1SoA != NULL);
    assert(seq2SoA != NULL);

    int32_t ii;
    int32_t roundNumPairs = ((numPairs + SIMD_WIDTH8 - 1) / SIMD_WIDTH8 ) * SIMD_WIDTH8;
    // assert(roundNumPairs < BATCH_SIZE * SEEDS_PER_READ);
    for(ii = numPairs; ii < roundNumPairs; ii++)
    {
        pairArray[ii].regid = ii;
        pairArray[ii].id = ii;
        pairArray[ii].len1 = 0;
        pairArray[ii].len2 = 0;
    }

#if RDT
    st2 = __rdtsc();
#endif
    
#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    {
        // Sort the sequences according to decreasing order of lengths
        SeqPair *tempArray = (SeqPair *)_mm_malloc(SORT_BLOCK_SIZE * numThreads *
                                                   sizeof(SeqPair), 64);
        int16_t *hist = (int16_t *)_mm_malloc((this->maxQerLen + 32) * numThreads *
                                              sizeof(int16_t), 64);
        
        #pragma omp parallel num_threads(numThreads)
        {
            int32_t tid = omp_get_thread_num();
            SeqPair *myTempArray = tempArray + tid * SORT_BLOCK_SIZE;
            int16_t *myHist = hist + tid * (this->maxQerLen + 32);
            
            #pragma omp for
            for(ii = 0; ii < roundNumPairs; ii+=SORT_BLOCK_SIZE)
            {
                int32_t first, last;
                first = ii;
                last  = ii + SORT_BLOCK_SIZE;
                if(last > roundNumPairs) last = roundNumPairs;
                sortPairsLen(pairArray + first, last - first, myTempArray, myHist);
            }
        }
        _mm_free(hist);
    }
#endif

#if RDT
    st3 = __rdtsc();
#endif
    
    //#pragma omp parallel num_threads(numThreads)
    {
        int32_t i;
        // uint16_t tid = omp_get_thread_num();
        uint16_t tid = 0;   // forcing single thread
        uint8_t *mySeq1SoA = seq1SoA + tid * this->maxRefLen * SIMD_WIDTH8;
        uint8_t *mySeq2SoA = seq2SoA + tid * this->maxQerLen * SIMD_WIDTH8;
        uint8_t *seq1;
        uint8_t *seq2;
                
        int nstart = 0, nend = numPairs;
        
        // #pragma omp for schedule(dynamic, 128)
        for(i = nstart; i < nend; i+=SIMD_WIDTH8)
        {
            int32_t j, k;
            int maxLen1 = 0;
            int maxLen2 = 0;

#if !MAINY
            // Row-major SoA fill by 64x64 register transposes (kswv_soa::fill64,
            // kswv.h). Same bytes as the per-lane column fill below (AMBIG_ is
            // AMBR, so the reference needs no mapping): row k, lane j =
            // ref[k] for k < len1, else 0xFF; the query rows as below.
            {
                const uint8_t *src1[SIMD_WIDTH8], *src2[SIMD_WIDTH8];
                int32_t len1v[SIMD_WIDTH8], len2v[SIMD_WIDTH8], quantav[SIMD_WIDTH8];
                for(j = 0; j < SIMD_WIDTH8; j++)
                {
                    SeqPair &sp = pairArray[i + j];
                    src1[j] = seqBufRef + sp.idr;
                    src2[j] = seqBufQer + sp.idq;
                    len1v[j] = sp.len1;
                    len2v[j] = sp.len2;
                    quantav[j] = (sp.len2 + 16 - 1) / 16 * 16;  // SSE quanta (DUMMY5 up to here)
                    if(maxLen1 < sp.len1) maxLen1 = sp.len1;
                    if(maxLen2 < quantav[j]) maxLen2 = quantav[j];
                }
                // rows past maxLen1 (up to KSWV8_NR - 1 of them) are read by
                // the last multi-row pass of the fast DP and must be defined
                kswv_soa::fill64(mySeq1SoA, maxLen1 + KSWV8_NR, src1, len1v, NULL, 0, 0);
                // query: rows 0 .. maxLen2 (AMBIG_ -> AMBQ, DUMMY5 up to the quanta, then 0xFF)
                kswv_soa::fill64(mySeq2SoA, maxLen2 + 1, src2, len2v, quantav, 1, AMBQ);
            }
#else
            for(j = 0; j < SIMD_WIDTH8; j++)
            {
                SeqPair sp = pairArray[i + j];
#if MAINY               
                seq1 = seqBufRef + (int64_t)sp.id * this->maxRefLen;
#else
                seq1 = seqBufRef + sp.idr;
#endif
                for(k = 0; k < sp.len1; k++)
                {
                    mySeq1SoA[k * SIMD_WIDTH8 + j] = (seq1[k] == AMBIG_ ? AMBR:seq1[k]);
                }
                if(maxLen1 < sp.len1) maxLen1 = sp.len1;
            }
            for(j = 0; j < SIMD_WIDTH8; j++)
            {
                SeqPair sp = pairArray[i + j];
                for(k = sp.len1; k <= maxLen1 + KSWV8_NR - 1; k++) //removed "=" (+ fast-DP spare rows)
                {
                    mySeq1SoA[k * SIMD_WIDTH8 + j] = 0xFF;
                }
            }
#endif
            
#if MAINY
            for(j = 0; j < SIMD_WIDTH8; j++)
            {               
                SeqPair sp = pairArray[i + j];
#if MAINY
                seq2 = seqBufQer + (int64_t)sp.id * this->maxQerLen;
#else
                seq2 = seqBufQer + sp.idq;
#endif
                // assert(sp.len2 < this->maxQerLen);
                int quanta = (sp.len2 + 16 - 1) / 16;  // based on SSE-8 bit lane
                quanta *= 16;                          // for matching the output of bwa-mem
                for(k = 0; k < sp.len2; k++)
                {
                    mySeq2SoA[k * SIMD_WIDTH8 + j] = (seq2[k]==AMBIG_? AMBQ:seq2[k]);
                }

                for(k = sp.len2; k < quanta; k++) {
                    mySeq2SoA[k * SIMD_WIDTH8 + j] = DUMMY5;  // SSE quanta
                }
                if(maxLen2 < (quanta)) maxLen2 = quanta;
            }
            
            for(j = 0; j < SIMD_WIDTH8; j++)
            {
                SeqPair sp = pairArray[i + j];
                int quanta = (sp.len2 + 16 - 1) / 16;  // based on SSE2-8 bit lane
                quanta *= 16;
                for(k = quanta; k <= maxLen2; k++)
                {
                    mySeq2SoA[k * SIMD_WIDTH8 + j] = 0xFF;
                }
            }
#endif

#if !MAINY && !SORT_PAIRS
            if (phase == 1 && maxLen1 <= SHRT_MAX && maxLen2 <= SHRT_MAX) {
#if KSWV8_LAZY_QE
                kswv512_u8_with_endpoint<true, true>(mySeq1SoA, mySeq2SoA, maxLen1, maxLen2,
                                                   pairArray + i, aln, i, tid, numPairs, phase, nullptr);
#else
                kswv512_u8<true>(mySeq1SoA, mySeq2SoA, maxLen1, maxLen2,
                                 pairArray + i, aln, i, tid, numPairs, phase);
#endif
                continue;
            }
#endif
#if KSWV8_LAZY_QE
            bool eligible = phase == 0 && fast8 && w_match == 1 && w_mismatch == -4 &&
                o_del == 6 && o_ins == 6 && e_del == 1 && e_ins == 1 &&
                maxLen1 > 0 && maxLen1 <= INT16_MAX &&
                maxLen2 > 0 && maxLen2 <= RescueCheckpoint8::maxCols;
            if (eligible) {
                const int real = numPairs - i < SIMD_WIDTH8 ? numPairs - i : SIMD_WIDTH8;
                for (int lane = 0; lane < real; ++lane) {
                    const int flags = pairArray[i + lane].h0;
                    const int threshold = flags & 0xffff;
                    eligible &= (flags & ~0xffff) == (KSW_XBYTE | KSW_XSTART | KSW_XSUBO) &&
                        threshold > 0 && threshold < 250;
                }
            }
            auto *scratch = RescueScratch8::from_slots(qslot8);
            uint8_t *planes = eligible ? scratch->get_planes() : nullptr;
            if (planes) {
#if KSWV8_QUERY_FAMILY
                scratch->family_ready = RescueFamily8::enabled() && rescue_gapfree_enabled() &&
                    RescueFamily8::prepare(reinterpret_cast<uint8_t *>(qslot8),
                        size_t(KSWV8_NSLOT) * this->maxQerLen * sizeof(*qslot8),
                        pairArray+i, std::min(numPairs-i, SIMD_WIDTH8), seqBufQer, mySeq1SoA,
                        maxLen1, maxLen2);
#endif
                kswv512_u8_with_endpoint<false, false>(mySeq1SoA, mySeq2SoA, maxLen1, maxLen2,
                                                     pairArray + i, aln, i, tid, numPairs, phase, planes);
            } else
                kswv512_u8_with_endpoint<true, false>(mySeq1SoA, mySeq2SoA, maxLen1, maxLen2,
                                                    pairArray + i, aln, i, tid, numPairs, phase, nullptr);
#else
            kswv512_u8<false>(mySeq1SoA, mySeq2SoA,
                       maxLen1, maxLen2,
                       pairArray + i,
                       aln, i,
                       tid,
                       numPairs,
                       phase);
#endif
        }
    }

#if RDT 
    st4 = __rdtsc();
#endif
    
#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    {
        // Sort the sequences according to increasing order of id
        #pragma omp parallel num_threads(numThreads)
        {
            int32_t tid = omp_get_thread_num();
            SeqPair *myTempArray = tempArray + tid * SORT_BLOCK_SIZE;
            
            #pragma omp for
            for(ii = 0; ii < roundNumPairs; ii+=SORT_BLOCK_SIZE)
            {
                int32_t first, last;
                first = ii;
                last  = ii + SORT_BLOCK_SIZE;
                if(last > roundNumPairs) last = roundNumPairs;
                sortPairsId(pairArray + first, first, last - first, myTempArray);
            }
        }
        _mm_free(tempArray);
    }
#endif

#if RDT
    st5 = __rdtsc();
    setupTicks = st2 - st1;
    sort1Ticks = st3 - st2;
    swTicks = st4 - st3;
    sort2Ticks = st5 - st4;
#endif
    
    // free mem
    
    return;
}

#if KSWV8_LAZY_QE
template<bool UseQueryMasks, bool RealLanesOnly>
int kswv::kswv512_u8_with_endpoint(uint8_t seq1SoA[], uint8_t seq2SoA[],
                                   int16_t nrow, int16_t ncol, SeqPair *p,
                                   kswr_t *aln, int po_ind, uint16_t tid,
                                   int32_t numPairs, int phase, uint8_t *rescuePlanes)
#else
template<bool RealLanesOnly>
int kswv::kswv512_u8(uint8_t seq1SoA[],
                     uint8_t seq2SoA[],
                     int16_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
#endif
{
#if KSWV8_GAPFREE
    // Keep both recurrences in this translation unit and the class definition
    // identical in the mate-rescue caller.
    auto run = [&](auto gap_mode)
#if defined(__GNUC__) && !defined(__clang__)
        __attribute__((noipa))
#endif
        -> int {
    constexpr bool GapFree = decltype(gap_mode)::value != 0;
    constexpr bool Family = decltype(gap_mode)::value == 2;
    constexpr bool VirtualF = GapFree;
#endif
#if !KSWV8_LAZY_QE
    constexpr bool UseQueryMasks = true;
#endif
    static_assert(UseQueryMasks || !RealLanesOnly, "reverse rescue uses the native query endpoint");
    int m_b, n_b;
    uint8_t minsc[SIMD_WIDTH8] __attribute__((aligned(64))) = {0};
    uint8_t endsc[SIMD_WIDTH8] __attribute__((aligned(64))) = {0};
    uint64_t *b;

    __m512i zero512 = _mm512_setzero_si512();
    __m512i one512  = _mm512_set1_epi8(1);
    
    m_b = n_b = 0; b = 0;

    int8_t temp[SIMD_WIDTH8] __attribute((aligned(64))) = {0};

    uint8_t shift = 127, mdiff = 0, qmax_;
    mdiff = max_(this->w_match, (int8_t) this->w_mismatch);
    mdiff = max_(mdiff, (int8_t) this->w_ambig);
    shift = min_(this->w_match, (int8_t) this->w_mismatch);
    shift = min_((int8_t) shift, this->w_ambig);

    qmax_ = mdiff;
    shift = 256 - (uint8_t) shift;
    mdiff += shift;
    
    temp[0] = this->w_match;                                   // states: 1. matches
    temp[1] = temp[2] = temp[3] =  this->w_mismatch;           // 2. mis-matches
    temp[4] = temp[5] = temp[6] = temp[7] =  this->w_ambig;    // 3. beyond boundary
    temp[8] = temp[9] = temp[10] = temp[11] = this->w_ambig;   // 4. 0 - sse2 region
    temp[12] = this->w_ambig;                                  // 5. ambig

    for (int i=0; i<16; i++) // for shuffle_epi8
        temp[i] += shift;

    int pos = 0;
    for (int i=16; i<SIMD_WIDTH8; i++) {
        temp[i] = temp[pos++];
        if (pos % 16 == 0) pos = 0;
    }
    
    __m512i permSft512 = _mm512_load_si512(temp);
    __m512i sft512 = _mm512_set1_epi8(shift);
    __m512i cmax512 = _mm512_set1_epi8(255);
    
    // __m512i minsc512, endsc512;
    __mmask64 minsc_msk_a = 0x0000, endsc_msk_a = 0x0000;
    // Physical padding has no result and may have a stale XSTOP flag.
    // Empty real descriptors still participate in the stop check.
    const int remaining = numPairs - po_ind;
    const int lanes = RealLanesOnly && remaining < SIMD_WIDTH8 ? remaining : SIMD_WIDTH8;
    const __mmask64 initialExit = ~uint64_t{0} >> (SIMD_WIDTH8 - lanes);
    int val = 0;
    for (int i=0; i<lanes; i++)
    {
        int xtra = p[i].h0;
        val = (xtra & KSW_XSUBO)? xtra & 0xffff : 0x10000;
        if (val <= 255) {
            minsc[i] = val;
            minsc_msk_a |= (0x1L << i);
        }
        // msc_mask;
        val = (xtra & KSW_XSTOP)? xtra & 0xffff : 0x10000;
        if (val <= 255) {
            endsc[i] = val;
            endsc_msk_a |= (0x1L << i);
        }
    }

    __m512i minsc512 = _mm512_load_si512((__m512i*) minsc);
    __m512i endsc512 = _mm512_load_si512((__m512i*) endsc);
       
    __m512i mismatch512 = _mm512_set1_epi8(this->w_mismatch + shift);
    __m512i e_del512    = _mm512_set1_epi8(this->e_del);
    __m512i oe_del512   = _mm512_set1_epi8(this->o_del + this->e_del);
    __m512i e_ins512    = _mm512_set1_epi8(this->e_ins);
    __m512i oe_ins512   = _mm512_set1_epi8(this->o_ins + this->e_ins);
    __m512i five512     = _mm512_set1_epi8(DUMMY5); // ambig mapping element
    __m512i gmax512     = zero512; // exit1 = zero512;
    __m512i te512       = _mm512_set1_epi16(-1);  // changed to -1
    __m512i te512_      = _mm512_set1_epi16(-1);  // changed to -1
    
    __mmask64 exit0 = initialExit;

    tid = 0;  // no threading for now !!
    uint8_t *H0     = H8_0 + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *H1     = H8_1 + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *Hmax   = H8_max + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *F      = F8 + tid * SIMD_WIDTH8 * this->maxQerLen;
    uint8_t *rowMax = rowMax8 + tid * SIMD_WIDTH8 * this->maxRefLen;
    
    
    if (!this->fast8)   // the fast DP initializes H0/F itself (G domain)
    for (int i=0; i <=ncol; i++)
    {
        _mm512_store_si512((__m512*) (H0 + i * SIMD_WIDTH8), zero512);
        _mm512_store_si512((__m512*) (Hmax + i * SIMD_WIDTH8), zero512);
        _mm512_store_si512((__m512*) (F + i * SIMD_WIDTH8), zero512);
    }

    __m512i max512 = zero512, imax512, pimax512 = zero512;
    __mmask64 mask512 = 0x0000;
    __mmask64 minsc_msk = 0x0000;

    __m512i qe512 = _mm512_set1_epi8(0);
    _mm512_store_si512((__m512i *)(H0), zero512);
    _mm512_store_si512((__m512i *)(H1), zero512);

    // Lanes whose reference byte has its msb set in every row (padding lanes,
    // empty windows): every cell of such a lane gets m = 0 from the row mask,
    // whatever its query byte is, so their column-mask bits are don't-cares.
    // Setting them keeps the mask-free column range [0, jfast) of padded
    // blocks as long as in full blocks.
    uint64_t liveLanes = 0;
    for (int r = 0; r < nrow; r++)
        liveLanes |= ~(uint64_t)_mm512_movepi8_mask(_mm512_load_si512((__m512i *)(seq1SoA + r * SIMD_WIDTH8)));
    const uint64_t dead = ~liveLanes;
    // column-invariant masks: ~(s2 == DUMMY5) and ~msb(s2)
    uint64_t *colNdm = colMask8;
    uint64_t *colNhi = colMask8 + this->maxQerLen;
    for (int j = 0; j < ncol; j++) {
        __m512i s2 = _mm512_load_si512((__m512i *)(seq2SoA + j * SIMD_WIDTH8));
        colNdm[j] = ~(uint64_t)_mm512_cmpeq_epu8_mask(s2, five512) | dead;
        colNhi[j] = ~(uint64_t)_mm512_movepi8_mask(s2) | dead;
    }
    int jfast = 0;
    while (jfast < ncol && colNdm[jfast] == ~(uint64_t)0 && colNhi[jfast] == ~(uint64_t)0) ++jfast;

    const bool sameGap = (this->o_del + this->e_del == this->o_ins + this->e_ins);
    int i, limit = nrow;
    /* Per-row bookkeeping after the DP of row i (Blocks I and II of stock),
     * applied to rows in order; IMAX is the row maximum (uint8 H domain).
     * Breaks out of the row loop exactly where stock breaks (limit = i++). */
#define KSWV8_ROW_END(IMAX, IQE, DONE, QEUPD)                               \
    {                                                                       \
        __m512i i512 = _mm512_set1_epi16(i);                                \
        if (i > 0)                                                          \
        {                                                                   \
            __mmask64 msk64 = _mm512_cmpgt_epu8_mask(IMAX, pimax512);       \
            msk64 |= mask512;                                               \
            pimax512 = _mm512_mask_blend_epi8(msk64, pimax512, zero512);    \
            pimax512 = _mm512_mask_blend_epi8(minsc_msk, zero512, pimax512); \
            pimax512 = _mm512_mask_blend_epi8(exit0, zero512, pimax512);    \
            _mm512_store_si512((__m512i *) (rowMax + (i-1)*SIMD_WIDTH8), pimax512); \
            mask512 = ~msk64;                                               \
        }                                                                   \
        pimax512 = IMAX;                                                    \
        minsc_msk = _mm512_cmpge_epu8_mask(IMAX, minsc512);                 \
        minsc_msk &= minsc_msk_a;                                           \
        __mmask64 cmp0 = _mm512_cmpgt_epu8_mask(IMAX, gmax512);             \
        cmp0 &= exit0;                                                      \
        gmax512 = _mm512_mask_blend_epi8(cmp0, gmax512, IMAX);              \
        te512 = _mm512_mask_blend_epi16((__mmask32)cmp0, te512,  i512);     \
        te512_ = _mm512_mask_blend_epi16((__mmask32) (cmp0 >> SIMD_WIDTH16), te512_,  i512); \
        QEUPD(cmp0, IQE)                                                    \
        cmp0 = _mm512_cmpge_epu8_mask(gmax512, endsc512);                   \
        cmp0 &= endsc_msk_a;                                                \
        __m512i left512 = _mm512_adds_epu8(gmax512, sft512);                \
        __mmask64 cmp2 = _mm512_cmpge_epu8_mask(left512, cmax512);          \
        exit0 = (~(cmp0 | cmp2)) & exit0;                                   \
        if (exit0 == 0)                                                     \
        {                                                                   \
            limit = i++;                                                    \
            goto DONE;                                                      \
        }                                                                   \
        i++;                                                                \
    }

#define KSWV8_QE_BLEND(C, IQE) qe512 = _mm512_mask_blend_epi8(C, qe512,  IQE);
    /* Fast DP: qe of a lane is the row's iqe at the lane's last gmax update,
     * where iqe = the last column at which the running row maximum strictly
     * increased (stock: a blend of the column counter per cell). The fast DP
     * stores the per-cell "strict increase" masks of each row in a slot
     * (one uint64_t per column) instead, and laneSlot[l] remembers the slot
     * of the row that last updated gmax of lane l; slots no lane refers to are
     * recycled. After the DP, qe[l] = the last column whose mask has bit l,
     * as uint8 (stock's column counter is uint8 as well). */
#define KSWV8_QE_SLOT(C, S)                                                 \
    {                                                                       \
        uint64_t u_ = (C);                                                  \
        if (u_) {                                                           \
            sref[S] += __builtin_popcountll(u_);                            \
            do {                                                            \
                int l_ = __builtin_ctzll(u_); u_ &= u_ - 1;                 \
                int o_ = laneSlot[l_];                                      \
                if (o_ >= 0 && --sref[o_] == 0) sfree[nfree++] = o_;        \
                laneSlot[l_] = S;                                           \
            } while (u_);                                                   \
        }                                                                   \
        if (sref[S] == 0) sfree[nfree++] = S;                               \
    }

#if KSWV8_LAZY_QE
#define KSWV8_QE_FORWARD(C, S)                                            \
    if constexpr (UseQueryMasks) KSWV8_QE_SLOT(C, S)                       \
    else changedWinners |= C;
#else
#define KSWV8_QE_FORWARD(C, S) KSWV8_QE_SLOT(C, S)
#endif

    i = 0;
    if (this->fast8)
    {
        uint8_t *const nativeH = H0, *const nativeF = F;
        uint8_t *Hout = H0, *Fout = F;
#if KSWV8_LAZY_QE
        RescueCheckpoint8 checkpoint(rescuePlanes, ncol);
        uint64_t changedWinners = 0;
        if constexpr (!UseQueryMasks) {
            H0 = checkpoint.h(checkpoint.input);
            F = checkpoint.f(checkpoint.input);
        }
#endif
        int8_t laneSlot[SIMD_WIDTH8];
        int16_t sref[KSWV8_NSLOT];
        int sfree[KSWV8_NSLOT], nfree = KSWV8_NSLOT;
        if constexpr (UseQueryMasks) {
            for (int l = 0; l < SIMD_WIDTH8; l++) laneSlot[l] = -1;
            for (int k = 0; k < KSWV8_NSLOT; k++) { sref[k] = 0; sfree[k] = KSWV8_NSLOT - 1 - k; }
        }
        /* Fast DP (KSWV8G_*): G = H - 128. Rows past nrow in the last pass
         * are computed but never processed (the wrapper fills KSWV8_NR - 1
         * spare rows of seq1SoA with 0xFF, so they read defined bytes). */
        const __m512i perm512 = _mm512_sub_epi8(permSft512, sft512);  // raw scores (int8)
        const __m512i neg128 = _mm512_set1_epi8(-128);
        __m512i allmax = zero512;
#if KSWV8_GAPFREE
        if constexpr (VirtualF)
            checkpoint.zeroFTiles[checkpoint.input] = ~uint32_t{0};
#endif
        for (int c = 0; c <= ncol; c++)
        {
            _mm512_store_si512((__m512i *) (H0 + c * SIMD_WIDTH8), neg128);
#if KSWV8_GAPFREE
            if constexpr (!VirtualF)
#endif
            _mm512_store_si512((__m512i *) (F + c * SIMD_WIDTH8), neg128);
        }
#if KSWV8_GAPFREE
        constexpr int tile_width = RescueCheckpoint8::tileWidth;
        uint8_t top_zero[(RescueCheckpoint8::maxCols+tile_width-1)/tile_width];
        if constexpr (GapFree && !VirtualF)
            memset(top_zero, 1, sizeof(top_zero));
        const uint8_t *score_input = seq2SoA;
#if KSWV8_QUERY_FAMILY
        auto *workspace = reinterpret_cast<uint8_t *>(qslot8);
        if constexpr (Family) {
            RescueFamily8::fill(workspace, seq2SoA, ncol, perm512);
            score_input = workspace + RescueFamily8::headers * SIMD_WIDTH8;
        }
#endif
#endif
        while (i < nrow)
        {
            __m512i s1a = _mm512_load_si512((__m512i *)(seq1SoA + (i + 0) * SIMD_WIDTH8));
            __m512i s1b = _mm512_load_si512((__m512i *)(seq1SoA + (i + 1) * SIMD_WIDTH8));
            __m512i s1c = KSWV8_NR >= 3? _mm512_load_si512((__m512i *)(seq1SoA + (i + 2) * SIMD_WIDTH8)) : s1b;
            __m512i s1d = KSWV8_NR >= 4? _mm512_load_si512((__m512i *)(seq1SoA + (i + 3) * SIMD_WIDTH8)) : s1c;
            __mmask64 rowNhiA = ~_mm512_movepi8_mask(s1a);
            __mmask64 rowNhiB = ~_mm512_movepi8_mask(s1b);
            __mmask64 rowNhiC = ~_mm512_movepi8_mask(s1c);
            __mmask64 rowNhiD = ~_mm512_movepi8_mask(s1d);
#if KSWV8_QUERY_FAMILY
            const __m512i family_bias = Family ? _mm512_load_si512(qslot8) : neg128;
            if constexpr (Family) {
                s1a = _mm512_add_epi8(s1a, family_bias);
                s1b = _mm512_add_epi8(s1b, family_bias);
                s1c = _mm512_add_epi8(s1c, family_bias);
                s1d = _mm512_add_epi8(s1d, family_bias);
            }
#endif
            __m512i ea = neg128, eb = neg128, ec = neg128, ed = neg128;
            __m512i imaxa = neg128, imaxb = neg128, imaxc = neg128, imaxd = neg128;
            // mask slots of rows a..d (at most 64 slots are referenced by lanes)
            int slotA = 0, slotB = 0, slotC = 0, slotD = 0;
            uint64_t *qma = nullptr, *qmb = nullptr, *qmc = nullptr, *qmd = nullptr;
            if constexpr (UseQueryMasks) {
                slotA = sfree[--nfree]; slotB = sfree[--nfree];
                slotC = KSWV8_NR >= 3? sfree[--nfree] : slotB;
                slotD = KSWV8_NR >= 4? sfree[--nfree] : slotC;
                qma = qslot8 + (size_t)slotA * this->maxQerLen;
                qmb = qslot8 + (size_t)slotB * this->maxQerLen;
                qmc = qslot8 + (size_t)slotC * this->maxQerLen;
                qmd = qslot8 + (size_t)slotD * this->maxQerLen;
            }
            __m512i h00a = neg128, h00b = neg128, h00c = neg128, h00d = neg128; // H(., -1) = 0
#if KSWV8_LAZY_QE
            if constexpr (!UseQueryMasks) {
                checkpoint.begin_pass();
                Hout = checkpoint.h(checkpoint.output);
                Fout = checkpoint.f(checkpoint.output);
            }
#endif
            int j;
#if KSWV8_GAPFREE
            if constexpr (GapFree) {
                // Written to depend on GapFree, so Clang checks it only where this branch is instantiated.
                static_assert(!GapFree || (!UseQueryMasks && !RealLanesOnly));
                const bool full_rows = (rowNhiA & rowNhiB & rowNhiC & rowNhiD) == ~__mmask64(0);
                const uint32_t top_zero_tiles = checkpoint.zeroFTiles[checkpoint.input];
                uint32_t bottom_zero_tiles = 0;
                for (j = 0; j < ncol; ) {
                    const int begin = j;
                    const int tile_end = std::min(begin+tile_width, int(ncol));
                    // Each block consumes its prior-pass bottom F flag before
                    // replacing it with the corresponding flag for this pass.
                    const int tile = begin/tile_width;
                    const uint32_t tile_bit = uint32_t{1} << tile;
                    const bool zero_top = top_zero_tiles & tile_bit;
                    const bool zero_faces = zero_top && rescue_gap_is_zero(ea,neg128) &&
                        rescue_gap_is_zero(eb,neg128) && rescue_gap_is_zero(ec,neg128) && rescue_gap_is_zero(ed,neg128);
                    if (zero_faces) {
                        const __m512i incoming_a=h00a, incoming_b=h00b, incoming_c=h00c, incoming_d=h00d;
                        const __m512i prior_a=imaxa, prior_b=imaxb, prior_c=imaxc, prior_d=imaxd;
                        imaxa=imaxb=imaxc=imaxd=neg128;
                        if constexpr (VirtualF)
                            KSWV8G_BLOCK(full_rows, 1, neg128, KSWV8G_SAVE_H)
                        else
                            KSWV8G_BLOCK(full_rows, 1, KSWV8G_LOAD_F, KSWV8G_SAVE)
                        const __m512i high = _mm512_max_epi8(_mm512_max_epi8(imaxa,imaxb),
                                                            _mm512_max_epi8(imaxc,imaxd));
                        // The lowest score that can open a gap is 8.
                        const bool accepted = !_mm512_cmpgt_epi8_mask(high,_mm512_set1_epi8(-121));
                        if (accepted) {
                            imaxa=_mm512_max_epi8(prior_a,imaxa);
                            imaxb=_mm512_max_epi8(prior_b,imaxb);
                            imaxc=_mm512_max_epi8(prior_c,imaxc);
                            imaxd=_mm512_max_epi8(prior_d,imaxd);
                            bottom_zero_tiles |= tile_bit;
                            continue;
                        }
                        // H/F input planes remain immutable. The dense pass
                        // overwrites the speculative output before reduction.
                        j=begin;
                        h00a=incoming_a; h00b=incoming_b; h00c=incoming_c; h00d=incoming_d;
                        imaxa=prior_a; imaxb=prior_b; imaxc=prior_c; imaxd=prior_d;
                    }
                    __m512i bottom_f = neg128;
                    const uint8_t *tile_f = zero_top ? rescue_floor_tile.data() :
                        F + (begin + 1) * SIMD_WIDTH8;
                    KSWV8G_BLOCK(full_rows, 0, KSWV8G_TILE_LOAD_F, KSWV8G_METADATA);
                    if (rescue_gap_is_zero(bottom_f, neg128))
                        bottom_zero_tiles |= tile_bit;
                }
                checkpoint.zeroFTiles[checkpoint.output] = bottom_zero_tiles;
            } else
#endif
            if ((rowNhiA & rowNhiB & rowNhiC & rowNhiD) == ~(__mmask64)0) {
                if (sameGap) KSWV8G_PASS(1, 1) else KSWV8G_PASS(0, 1)
            } else {
                if (sameGap) KSWV8G_PASS(1, 0) else KSWV8G_PASS(0, 0)
            }
            __m512i rm;
            rm = _mm512_xor_si512(imaxa, neg128); allmax = _mm512_max_epu8(allmax, rm);
            KSWV8_ROW_END(rm, slotA, fast_done, KSWV8_QE_FORWARD)
            if (i >= nrow) break;
            rm = _mm512_xor_si512(imaxb, neg128); allmax = _mm512_max_epu8(allmax, rm);
            KSWV8_ROW_END(rm, slotB, fast_done, KSWV8_QE_FORWARD)
            if (KSWV8_NR >= 3) {
                if (i >= nrow) break;
                rm = _mm512_xor_si512(imaxc, neg128); allmax = _mm512_max_epu8(allmax, rm);
                KSWV8_ROW_END(rm, slotC, fast_done, KSWV8_QE_FORWARD)
            }
            if (KSWV8_NR >= 4) {
                if (i >= nrow) break;
                rm = _mm512_xor_si512(imaxd, neg128); allmax = _mm512_max_epu8(allmax, rm);
                KSWV8_ROW_END(rm, slotD, fast_done, KSWV8_QE_FORWARD)
            }
#if KSWV8_LAZY_QE
            if constexpr (!UseQueryMasks) {
                checkpoint.retain(changedWinners);
                changedWinners = 0;
                checkpoint.advance();
                H0 = Hout;
                F = Fout;
            }
#endif
        }
    fast_done:
        // a processed row reached 255 - sft somewhere: stock's uint8 clamp
        // may have applied, recompute the block exactly below
        if (_mm512_cmpge_epu8_mask(allmax, _mm512_set1_epi8((char)(255 - shift))) == 0)
        {
            if constexpr (UseQueryMasks) {
                uint8_t qeL[SIMD_WIDTH8] __attribute((aligned(64)));
                for (int l = 0; l < SIMD_WIDTH8; l++)
                {
                    qeL[l] = 0;   // stock's qe512 starts at 0
                    if (laneSlot[l] < 0) continue;
                    const uint64_t *mk = qslot8 + (size_t)laneSlot[l] * this->maxQerLen;
                    int c = ncol - 1;
                    while (c >= 0 && !((mk[c] >> l) & 1)) c--;
                    qeL[l] = (uint8_t) c;
                }
                qe512 = _mm512_load_si512((__m512i *) qeL);
            }
#if KSWV8_LAZY_QE
            else {
                // Every winning lane refers to the H/F entry for its exact
                // best target row. Gather the entries and replay once.
                checkpoint.retain(changedWinners);
                alignas(64) int16_t bestRows[SIMD_WIDTH8];
                _mm512_store_si512(bestRows, te512);
                _mm512_store_si512(bestRows + SIMD_WIDTH16, te512_);
                alignas(64) uint8_t replayRows[KSWV8_NR][SIMD_WIDTH8];
                memset(replayRows, 0xff, sizeof(replayRows));
                uint64_t slotMask[RescueCheckpoint8::slots]{};
                uint64_t rowEndMask[KSWV8_NR]{};
                uint8_t used[SIMD_WIDTH8];
                int usedCount = 0;
                for (int lane = 0; lane < SIMD_WIDTH8; ++lane) {
                    const int slot = checkpoint.winners[lane];
                    if (slot < 0) continue;
                    const int row = bestRows[lane];
                    assert(row >= 0 && row < nrow);
                    const int passStart = row & ~(KSWV8_NR - 1);
                    const uint64_t bit = uint64_t(1) << lane;
                    if (!slotMask[slot]) used[usedCount++] = slot;
                    slotMask[slot] |= bit;
                    rowEndMask[row % KSWV8_NR] |= bit;
                    for (int r = 0; r < KSWV8_NR; ++r)
                        replayRows[r][lane] = seq1SoA[(passStart + r) * SIMD_WIDTH8 + lane];
                }
                uint64_t pending = rowEndMask[0] | rowEndMask[1] | rowEndMask[2] | rowEndMask[3];
                if (pending) {
                    H0 = nativeH;
                    F = nativeF;
#if KSWV8_GAPFREE
                    if constexpr (VirtualF) {
                        // Lane masks are disjoint. Lanes in virtual slots retain
                        // the floor value already present in the gather result.
                        for (int first = 1; first <= ncol; first += tile_width) {
                            const uint32_t tile_bit = uint32_t{1} << ((first - 1) / tile_width);
                            const int last = std::min(first + tile_width - 1, int(ncol));
                            uint8_t physical_slots[SIMD_WIDTH8];
                            int physical_count = 0;
                            for (int k = 0; k < usedCount; ++k) {
                                const int slot = used[k];
                                if (!(checkpoint.zeroFTiles[slot] & tile_bit))
                                    physical_slots[physical_count++] = slot;
                            }
                            for (int c = first; c <= last; ++c) {
                                __m512i h = neg128, f = neg128;
                                const size_t offset = size_t(c) * SIMD_WIDTH8;
                                for (int k = 0; k < usedCount; ++k) {
                                    const int slot = used[k];
                                    h = _mm512_mask_loadu_epi8(h, slotMask[slot], checkpoint.h(slot) + offset);
                                }
                                for (int k = 0; k < physical_count; ++k) {
                                    const int slot = physical_slots[k];
                                    f = _mm512_mask_loadu_epi8(f, slotMask[slot], checkpoint.f(slot) + offset);
                                }
                                _mm512_store_si512(H0 + offset, h);
                                _mm512_store_si512(F + offset, f);
                            }
                        }
                    } else
#endif
                    for (int c = 1; c <= ncol; ++c) {
                        __m512i h = neg128, f = neg128;
                        const size_t offset = size_t(c) * SIMD_WIDTH8;
                        for (int k = 0; k < usedCount; ++k) {
                            const int slot = used[k];
                            h = _mm512_mask_loadu_epi8(h, slotMask[slot], checkpoint.h(slot) + offset);
                            f = _mm512_mask_loadu_epi8(f, slotMask[slot], checkpoint.f(slot) + offset);
                        }
                        _mm512_store_si512(H0 + offset, h);
                        _mm512_store_si512(F + offset, f);
                    }
                    const __m512i s1a = _mm512_load_si512(replayRows[0]);
                    const __m512i s1b = _mm512_load_si512(replayRows[1]);
                    const __m512i s1c = _mm512_load_si512(replayRows[2]);
                    const __m512i s1d = _mm512_load_si512(replayRows[3]);
                    const __mmask64 rowNhiA = ~_mm512_movepi8_mask(s1a);
                    const __mmask64 rowNhiB = ~_mm512_movepi8_mask(s1b);
                    const __mmask64 rowNhiC = ~_mm512_movepi8_mask(s1c);
                    const __mmask64 rowNhiD = ~_mm512_movepi8_mask(s1d);
                    __m512i ea = neg128, eb = neg128, ec = neg128, ed = neg128;
                    __m512i imaxa = neg128, imaxb = neg128, imaxc = neg128, imaxd = neg128;
                    uint64_t *qma = nullptr, *qmb = nullptr, *qmc = nullptr, *qmd = nullptr;
                    __m512i h00a = neg128, h00b = neg128, h00c = neg128, h00d = neg128;
                    const __m512i best = _mm512_xor_si512(gmax512, neg128);
#define KSWV8G_FIND                                                        \
    const uint64_t found = pending & (                                      \
        _mm512_mask_cmpeq_epi8_mask(rowEndMask[0], ha, best) |               \
        _mm512_mask_cmpeq_epi8_mask(rowEndMask[1], hb, best) |               \
        _mm512_mask_cmpeq_epi8_mask(rowEndMask[2], hc, best) |               \
        _mm512_mask_cmpeq_epi8_mask(rowEndMask[3], hd, best));                \
    qe512 = _mm512_mask_set1_epi8(qe512, found, (uint8_t)j);                 \
    pending &= ~found;
                    for (int j = 0; j < ncol && pending; ++j)
                        KSWV8G_CELL(1, 2, 0, 0, seq2SoA, KSWV8G_FIND)
#undef KSWV8G_FIND
                    assert(!pending);
                }
            }
#endif
            goto dp_done;
        }
#ifdef KSWV_TEST_HOOKS
        this->exactReruns8++;
#endif
        // Exact rerun always uses the native scratch arrays.
        H0 = nativeH;
        F = nativeF;
        i = 0; limit = nrow;
        gmax512 = zero512;
        te512 = _mm512_set1_epi16(-1);
        te512_ = _mm512_set1_epi16(-1);
        qe512 = zero512;
        pimax512 = zero512;
        mask512 = 0; minsc_msk = 0;
        exit0 = initialExit;
        for (int c = 0; c <= ncol; c++)
        {
            _mm512_store_si512((__m512*) (H0 + c * SIMD_WIDTH8), zero512);
            _mm512_store_si512((__m512*) (F + c * SIMD_WIDTH8), zero512);
        }
    }
    /* Exact uint8 DP, one row per pass (used when the fast DP may differ). */
    for (; i < nrow; )
    {
        __m512i e11 = zero512;
        __m512i s1;
        int j ;
        
        s1 = _mm512_load_si512((__m512i *)(seq1SoA + (i + 0) * SIMD_WIDTH8));
        __mmask64 rowNhi = ~_mm512_movepi8_mask(s1);
        imax512 = zero512;
        __m512i iqe512 = _mm512_set1_epi8(-1);

        __m512i l512 = zero512;
        if (rowNhi == ~(__mmask64)0) {
            if (sameGap) KSWV8_ROW_LOOP(1, 1) else KSWV8_ROW_LOOP(0, 1)
        } else {
            if (sameGap) KSWV8_ROW_LOOP(1, 0) else KSWV8_ROW_LOOP(0, 0)
        }
        KSWV8_ROW_END(imax512, iqe512, dp_done, KSWV8_QE_BLEND)
    }
dp_done:
#undef KSWV8_ROW_END
#undef KSWV8_QE_BLEND
#undef KSWV8_QE_SLOT
#undef KSWV8_QE_FORWARD

    pimax512 = _mm512_mask_blend_epi8(mask512, pimax512, zero512);
    pimax512 = _mm512_mask_blend_epi8(minsc_msk, zero512, pimax512);
    pimax512 = _mm512_mask_blend_epi8(exit0, zero512, pimax512);
    _mm512_store_si512((__m512i *) (rowMax + (i-1) * SIMD_WIDTH8), pimax512);

    /******************* DP loop over *****************************/   
    /**************** Partial output setting **********************/
    uint8_t score[SIMD_WIDTH8] __attribute((aligned(64)));
    int16_t te1[SIMD_WIDTH8] __attribute((aligned(64)));    
    uint8_t qe[SIMD_WIDTH8] __attribute((aligned(64)));    
    int16_t low[SIMD_WIDTH8] __attribute((aligned(64)));
    int16_t high[SIMD_WIDTH8] __attribute((aligned(64)));
    
    _mm512_store_si512((__m512i *) score, gmax512); 
    _mm512_store_si512((__m512i *) te1, te512);
    _mm512_store_si512((__m512i *) (te1 + SIMD_WIDTH16), te512_);
    _mm512_store_si512((__m512i *) qe, qe512);

    int live = 0;
    for (int l=0; l<SIMD_WIDTH8 && (po_ind + l) < numPairs; l++) {
        int ind = po_ind + l;
        int16_t *te;
        if (i < SIMD_WIDTH16) te = te1;
        else te = te1;
#if !MAINY
        ind = p[l].regid;    // index of corr. aln
        if (RealLanesOnly || phase) {
            if (aln[ind].score == score[l]) {
                aln[ind].tb = aln[ind].te - te[l];
                aln[ind].qb = aln[ind].qe - qe[l];
            }
        } else {
            aln[ind].score = score[l] + shift < 255? score[l] : 255;
            aln[ind].te = te[l];
            aln[ind].qe = qe[l];
            if (aln[ind].score != 255) {
                qe[l] = 1;
                live ++;                
            }
            else qe[l] = 0;
        }
#else
        aln[ind].score = score[l] + shift < 255? score[l] : 255;
        aln[ind].te = te[l];
        aln[ind].qe = qe[l];
        if (aln[ind].score != 255) {
            qe[l] = 1;
            live ++;                
        }
        else qe[l] = 0;     
#endif
    }
    
#if !MAINY
    if (RealLanesOnly || phase) return 1;
#endif

    if (live == 0) return 1;

    /*************** Score2 and te2 *******************/
    int qmax = this->g_qmax;
    int maxl = 0 , minh = nrow;
    for (int i=0; i<SIMD_WIDTH8; i++)
    {
        int val = (score[i] + qmax - 1) / qmax;

        int16_t *te;
        if (i < SIMD_WIDTH16) te = te1;
        else te = te1;

        low[i] = te[i] - val;
        high[i] = te[i] + val;
        if (qe[i]) {
            maxl = maxl < low[i] ? low[i] : maxl;
            minh = minh > high[i] ? high[i] : minh;
        }
    }

    max512 = zero512;
    te512 = _mm512_set1_epi16(-1);
    te512_ = _mm512_set1_epi16(-1);
    __m512i low512 = _mm512_load_si512((__m512i*) low);    // make it int16
    __m512i high512 = _mm512_load_si512((__m512i*) high);  // int16
    __m512i low512_ = _mm512_load_si512((__m512i*) (low + SIMD_WIDTH16));    // make it int16
    __m512i high512_ = _mm512_load_si512((__m512i*) (high + SIMD_WIDTH16));  // int16

    
    __m512i rmax512;
    for (int i=0; i< maxl; i++)
    {
        __m512i i512 = _mm512_set1_epi16(i);
        rmax512 = _mm512_load_si512((__m512i*) (rowMax + i*SIMD_WIDTH8));

        __mmask64 mask11 = _mm512_cmpgt_epi16_mask(low512, i512);
        __mmask64 mask12 = _mm512_cmpgt_epi16_mask(low512_, i512);
        __mmask64 mask2 = _mm512_cmpgt_epu8_mask(rmax512, max512);
        __mmask64 mask1 = mask11 | (mask12 << SIMD_WIDTH16);        
        mask2 &= mask1;
        max512 = _mm512_mask_blend_epi8(mask2, max512, rmax512);
        te512  = _mm512_mask_blend_epi16(mask2, te512, i512);
        te512_ = _mm512_mask_blend_epi16(mask2 >> SIMD_WIDTH16, te512_, i512);
    }   

    // Added new block -- due to bug
    int16_t rlen[SIMD_WIDTH8] __attribute((aligned(64)));
    for (int i=0; i<SIMD_WIDTH8; i++) rlen[i] = p[i].len1;
    __m512i rlen512 = _mm512_load_si512(rlen);
    __m512i rlen512_ = _mm512_load_si512(rlen + SIMD_WIDTH16);

    static bool flg = 1;
    // high = te + val is int16_t and wraps for te near 32767; stock then starts
    // this scan at a negative row and reads before rowMax (UB). Without a wrap
    // high >= -1, so starting at row 0 changes nothing in any in-bounds case.
    int hstart = minh + 1 < 0? 0 : minh + 1;
    for (int i=hstart; i<limit; i++)
    //for (int i=minh; i<limit; i++)
    {
        __m512i i512 = _mm512_set1_epi16(i);
        rmax512 = _mm512_load_si512((__m512i*) (rowMax + i*SIMD_WIDTH8));
        __mmask64 mask11 = _mm512_cmpgt_epi16_mask(i512, high512);
        __mmask64 mask12 = _mm512_cmpgt_epi16_mask(i512, high512_);
        __mmask64 mask2 = _mm512_cmpgt_epu8_mask(rmax512, max512);
        __mmask64 mask1 = mask11 | (mask12 << SIMD_WIDTH16);
        mask2 &= mask1;
        // new, bug
        __mmask64 mask11_ = _mm512_cmpgt_epi16_mask(rlen512, i512);
        __mmask64 mask12_ = _mm512_cmpgt_epi16_mask(rlen512_, i512);
        __mmask64 mask1_ = mask11_ | (mask12_ << SIMD_WIDTH16);
        mask2 &= mask1_;        
        max512 = _mm512_mask_blend_epi8(mask2, max512, rmax512);
        te512 = _mm512_mask_blend_epi16(mask2, te512, i512);
        te512_ = _mm512_mask_blend_epi16(mask2 >> SIMD_WIDTH16, te512_, i512);
    }
    
    int16_t temp4[SIMD_WIDTH8] __attribute((aligned(64)));
    _mm512_store_si512((__m512i *) temp, max512);
    _mm512_store_si512((__m512i *) temp4, te512);
    _mm512_store_si512((__m512i *) (temp4 + SIMD_WIDTH16), te512_);
    
    for (int i=0; i<SIMD_WIDTH8  && (po_ind + i) < numPairs; i++)
    {
        int ind = po_ind + i;
        int16_t *te2;
        // if (i < SIMD_WIDTH16) te2 = temp4;
        // else te2 = temp4;
        te2 = temp4;
#if !MAINY
        ind = p[i].regid;    // index of corr. aln
#endif
        if (qe[i]) {
            aln[ind].score2 = (temp[i] == 0? (int)-1: (uint8_t) temp[i]);
            aln[ind].te2 = te2[i];
        } else {
            aln[ind].score2 = -1;
            aln[ind].te2 = -1;
        }
        
#if MAXI
        fprintf(stderr, "score: %d, te: %d, qe: %d, score2: %d, te2: %d\n",
                aln[ind].score, aln[ind].te, aln[ind].qe, aln[ind].score2, aln[ind].te2);
#endif
    }

    return 1;
#if KSWV8_GAPFREE
    };
    if constexpr (!UseQueryMasks && !RealLanesOnly) {
        if (rescuePlanes && rescue_gapfree_enabled()) {
            bool tile_eligible = true;
            const int real = std::min(numPairs-po_ind, SIMD_WIDTH8);
            for (int lane = 0; lane < real; ++lane)
                tile_eligible &= p[lane].len2 <= 249;
            if (tile_eligible) {
#if KSWV8_QUERY_FAMILY
                if (RescueScratch8::from_slots(qslot8)->family_ready) {
                    return run(std::integral_constant<int, 2>{});
                }
#endif
                return run(std::true_type{});
            }
        }
    }
    return run(std::false_type{});
#endif
}

/*********************************** Vectorized Code 16 bit *****************************/
/// 16 bit lanes
void kswv::getScores16(SeqPair *pairArray,
                       uint8_t *seqBufRef,
                       uint8_t *seqBufQer,
                       kswr_t* aln,
                       int32_t numPairs,
                       uint16_t numThreads,
                       int phase)
{
    kswvBatchWrapper16(pairArray, seqBufRef, seqBufQer, aln,
                       numPairs, numThreads, phase);
}

void kswv::kswvBatchWrapper16(SeqPair *pairArray,
                              uint8_t *seqBufRef,
                              uint8_t *seqBufQer,
                              kswr_t* aln,
                              int32_t numPairs,                           
                              uint16_t numThreads,
                              int phase)
{
    int64_t st1, st2, st3, st4, st5;
#if RDT
    st1 = __rdtsc();
#endif
    
    // per-object SoA buffers (allocated once in the constructor)
    assert(numThreads <= this->soaThreads);
    int16_t *seq1SoA = (int16_t *) this->soa1;
    int16_t *seq2SoA = (int16_t *) this->soa2;

    assert(seq1SoA != NULL);
    assert(seq2SoA != NULL);    
    
    int32_t ii;
    int32_t roundNumPairs = ((numPairs + SIMD_WIDTH16 - 1) / SIMD_WIDTH16 ) * SIMD_WIDTH16;
    // assert(roundNumPairs < BATCH_SIZE * SEEDS_PER_READ);
    for(ii = numPairs; ii < roundNumPairs; ii++)
    {
        pairArray[ii].regid = ii;
        pairArray[ii].id = ii;
        pairArray[ii].len1 = 0;
        pairArray[ii].len2 = 0;
    }

#if RDT
    st2 = __rdtsc();
#endif
    
#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    {
        // Sort the sequences according to decreasing order of lengths
        SeqPair *tempArray = (SeqPair *)_mm_malloc(SORT_BLOCK_SIZE * numThreads *
                                                   sizeof(SeqPair), 64);
        int16_t *hist = (int16_t *)_mm_malloc((this->maxQerLen + 32) * numThreads *
                                              sizeof(int16_t), 64);
        
        #pragma omp parallel num_threads(numThreads)
        {
            int32_t tid = omp_get_thread_num();
            SeqPair *myTempArray = tempArray + tid * SORT_BLOCK_SIZE;
            int16_t *myHist = hist + tid * (this->maxQerLen + 32);
            
            #pragma omp for
            for(ii = 0; ii < roundNumPairs; ii+=SORT_BLOCK_SIZE)
            {
                int32_t first, last;
                first = ii;
                last  = ii + SORT_BLOCK_SIZE;
                if(last > roundNumPairs) last = roundNumPairs;
                sortPairsLen(pairArray + first, last - first, myTempArray, myHist);
            }
        }
        _mm_free(hist);
    }
#endif

#if RDT
    st3 = __rdtsc();
#endif
    
// #pragma omp parallel num_threads(numThreads)
    {
        int32_t i;
        // uint16_t tid = omp_get_thread_num();
        uint16_t tid = 0;  // no threading here.
        int16_t *mySeq1SoA = NULL;
        mySeq1SoA = seq1SoA + tid * this->maxRefLen * SIMD_WIDTH16;
        assert(mySeq1SoA != NULL);
            
        int16_t *mySeq2SoA = NULL;
        mySeq2SoA = seq2SoA + tid * this->maxQerLen * SIMD_WIDTH16;
        assert(mySeq1SoA != NULL);
        
        uint8_t *seq1;
        uint8_t *seq2;
        
        int nstart = 0, nend = numPairs;


//#pragma omp for schedule(dynamic, 128)
        for(i = nstart; i < nend; i+=SIMD_WIDTH16)
        {
            int32_t j, k;
            int maxLen1 = 0;
            int maxLen2 = 0;

            for(j = 0; j < SIMD_WIDTH16; j++)
            {
                SeqPair sp = pairArray[i + j];
#if MAINY
                seq1 = seqBufRef + (int64_t)sp.id * this->maxRefLen;
#else
                seq1 = seqBufRef + sp.idr;
#endif
                assert(sp.len1 < this->maxRefLen);
                for(k = 0; k < sp.len1; k++)
                {
                    mySeq1SoA[k * SIMD_WIDTH16 + j] = (seq1[k] == AMBIG_ ? AMBR16:seq1[k]);
                }
                if(maxLen1 < sp.len1) maxLen1 = sp.len1;
            }
            for(j = 0; j < SIMD_WIDTH16; j++)
            {
                SeqPair sp = pairArray[i + j];
                for(k = sp.len1; k <= maxLen1; k++) //removed "="
                {
                    // mySeq1SoA[k * SIMD_WIDTH16 + j] = DUMMY1_;
                    mySeq1SoA[k * SIMD_WIDTH16 + j] = 0xFFFF;
                }
            }

            for(j = 0; j < SIMD_WIDTH16; j++)
            {
                SeqPair sp = pairArray[i + j];
#if MAINY
                seq2 = seqBufQer + (int64_t)sp.id * this->maxQerLen;
#else
                seq2 = seqBufQer + sp.idq;
#endif
                assert(sp.len2 <= this->maxQerLen);


                // int quanta = 8 - sp.len2 % 8;  // based on SSE-16 bit lane
                int quanta = (sp.len2 + 8 - 1)/8;  // based on SSE-16 bit lane
                quanta *= 8;
                assert(sp.len2 < this->maxQerLen);
                for(k = 0; k < sp.len2; k++)
                {
                    mySeq2SoA[k * SIMD_WIDTH16 + j] = (seq2[k]==AMBIG_? AMBQ16:seq2[k]);
                }
                
                assert(quanta < this->maxQerLen); 
                for(k = sp.len2; k < quanta; k++) {
                    mySeq2SoA[k * SIMD_WIDTH16 + j] = DUMMY3;
                }
                if(maxLen2 < (quanta)) maxLen2 = quanta;
            }
            
            for(j = 0; j < SIMD_WIDTH16; j++)
            {
                SeqPair sp = pairArray[i + j];
                int quanta = (sp.len2 + 8 - 1)/8;  // based on SSE2-16 bit lane
                quanta *= 8;
                for(k = quanta; k <= maxLen2; k++)
                {
                    // mySeq2SoA[k * SIMD_WIDTH16 + j] = DUMMY2_;
                    mySeq2SoA[k * SIMD_WIDTH16 + j] = 0xFFFF;
                }
            }

#if !MAINY && !SORT_PAIRS
            if (phase == 1 && maxLen1 <= SHRT_MAX && maxLen2 <= SHRT_MAX) {
                kswv512_16<true>(mySeq1SoA, mySeq2SoA, maxLen1, maxLen2,
                                 pairArray + i, aln, i, tid, numPairs, phase);
                continue;
            }
#endif
            kswv512_16<false>(mySeq1SoA, mySeq2SoA,
                       maxLen1, maxLen2,
                       pairArray + i,
                       aln, i,
                       tid,
                       numPairs,
                       phase);
        }
    }

#if RDT
    st4 = __rdtsc();
#endif
    
#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    {
        // Sort the sequences according to increasing order of id
        #pragma omp parallel num_threads(numThreads)
        {
            int32_t tid = omp_get_thread_num();
            SeqPair *myTempArray = tempArray + tid * SORT_BLOCK_SIZE;
            
            #pragma omp for
            for(ii = 0; ii < roundNumPairs; ii+=SORT_BLOCK_SIZE)
            {
                int32_t first, last;
                first = ii;
                last  = ii + SORT_BLOCK_SIZE;
                if(last > roundNumPairs) last = roundNumPairs;
                sortPairsId(pairArray + first, first, last - first, myTempArray);
            }
        }
        _mm_free(tempArray);
    }
#endif

#if RDT
    st5 = __rdtsc();
    setupTicks = st2 - st1;
    sort1Ticks = st3 - st2;
    swTicks = st4 - st3;
    sort2Ticks = st5 - st4;
#endif
    // free mem
    return; 
}

template<bool RealLanesOnly>
int kswv::kswv512_16(int16_t seq1SoA[],
                     int16_t seq2SoA[],
                     int16_t nrow,
                     int16_t ncol,
                     SeqPair *p,
                     kswr_t *aln,
                     int po_ind,
                     uint16_t tid,
                     int32_t numPairs,
                     int phase)
{
    int m_b, n_b;
    alignas(64) int16_t minsc[SIMD_WIDTH16] = {0}, endsc[SIMD_WIDTH16] = {0};
    uint64_t *b;
    int limit = nrow;
    
    __m512i zero512 = _mm512_setzero_si512();
    __m512i one512  = _mm512_set1_epi16(1);
    __m512i minus1  = _mm512_set1_epi16(-1);

    int16_t temp[SIMD_WIDTH16] __attribute((aligned(64))) = {0};
    int16_t temp1[SIMD_WIDTH16] __attribute((aligned(64)));
    int16_t temp2[SIMD_WIDTH16] __attribute((aligned(64)));

    // query profile, we use xor operations on the strings
    // temp[0] = this->w_match;
    // temp[1] = temp[2] = temp[3] =  this->w_mismatch;
    // temp[4] = temp[5] = temp[6] = temp[7] =  this->w_mismatch;
    // temp[16] = temp[17] = temp[18] = temp[19] = this->w_ambig;
    // temp[31] =  this->w_ambig;
    // temp[12] = temp[13] = temp[14] = temp[15] =  this->w_ambig;
    // temp[10] = temp[20] = temp[30] = this->w_mismatch;
    
    temp[0] = this->w_match;    // matching
    temp[1]  = temp[2]  = temp[3]  =  this->w_mismatch;  // mis-matching    
    temp[12] = temp[13] = temp[14] = temp[15] =  this->w_ambig;
    temp[16] = temp[17] = temp[18] = temp[19] = this->w_ambig;
    temp[31] = this->w_ambig;
       
    __m512i perm512 = _mm512_load_si512(temp);
        
    m_b = n_b = 0; b = 0;

    __mmask32 minsc_msk_a = 0x0000, endsc_msk_a = 0x0000;
    const int remaining = numPairs - po_ind;
    const int lanes = RealLanesOnly && remaining < SIMD_WIDTH16 ? remaining : SIMD_WIDTH16;
    const __mmask32 initialExit = ~uint32_t{0} >> (SIMD_WIDTH16 - lanes);
    int val = 0;
    for (int i=0; i<lanes; i++) {
        int xtra = p[i].h0;
        val = (xtra & KSW_XSUBO)? xtra & 0xffff : 0x10000;
        if (val <= SHRT_MAX) {
            minsc[i] = val;
            //if (val < SHRT_MIN)
            //  minsc[i] = -1;
            minsc_msk_a |= (0x1 << i);
        }
        // msc_mask;
        val = (xtra & KSW_XSTOP)? xtra & 0xffff : 0x10000;
        if (val <= SHRT_MAX) {
            endsc[i] = val;
            //if (val < SHRT_MIN)
            //  endsc[i] = -1;
            endsc_msk_a |= (0x1 << i);
        }
    }

    __m512i minsc512 = _mm512_load_si512((__m512i*) minsc);
    __m512i endsc512 = _mm512_load_si512((__m512i*) endsc);
    
    __m512i e_del512    = _mm512_set1_epi16(this->e_del);
    __m512i oe_del512   = _mm512_set1_epi16(this->o_del + this->e_del);
    __m512i e_ins512    = _mm512_set1_epi16(this->e_ins);
    __m512i oe_ins512   = _mm512_set1_epi16(this->o_ins + this->e_ins);
    __m512i gmax512     = zero512; // exit1 = zero512;
    // __m512i te512       = zero512;  // change to -1
    __m512i te512       = _mm512_set1_epi16(-1);
    __mmask32 exit0 = initialExit;

    
    tid = 0;  // no threading here.
    int16_t *H0     = H16_0 + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *H1     = H16_1 + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *Hmax   = H16_max + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *F      = F16 + tid * SIMD_WIDTH16 * this->maxQerLen;
    int16_t *rowMax = rowMax16 + tid * SIMD_WIDTH16 * this->maxRefLen;
    
    _mm_prefetch((const char*) (F + SIMD_WIDTH16), _MM_HINT_NTA);
    _mm_prefetch((const char*) seq2SoA, _MM_HINT_NTA);
    _mm_prefetch((const char*) seq1SoA, _MM_HINT_NTA);
    _mm_prefetch((const char*) (H1 + SIMD_WIDTH16), _MM_HINT_NTA);
    _mm_prefetch((const char*) (F + SIMD_WIDTH16), _MM_HINT_NTA);

    for (int i=ncol; i >= 0; i--) {
        _mm512_store_si512((__m512*) (H0 + i * SIMD_WIDTH16), zero512);
        _mm512_store_si512((__m512*) (Hmax + i * SIMD_WIDTH16), zero512);
        _mm512_store_si512((__m512*) (F + i * SIMD_WIDTH16), zero512);
    }

    __m512i max512 = zero512, imax512, pimax512 = zero512;
    __mmask32 mask512 = 0x0000;
    __mmask32 minsc_msk = 0x0000;

    __m512i qe512 = _mm512_set1_epi16(0);
    _mm512_store_si512((__m512i *)(H0), zero512);
    _mm512_store_si512((__m512i *)(H1), zero512);
    __m512i i512 = zero512;
    
    int i;
    for (i=0; i < nrow; i++)
    {
        __m512i e11 = zero512;
        __m512i h00, h11, h10, s1;
        int j;
        
        s1 = _mm512_load_si512((__m512i *)(seq1SoA + (i + 0) * SIMD_WIDTH16));
        h10 = zero512;
        imax512 = zero512;
        __m512i iqe512 = _mm512_set1_epi16(-1);

        __m512i l512 = zero512;
        for (j=0; j<ncol; j++)
        {
            __m512i f11, s2, f21;
            h00 = _mm512_load_si512((__m512i *)(H0 + j * SIMD_WIDTH16));
            s2  = _mm512_load_si512((__m512i *)(seq2SoA + (j) * SIMD_WIDTH16));
            f11 = _mm512_load_si512((__m512i *)(F + (j+1) * SIMD_WIDTH16));
            
            MAIN_SAM_CODE16_OPT(s1, s2, h00, h11, e11, f11, f21, max512);

            _mm512_store_si512((__m512i *)(H1 + (j+1) * SIMD_WIDTH16), h11);
            _mm512_store_si512((__m512i *)(F + (j+1) * SIMD_WIDTH16), f21);
            l512 = _mm512_add_epi16(l512, one512);
            // prof[DP2][0] += 22;
            
        }   /* Inner DP loop */
        
        // Block I
        if (i > 0) {
            __mmask32 msk32 = _mm512_cmpgt_epi16_mask(imax512, pimax512);
            msk32 |= mask512;
            // msk32 &= ~minsc_msk;
            pimax512 = _mm512_mask_blend_epi16(msk32, pimax512, minus1);            
            pimax512 = _mm512_mask_blend_epi16(minsc_msk, minus1, pimax512);
            //pimax512 = _mm512_mask_mov_epi16(minus1, minsc_msk, pimax512);

            // new
            // pimax512 = _mm512_mask_blend_epi16(exit0, zero512, pimax512);
            pimax512 = _mm512_mask_blend_epi16(exit0, minus1, pimax512);
            
            _mm512_store_si512((__m512i *) (rowMax + (i-1)*SIMD_WIDTH16), pimax512);
            mask512 = ~msk32;
        }
        pimax512 = imax512;
        minsc_msk = _mm512_cmpge_epi16_mask(imax512, minsc512);
        minsc_msk &= minsc_msk_a;
        
        // Block II: gmax, te
        __mmask32 cmp0 = _mm512_cmpgt_epi16_mask(imax512, gmax512);
        cmp0 &= exit0;
        // gmax512 = _mm512_max_epi16(gmax512, imax512);
        gmax512 = _mm512_mask_blend_epi16(cmp0, gmax512, imax512);
        // te512 = _mm512_mask_mov_epi16(te512, cmp0, i512);
        te512 = _mm512_mask_blend_epi16(cmp0, te512,  i512);
        qe512 = _mm512_mask_blend_epi16(cmp0, qe512,  iqe512);
        
        cmp0 = _mm512_cmpge_epi16_mask(gmax512, endsc512);
        cmp0 &= endsc_msk_a;
        
        exit0 = (~cmp0) & exit0;
        if (exit0 == 0) {
            limit = i++;
            break;
        }
        
        int16_t *S = H1; H1 = H0; H0 = S;
        i512 = _mm512_add_epi16(i512, one512);
    } // for nrow
    
    pimax512 = _mm512_mask_blend_epi16(mask512, pimax512, minus1);
    pimax512 = _mm512_mask_blend_epi16(minsc_msk, minus1, pimax512);
    pimax512 = _mm512_mask_blend_epi16(exit0, minus1, pimax512);
    _mm512_store_si512((__m512i *) (rowMax + (i-1) * SIMD_WIDTH16), pimax512);
    // __m512i max512_ = max512;

    /******************* DP loop over *****************************/
    /*************** Partial output setting ***************/
    int16_t score[SIMD_WIDTH16] __attribute((aligned(64)));
    int16_t te[SIMD_WIDTH16] __attribute((aligned(64)));
    int16_t qe[SIMD_WIDTH16] __attribute((aligned(64)));
    int16_t low[SIMD_WIDTH16] __attribute((aligned(64)));
    int16_t high[SIMD_WIDTH16] __attribute((aligned(64)));  
    _mm512_store_si512((__m512i *) score, gmax512); 
    _mm512_store_si512((__m512i *) te, te512);
    _mm512_store_si512((__m512i *) qe, qe512);

    for (int l=0; l<SIMD_WIDTH16 && (po_ind + l) < numPairs; l++) {
        int ind = po_ind + l;
#if !MAINY
        ind = p[l].regid;    // index of corr. aln
        if (RealLanesOnly || phase) {
            if (aln[ind].score == score[l]) {
                aln[ind].tb = aln[ind].te - te[l];
                aln[ind].qb = aln[ind].qe - qe[l];
            }
        } else {
            aln[ind].score = score[l];
            aln[ind].te = te[l];
            aln[ind].qe = qe[l];
        }
#else
        aln[ind].score = score[l];
        aln[ind].te = te[l];
        aln[ind].qe = qe[l];
#endif
    }
    
#if !MAINY
    if (RealLanesOnly || phase) return 1;
#endif

    /*************** Score2 and te2 *******************/
    int qmax = this->g_qmax;    
    int maxl = 0 , minh = nrow;
    for (int i=0; i<SIMD_WIDTH16; i++)
    {
        int val = (score[i] + qmax - 1) / qmax;
        low[i] = te[i] - val;
        high[i] = te[i] + val;
        maxl = maxl < low[i] ? low[i] : maxl;
        minh = minh > high[i] ? high[i] : minh;
    }
    max512 = _mm512_set1_epi16(-1);
    te512 = _mm512_set1_epi16(-1);
    __m512i low512 = _mm512_load_si512((__m512i*) low);
    __m512i high512 = _mm512_load_si512((__m512i*) high);

    __m512i rmax512;
    for (int i=0; i< maxl; i++)
    {
        __m512i i512 = _mm512_set1_epi16(i);
        rmax512 = _mm512_load_si512((__m512i*) (rowMax + i*SIMD_WIDTH16));
        __mmask32 mask1 = _mm512_cmpgt_epi16_mask(low512, i512);
        __mmask32 mask2 = _mm512_cmpgt_epi16_mask(rmax512, max512);
        mask2 &= mask1;
        max512 = _mm512_mask_blend_epi16(mask2, max512, rmax512);
        te512 = _mm512_mask_blend_epi16(mask2, te512, i512);
    }   

    // New, due to latest bug
    int16_t rlen[SIMD_WIDTH16] __attribute((aligned(64)));
    for (int i=0; i<SIMD_WIDTH16; i++) rlen[i] = p[i].len1;
    __m512i rlen512 = _mm512_load_si512(rlen);


    // see kswv512_u8: high may wrap (int16_t); never scan negative rows
    int hstart = minh + 1 < 0? 0 : minh + 1;
    for (int i=hstart; i<limit; i++)
    {
        __m512i i512 = _mm512_set1_epi16(i);
        rmax512 = _mm512_load_si512((__m512i*) (rowMax + i*SIMD_WIDTH16));
        __mmask32 mask1 = _mm512_cmpgt_epi16_mask(i512, high512);
        __mmask32 mask2 = _mm512_cmpgt_epi16_mask(rmax512, max512);
        mask2 &= mask1;
        // new, due to latest bug
        __mmask32 mask1_ = _mm512_cmpgt_epi16_mask(rlen512, i512);
        mask2 &= mask1_;
        max512 = _mm512_mask_blend_epi16(mask2, max512, rmax512);
        te512 = _mm512_mask_blend_epi16(mask2, te512, i512);    
    }

    // _mm512_store_si512((__m512i *) temp, max512_);
    _mm512_store_si512((__m512i *) temp1, max512);
    _mm512_store_si512((__m512i *) temp2, te512);

    for (int i=0; i<SIMD_WIDTH16 && (po_ind + i) < numPairs; i++) {    
        int ind = po_ind + i;
#if !MAINY
        ind = p[i].regid;    // index of corr. aln
#endif      
        aln[ind].score2 = temp1[i];
        aln[ind].te2 = temp2[i];
        
#if MAXI
        fprintf(stderr, "score: %d, te: %d, qe: %d, score2: %d, te2: %d\n",
                aln[ind].score, aln[ind].te, aln[ind].qe, temp1[i], temp2[i]);
#endif
    }
    return 1;
}

#endif // AVX512BW



/**************************************Scalar code***************************************/
/* This is the original SW code from bwa-mem. We are keeping both, 8-bit and 16-bit 
   implementations, here for benchmarking purpose. 
   The interface call to the code is very simple and similar to the one we used above.
   By default the code is disabled.
 */

#if ORIGINAL_SW_SAM
void kswv::bwa_fill_scmat(int8_t mat[25]) {
    int a = this->w_match;
    int b = this->w_mismatch;
    int ambig = this->w_ambig;
    
    int i, j, k;
    for (i = k = 0; i < 4; ++i) {
        for (j = 0; j < 4; ++j)
            mat[k++] = i == j? a : b;
        mat[k++] = ambig; // ambiguous base
    }
    for (j = 0; j < 5; ++j) mat[k++] = ambig;
}

/**
 * Initialize the query data structure
 *
 * @param size   Number of bytes used to store a score; valid valures are 1 or 2
 * @param qlen   Length of the query sequence
 * @param query  Query sequence
 * @param m      Size of the alphabet
 * @param mat    Scoring matrix in a one-dimension array
 *
 * @return       Query data structure
 */
kswq_t* kswv::ksw_qinit(int size, int qlen, uint8_t *query, int m, const int8_t *mat)
{
    kswq_t *q;
    int slen, a, tmp, p;

    size = size > 1? 2 : 1;
    p = 8 * (3 - size); // # values per __m128i
    slen = (qlen + p - 1) / p; // segmented length
    q = (kswq_t*)malloc(sizeof(kswq_t) + 256 + 16 * slen * (m + 4)); // a single block of memory
    q->qp = (__m128i*)(((size_t)q + sizeof(kswq_t) + 15) >> 4 << 4); // align memory
    q->H0 = q->qp + slen * m;
    q->H1 = q->H0 + slen;
    q->E  = q->H1 + slen;
    q->Hmax = q->E + slen;
    q->slen = slen; q->qlen = qlen; q->size = size;
    // compute shift
    tmp = m * m;
    for (a = 0, q->shift = 127, q->mdiff = 0; a < tmp; ++a) { // find the minimum and maximum score
        if (mat[a] < (int8_t)q->shift) q->shift = mat[a];
        if (mat[a] > (int8_t)q->mdiff) q->mdiff = mat[a];
    }
    
    q->max = q->mdiff;
    q->shift = 256 - q->shift; // NB: q->shift is uint8_t
    q->mdiff += q->shift; // this is the difference between the min and max scores

    // An example: p=8, qlen=19, slen=3 and segmentation:
    //  {{0,3,6,9,12,15,18,-1},{1,4,7,10,13,16,-1,-1},{2,5,8,11,14,17,-1,-1}}
    if (size == 1) {
        int8_t *t = (int8_t*)q->qp;
        for (a = 0; a < m; ++a) {
            int i, k, nlen = slen * p;
            const int8_t *ma = mat + a * m;
            for (i = 0; i < slen; ++i)
                for (k = i; k < nlen; k += slen) // p iterations
                    *t++ = (k >= qlen? 0 : ma[query[k]]) + q->shift;
        }
    } else {
        int16_t *t = (int16_t*)q->qp;
        for (a = 0; a < m; ++a) {
            int i, k, nlen = slen * p;
            const int8_t *ma = mat + a * m;
            for (i = 0; i < slen; ++i)
                for (k = i; k < nlen; k += slen) // p iterations
                    *t++ = (k >= qlen? 0 : ma[query[k]]);
        }
    }
    return q;
}

kswr_t kswv::kswvScalar_u8(kswq_t *q, int tlen, const uint8_t *target,
                          int _o_del, int _e_del, int _o_ins, int _e_ins,
                          int xtra) // the first gap costs -(_o+_e)
{
    int slen, i, m_b, n_b, te = -1, gmax = 0, minsc, endsc;
    uint64_t *b;
    __m128i zero, oe_del, e_del, oe_ins, e_ins, shift, *H0, *H1, *E, *Hmax;
    kswr_t r;

#define __max_16(ret, xx) do { \
        (xx) = _mm_max_epu8((xx), _mm_srli_si128((xx), 8)); \
        (xx) = _mm_max_epu8((xx), _mm_srli_si128((xx), 4)); \
        (xx) = _mm_max_epu8((xx), _mm_srli_si128((xx), 2)); \
        (xx) = _mm_max_epu8((xx), _mm_srli_si128((xx), 1)); \
        (ret) = _mm_extract_epi16((xx), 0) & 0x00ff;        \
    } while (0)
    
    // initialization
    r = g_defr;
    minsc = (xtra & KSW_XSUBO)? xtra & 0xffff : 0x10000;
    endsc = (xtra & KSW_XSTOP)? xtra & 0xffff : 0x10000;
    m_b = n_b = 0; b = 0;   zero = _mm_set1_epi32(0);
    oe_del = _mm_set1_epi8(_o_del + _e_del);
    e_del = _mm_set1_epi8(_e_del);
    oe_ins = _mm_set1_epi8(_o_ins + _e_ins);
    e_ins = _mm_set1_epi8(_e_ins);
    shift = _mm_set1_epi8(q->shift);
    H0 = q->H0; H1 = q->H1; E = q->E; Hmax = q->Hmax;
    slen = q->slen;
    for (i = 0; i < slen; ++i) {
        _mm_store_si128(E + i, zero);
        _mm_store_si128(H0 + i, zero);
        _mm_store_si128(Hmax + i, zero);
    }
    // the core loop
    for (i = 0; i < tlen; ++i) {
        int j, k, cmp, imax;
        __m128i e, h, t, f = zero, max = zero, *S = q->qp + target[i] * slen; // s is the 1st score vector
        h = _mm_load_si128(H0 + slen - 1); // h={2,5,8,11,14,17,-1,-1} in the above example
        h = _mm_slli_si128(h, 1); // h=H(i-1,-1); << instead of >> because x64 is little-endian
        for (j = 0; LIKELY(j < slen); ++j) {
            /* SW cells are computed in the following order:
             *   H(i,j)   = max{H(i-1,j-1)+S(i,j), E(i,j), F(i,j)}
             *   E(i+1,j) = max{H(i,j)-q, E(i,j)-r}
             *   F(i,j+1) = max{H(i,j)-q, F(i,j)-r}
             */
            // compute H'(i,j); note that at the beginning, h=H'(i-1,j-1)
            h = _mm_adds_epu8(h, _mm_load_si128(S + j));
            h = _mm_subs_epu8(h, shift); // h=H'(i-1,j-1)+S(i,j)
            e = _mm_load_si128(E + j); // e=E'(i,j)
            h = _mm_max_epu8(h, e);
            h = _mm_max_epu8(h, f); // h=H'(i,j)
            max = _mm_max_epu8(max, h); // set max
            _mm_store_si128(H1 + j, h); // save to H'(i,j)
            // now compute E'(i+1,j)
            e = _mm_subs_epu8(e, e_del); // e=E'(i,j) - e_del
            t = _mm_subs_epu8(h, oe_del); // h=H'(i,j) - o_del - e_del
            e = _mm_max_epu8(e, t); // e=E'(i+1,j)
            _mm_store_si128(E + j, e); // save to E'(i+1,j)
            // now compute F'(i,j+1)
            f = _mm_subs_epu8(f, e_ins);
            t = _mm_subs_epu8(h, oe_ins); // h=H'(i,j) - o_ins - e_ins
            f = _mm_max_epu8(f, t);
            // get H'(i-1,j) and prepare for the next j
            h = _mm_load_si128(H0 + j); // h=H'(i-1,j)
        }
        // NB: we do not need to set E(i,j) as we disallow adjecent insertion and then deletion
        for (k = 0; LIKELY(k < 16); ++k) { // this block mimics SWPS3; NB: H(i,j) updated in the lazy-F loop cannot exceed max
            f = _mm_slli_si128(f, 1);
            for (j = 0; LIKELY(j < slen); ++j) {
                h = _mm_load_si128(H1 + j);
                h = _mm_max_epu8(h, f); // h=H'(i,j)
                _mm_store_si128(H1 + j, h);
                h = _mm_subs_epu8(h, oe_ins);
                f = _mm_subs_epu8(f, e_ins);
                cmp = _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_subs_epu8(f, h), zero));
                if (UNLIKELY(cmp == 0xffff)) goto end_loop16;
            }
        }
end_loop16:
        //int k;for (k=0;k<16;++k)printf("%d ", ((uint8_t*)&max)[k]);printf("\n");
        __max_16(imax, max); // imax is the maximum number in max
        if (imax >= minsc) { // write the b array; this condition adds branching unfornately
            if (n_b == 0 || (int32_t)b[n_b-1] + 1 != i) { // then append
                if (n_b == m_b) {
                    m_b = m_b? m_b<<1 : 8;
                    b = (uint64_t*) realloc (b, 8 * m_b);
                }
                b[n_b++] = (uint64_t)imax<<32 | i;
            } else if ((int)(b[n_b-1]>>32) < imax) b[n_b-1] = (uint64_t)imax<<32 | i; // modify the last
        }
        if (imax > gmax) {
            gmax = imax; te = i; // te is the end position on the target
            for (j = 0; LIKELY(j < slen); ++j) // keep the H1 vector
                _mm_store_si128(Hmax + j, _mm_load_si128(H1 + j));
            if (gmax + q->shift >= 255 || gmax >= endsc) break;
        }
        S = H1; H1 = H0; H0 = S; // swap H0 and H1
    }
    r.score = gmax + q->shift < 255? gmax : 255;
    r.te = te;
    if (r.score != 255) { // get a->qe, the end of query match; find the 2nd best score
        int max = -1, tmp, low, high, qlen = slen * 16;
        uint8_t *t = (uint8_t*) Hmax;
        for (i = 0; i < qlen; ++i, ++t)
            if ((int)*t > max) max = *t, r.qe = i / 16 + i % 16 * slen;
            else if ((int)*t == max && (tmp = i / 16 + i % 16 * slen) < r.qe) r.qe = tmp; 
        if (b) {
            assert(q->max != 0);
            i = (r.score + q->max - 1) / q->max;
            low = te - i; high = te + i;
            for (i = 0; i < n_b; ++i) {
                int e = (int32_t)b[i];
                if ((e < low || e > high) && (int)(b[i]>>32) > r.score2)
                    r.score2 = b[i]>>32, r.te2 = e;
            }
        }
    }
    
#if MAXI
    fprintf(stderr, "score: %d, te: %d, qe: %d, score2: %d, te2: %d\n",
            r.score, r.te, r.qe, r.score2, r.te2);
#endif
    
    free(b);
    return r;
}

kswr_t kswv::kswvScalar_i16(kswq_t *q, int tlen, const uint8_t *target,
                            int _o_del, int _e_del, int _o_ins, int _e_ins,
                            int xtra) // the first gap costs -(_o+_e)
{
    int slen, i, m_b, n_b, te = -1, gmax = 0, minsc, endsc;
    uint64_t *b;
    __m128i zero, oe_del, e_del, oe_ins, e_ins, *H0, *H1, *E, *Hmax;
    kswr_t r;
#define SIMD16 8

#define __max_8(ret, xx) do { \
        (xx) = _mm_max_epi16((xx), _mm_srli_si128((xx), 8)); \
        (xx) = _mm_max_epi16((xx), _mm_srli_si128((xx), 4)); \
        (xx) = _mm_max_epi16((xx), _mm_srli_si128((xx), 2)); \
        (ret) = _mm_extract_epi16((xx), 0); \
    } while (0)

    // initialization
    r = g_defr;
    minsc = (xtra&KSW_XSUBO)? xtra&0xffff : 0x10000;
    endsc = (xtra&KSW_XSTOP)? xtra&0xffff : 0x10000;
    m_b = n_b = 0; b = 0;
    zero = _mm_set1_epi32(0);
    oe_del = _mm_set1_epi16(_o_del + _e_del);
    e_del = _mm_set1_epi16(_e_del);
    oe_ins = _mm_set1_epi16(_o_ins + _e_ins);
    e_ins = _mm_set1_epi16(_e_ins);
    H0 = q->H0; H1 = q->H1; E = q->E; Hmax = q->Hmax;
    slen = q->slen;
    for (i = 0; i < slen; ++i) {
        _mm_store_si128(E + i, zero);
        _mm_store_si128(H0 + i, zero);
        _mm_store_si128(Hmax + i, zero);
    }
    // the core loop
    for (i = 0; i < tlen; ++i) {
        int j, k, imax;
        __m128i e, t, h, f = zero, max = zero, *S = q->qp + target[i] * slen; // s is the 1st score vector
        h = _mm_load_si128(H0 + slen - 1); // h={2,5,8,11,14,17,-1,-1} in the above example
        h = _mm_slli_si128(h, 2);
        for (j = 0; LIKELY(j < slen); ++j) {

            h = _mm_adds_epi16(h, *S++);
            e = _mm_load_si128(E + j);
            h = _mm_max_epi16(h, e);
            h = _mm_max_epi16(h, f);
            max = _mm_max_epi16(max, h);
            _mm_store_si128(H1 + j, h);
            e = _mm_subs_epu16(e, e_del);
            t = _mm_subs_epu16(h, oe_del);
            e = _mm_max_epi16(e, t);
            _mm_store_si128(E + j, e);
            f = _mm_subs_epu16(f, e_ins);
            t = _mm_subs_epu16(h, oe_ins);
            f = _mm_max_epi16(f, t);
            h = _mm_load_si128(H0 + j);
        }
        
        for (k = 0; LIKELY(k < 16); ++k) {
            f = _mm_slli_si128(f, 2);
            for (j = 0; LIKELY(j < slen); ++j) {
                h = _mm_load_si128(H1 + j);
                h = _mm_max_epi16(h, f);
                _mm_store_si128(H1 + j, h);
                h = _mm_subs_epu16(h, oe_ins);
                f = _mm_subs_epu16(f, e_ins);
                if(UNLIKELY(!_mm_movemask_epi8(_mm_cmpgt_epi16(f, h)))) goto end_loop8;
            }
        }
        
end_loop8:
        __max_8(imax, max);
        if (imax >= minsc) {
            if (n_b == 0 || (int32_t)b[n_b-1] + 1 != i) {
                if (n_b == m_b) {
                    m_b = m_b? m_b<<1 : 8;
                    b = (uint64_t*)realloc(b, 8 * m_b);
                }
                b[n_b++] = (uint64_t)imax<<32 | i;
            } else if ((int)(b[n_b-1]>>32) < imax) b[n_b-1] = (uint64_t)imax<<32 | i; // modify the last
        }
        if (imax > gmax) {
            gmax = imax; te = i;
            for (j = 0; LIKELY(j < slen); ++j)
                _mm_store_si128(Hmax + j, _mm_load_si128(H1 + j));
            if (gmax >= endsc) break;
        }
        S = H1; H1 = H0; H0 = S;
    }
    
    r.score = gmax; r.te = te;
    {
        int max = -1, tmp, low, high, qlen = slen * 8;
        uint16_t *t = (uint16_t*)Hmax;
        for (i = 0, r.qe = -1; i < qlen; ++i, ++t)
            if ((int)*t > max) max = *t, r.qe = i / 8 + i % 8 * slen;
            else if ((int)*t == max && (tmp = i / 8 + i % 8 * slen) < r.qe) r.qe = tmp; 
        if (b) {
            assert(q->max != 0);
            i = (r.score + q->max - 1) / q->max;
            low = te - i; high = te + i;
            for (i = 0; i < n_b; ++i) {
                int e = (int32_t)b[i];
                if ((e < low || e > high) && (int)(b[i]>>32) > r.score2)
                    r.score2 = b[i]>>32, r.te2 = e;
            }
        }
    }

    free(b);
    return r;
}

// -------------------------------------------------------------
// kswc scalar, wrapper function, the interface.
//-------------------------------------------------------------
void kswv::kswvScalarWrapper(SeqPair *seqPairArray,
                             uint8_t *seqBufRef,
                             uint8_t *seqBufQer,
                             kswr_t* aln,
                             int numPairs,
                             int nthreads,
                             bool sw, int tid) {
    
    int8_t mat[25];
    bwa_fill_scmat(mat);

    int st = 0, ed = numPairs;    
    for (int i = st; i < ed; i++)
    {
        SeqPair *p = seqPairArray + i;
        kswr_t *myaln = aln + p->regid;
            
        uint8_t *target = seqBufRef + p->idr;
        uint8_t *query = seqBufQer + p->idq;

        int tlen = p->len1;
        int qlen = p->len2;
        int xtra = p->h0;

        kswq_t *q;
        kswr_t ks;
            
        int vw = (xtra & KSW_XBYTE)? 1 : 2;
        if (sw == 0) {
            assert(vw == 1);
            q = ksw_qinit((xtra & KSW_XBYTE)? 1 : 2, qlen, query, this->m, mat);
            ks = kswvScalar_u8(q, tlen, target,
                               o_del, e_del,
                               o_ins, e_ins,
                               xtra, tid, i);
            free(q);
        } else {
            assert(vw == 2);
            q = ksw_qinit(2, qlen, query, this->m, mat);
            ks = kswvScalar_i16(q, tlen, target,
                                o_del, e_del,
                                o_ins, e_ins,
                                xtra);
            free(q);
        }

        myaln->score = ks.score;
        myaln->tb = ks.tb;
        myaln->te = ks.te;
        myaln->qb = ks.qb;
        myaln->qe = ks.qe;
        myaln->score2 = ks.score2;
        myaln->te2 = ks.te2;
    }

}
#endif

/************************** standalone benchmark code *************************************/
/** This is a standalone code for the benchmarking purpose 
    By default it is disabled.
**/

#if MAINY
#define DEFAULT_MATCH 1
#define DEFAULT_MISMATCH -4
#define DEFAULT_OPEN 6
#define DEFAULT_EXTEND 1
#define DEFAULT_AMBIG -1

// #define MAX_NUM_PAIRS 1000
// #define MATRIX_MIN_CUTOFF -100000000
// #define LOW_INIT_VALUE (INT32_MIN/2)
// #define AMBIG 52

int spot = 42419;
double freq = 2.3*1e9;
int32_t w_match, w_mismatch, w_open, w_extend, w_ambig;
uint64_t SW_cells;
char *pairFileName;
FILE *pairFile;
int8_t h0 = 0;
double clock_freq;
//uint64_t prof[10][112], data, SW_cells2;


void parseCmdLine(int argc, char *argv[])
{
    int i;
    w_match = DEFAULT_MATCH;
    w_mismatch = DEFAULT_MISMATCH;
    w_open = DEFAULT_OPEN;
    w_extend = DEFAULT_EXTEND;
    w_ambig = DEFAULT_AMBIG;
    
    int pairFlag = 0;
    for(i = 1; i < argc; i+=2)
    {
        if(strcmp(argv[i], "-match") == 0)
        {
            w_match = atoi(argv[i + 1]);
        }
        if(strcmp(argv[i], "-mismatch") == 0) //penalty, +ve number
        {
            w_mismatch = atoi(argv[i + 1]);
        }
        if(strcmp(argv[i], "-ambig") == 0)
        {
            w_ambig = atoi(argv[i + 1]);
        }

        if(strcmp(argv[i], "-gapo") == 0)
        {
            w_open = atoi(argv[i + 1]);
        }
        if(strcmp(argv[i], "-gape") == 0)
        {
            w_extend = atoi(argv[i + 1]);
        }
        if(strcmp(argv[i], "-pairs") == 0)
        {
            pairFileName = argv[i + 1];
            pairFlag = 1;
        }
        if(strcmp(argv[i], "-h0") == 0)
        {
            h0 = atoi(argv[i + 1]);
        }
    }
    if(pairFlag == 0)
    {
        printf("ERROR! pairFileName not specified.\n");
        exit(EXIT_FAILURE);
    }
}

int loadPairs(SeqPair *seqPairArray, uint8_t *seqBufRef, uint8_t* seqBufQer, FILE *pairFile)
{
    static int32_t cnt = 0;
    int32_t numPairs = 0;
    while(numPairs < MAX_NUM_PAIRS_ALLOC)
    {
        int32_t xtra = 0;
        char temp[10];
        fgets(temp, 10, pairFile);
        sscanf(temp, "%x", &xtra);
        //printf("xtra: %d, %x, %s\n", xtra, xtra, temp);

        //if(!fgets((char *)(seqBuf + numPairs * 2 * MAX_SEQ_LEN), MAX_SEQ_LEN, pairFile))
        if(!fgets((char *)(seqBufRef + numPairs * this->maxRefLen), this->maxRefLen, pairFile))
        {
            break;
        }
        //if(!fgets((char *)(seqBuf + (numPairs * 2 + 1) * MAX_SEQ_LEN), MAX_SEQ_LEN, pairFile))
        if(!fgets((char *)(seqBufQer + numPairs * this->maxQerLen), this->maxQerLen, pairFile)) 
        {
            printf("ERROR! Odd number of sequences in %s\n", pairFileName);
            break;
        }

        SeqPair sp;
        sp.id = numPairs;
        // sp.seq1 = seqBuf + numPairs * 2 * MAX_SEQ_LEN;
        // sp.seq2 = seqBuf + (numPairs * 2 + 1) * MAX_SEQ_LEN;
        sp.len1 = strnlen((char *)(seqBufRef + numPairs * this->maxRefLen), this->maxRefLen) - 1;
        sp.len2 = strnlen((char *)(seqBufQer + numPairs * this->maxQerLen), this->maxQerLen) - 1;
        sp.h0 = xtra;
        // sp.score = 0;

        //uint8_t *seq1 = seqBuf + numPairs * 2 * MAX_SEQ_LEN;
        //uint8_t *seq2 = seqBuf + (numPairs * 2 + 1) * MAX_SEQ_LEN;
        uint8_t *seq1 = seqBufRef + numPairs * this->maxRefLen;
        uint8_t *seq2 = seqBufQer + numPairs * this->maxQerLen;

        for (int l=0; l<sp.len1; l++)
            seq1[l] -= 48;
        for (int l=0; l<sp.len2; l++)
            seq2[l] -= 48;

        seqPairArray[numPairs] = sp;
        numPairs++;
        // SW_cells += (sp.len1 * sp.len2);
    }
    // fclose(pairFile);
    return numPairs;
}

// profiling stats
uint64_t find_stats(uint64_t *val, int nt, double &min, double &max, double &avg)
{
    min = 1e10;
    max = 0;
    avg = 0;
    for (int i=0; i<nt; i++) {
        avg += val[i];
        if (max < val[i]) max = val[i];
        if (min > val[i]) min = val[i];     
    }
    avg /= nt;
}

int main(int argc, char *argv[])
{

#ifdef VTUNE_ANALYSIS
    printf("Vtune analysis enabled....\n");
    __itt_pause();
#endif
    FILE *fsam = fopen("fsam.txt", "w");    
    kswv *mate;

    parseCmdLine(argc, argv);

    SeqPair *seqPairArray = (SeqPair *)_mm_malloc((MAX_NUM_PAIRS + SIMD_WIDTH8) * sizeof(SeqPair), 64);
    uint8_t *seqBufRef = NULL, *seqBufQer = NULL;
    seqBufRef = (uint8_t *)_mm_malloc((this->maxRefLen * MAX_NUM_PAIRS + MAX_LINE_LEN)
                                      * sizeof(int8_t), 64);
    seqBufQer = (uint8_t *)_mm_malloc((this->maxQerLen * MAX_NUM_PAIRS + MAX_LINE_LEN)
                                      * sizeof(int8_t), 64);

    kswr_t *aln = NULL;
    aln = (kswr_t *) _mm_malloc ((MAX_NUM_PAIRS + SIMD_WIDTH8) * sizeof(kswr_t), 64);
    
    if (seqBufRef == NULL || seqBufQer == NULL || aln == NULL)
    {
        printf("Memory not allocated\nExiting...\n");
        exit(EXIT_FAILURE);
    } else {
        printf("Memory allocated: %0.2lf MB\n",
               ((int64_t)(this->maxRefLen + this->maxQerLen ) * MAX_NUM_PAIRS + MAX_LINE_LEN)/1e6);
    }
    uint64_t tim = __rdtsc(), readTim = 0;
    
    int32_t numThreads = 1;
#pragma omp parallel
    {
        int32_t tid = omp_get_thread_num();
        int32_t nt = omp_get_num_threads();
        if(tid == (nt - 1))
        {
            numThreads = nt;
        }
    }
    numThreads =1 ;
    //printf("Done reading input file!!, numPairs: %d, nt: %d\n",
    //     numPairs, numThreads);

#if SORT_PAIRS     // disbaled in bwa-mem2 (only used in separate benchmark sw code)
    printf("\tSorting is enabled !!\n");
#endif

#if MAXI
    printf("\tResults printing (on console) is enabled.....\n");
#endif

    tim = __rdtsc();
    sleep(1);
    freq = __rdtsc() - tim;

    int numPairs = 0, totNumPairs = 0;
    FILE *pairFile = fopen(pairFileName, "r");
    if(pairFile == NULL)
    {
        fprintf(stderr, "Could not open file: %s\n", pairFileName);
        exit(EXIT_FAILURE);
    }

    // BandedPairWiseSW *pwsw = new BandedPairWiseSW(w_match, w_mismatch, w_open,
    //                                            w_extend, w_ambig, end_bonus);
    kswv *pwsw = new kswv(w_open, w_extend, w_open, w_extend, w_match, w_mismatch, numThreads);
    

    int64_t myTicks = 0;
    printf("Processor freq: %0.2lf MHz\n", freq/1e6);
    printf("Executing int8 code....\n");
#if VEC
    printf("Executing AVX512 vectorized code!!\n");
    
    while (1) {
        uint64_t tim = __rdtsc();

        //printf("Loading current batch of pairs..\n");
        numPairs = loadPairs(seqPairArray, seqBufRef, seqBufQer, pairFile);
        totNumPairs += numPairs;
#if STAT
        printf("Loading done, numPairs: %d\n", numPairs);      
        if (totNumPairs > spot) spot -= totNumPairs - numPairs;
        else continue;
#endif
        readTim += __rdtsc() - tim;
        if (numPairs == 0) break;

        tim = __rdtsc();
        int phase = 0;
        pwsw->getScores8(seqPairArray, seqBufRef, seqBufQer, aln, numPairs, numThreads, phase);
        // pwsw->getScores16(seqPairArray, seqBufRef, seqBufQer, aln, numPairs, numThreads, phase);
        myTicks += __rdtsc() - tim;

#if STAT
        for (int l=0; l<10; l++)
        {
            // SeqPair r = seqPairArray[l];
            kswr_t r = aln[l];
            fprintf(stderr, "%d %d %d %d %d %d %d\n", r.score, r.tb, r.te, r.qb, r.qe, r.score2, r.te2);
        }       
        break;
#endif
        
#if MAXI
        // printf("Execution complete!!, writing output!\n");
        //for (int l=0; l<numPairs; l++)
        //{
        //  // SeqPair r = seqPairArray[l];
        //  kswr_t r = aln[l];
        //  fprintf(stderr, "%d %d %d %d %d %d %d\n", r.score, r.tb, r.te, r.qb, r.qe, r.score2, r.te2);
        //}
        // printf("Vector code: Writing output completed!!!\n\n");
        // printf("Vector code -- Wrote output to the file\n");
#endif
    }
    
    // int64_t myTicks = 0;//pwsw->getTicks();
    printf("Read time  = %0.2lf\n", readTim/freq);
    printf("Overall SW cycles = %ld, %0.2lf\n", myTicks, myTicks*1.0/freq);
    printf("SW cells(T)  = %ld\n", SW_cells);
    printf("SW cells(||)  = %ld\n", SW_cells2);
    printf("SW GCUPS  = %lf\n", SW_cells * freq / myTicks);
    
    {
        printf("More stats:\n");
        // double freq = 2.3*1e9;
        double min, max, avg;
        find_stats(prof[1], numThreads, min, max, avg);
        printf("Time in pre-processing: %0.2lf (%0.2lf, %0.2lf)\n",
               avg*1.0/freq, min*1.0/freq, max*1.0/freq);
        find_stats(prof[0], numThreads, min, max, avg);
        printf("Time spent in smithWaterman(): %0.2lf (%0.2lf, %0.2lf)\n",
               avg*1.0/freq, min*1.0/freq, max*1.0/freq);
        printf("\nTotal cells computed: %ld, %0.2lf\n",
               prof[2][0], prof[2][0]*1.0/(totNumPairs));
        printf("\tTotal useful cells computed: %ld, %0.2lf\n",
               prof[3][0], prof[3][0]*1.0/(totNumPairs));
        // printf("Total bp read from memory: %ld\n", data);
        printf("Computations after exit: %ld\n", prof[4][0]);
        printf("Cumulative seq1/2 len: %ld, %ld\n", prof[4][1], prof[4][2]);
    
#if 1
        printf("\nDebugging info:\n");
        printf("Time taken for DP loop: %0.2lf\n", prof[DP][0]*1.0/freq);
        printf("Time taken for DP loop upper part: %0.2lf\n", prof[DP3][0]*1.0/freq);   
        printf("Time taken for DP inner loop: %0.2lf\n", prof[DP1][0]*1.0/freq);
        printf("Time taken for DP loop lower part: %ld\n", prof[DP2][0]);
#endif
    }

    
#else
    printf("Executing scalar code!!\n");
    while (1) {
        uint64_t tim = __rdtsc();
        numPairs = loadPairs(seqPairArray, seqBufRef, seqBufQer, pairFile);
        totNumPairs += numPairs;
#if STAT
        printf("Loading done, numPairs: %d\n", numPairs);
        if (totNumPairs > spot) spot -= totNumPairs - numPairs;
        else continue;
#endif
        readTim += __rdtsc() - tim;
        if (numPairs == 0) break;

        tim = __rdtsc();
        pwsw->kswvScalarWrapper(seqPairArray,
                               seqBufRef,
                               seqBufQer,
                               aln,
                               numPairs,
                               numThreads);
        myTicks += __rdtsc() - tim;
#if STAT
        for (int l=0; l<10; l++)
        {
            // SeqPair r = seqPairArray[l];
            kswr_t r = aln[l];
            fprintf(stderr, "%d %d %d %d %d %d %d\n", r.score, r.tb, r.te, r.qb, r.qe, r.score2, r.te2);
        }       
        break;
#endif
        
    } // while
    
    printf("Read time  = %0.2lf\n", readTim/freq);
    printf("Overall SW cycles = %ld, %0.2lf\n", myTicks, myTicks*1.0/freq);
    printf("Time taken for DP loop lower part: %ld \n", prof[DP2][0]);

#if 1
        printf("\nDebugging info:\n");
        printf("Time taken for DP loop: %0.2lf\n", prof[DP][0]*1.0/freq);
        printf("Time taken for DP loop upper part: %0.2lf\n", prof[DP3][0]*1.0/freq);   
        printf("Time taken for DP inner loop: %0.2lf\n", prof[DP1][0]*1.0/freq);
        printf("Time taken for DP loop lower part: %ld\n", prof[DP2][0]);
#endif

#endif


#ifdef VTUNE_ANALYSIS
    printf("Vtune analysis enabled....\n");
#endif
        
    // free memory
    _mm_free(seqPairArray);
    _mm_free(seqBufRef);
    _mm_free(seqBufQer);
    _mm_free(aln);
    
    fclose(pairFile);
    fclose(fsam);
    return 1;
}
#endif  // MAINY
