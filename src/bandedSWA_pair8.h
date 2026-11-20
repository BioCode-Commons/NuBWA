#pragma once

// Two adjacent AVX-512BW 16-bit groups with independent band state.
// Include from bandedSWA.cpp only in the ordinary AVX-512BW wrapper.
#include <algorithm>
#include <cstring>
#ifdef BWAOPT_BSW_FRESH_FUSION_DIAGNOSTIC
#include <cstdio>
#endif
#ifdef BWAOPT_BSW_PAIR8_TRACE
#include "pair8_trace.h"
#endif
#include "kswv.h"
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
#include <cstdlib>
#ifndef BWAOPT_BSW_TAIL_PILOT
#error "the paired geometry pilot requires the tail certificate"
#endif
#endif

static_assert(SIMD_WIDTH16 == 32 && DEFAULT_AMBIG == -1 && AMBIG == 4);

#ifdef BWAOPT_BSW_PAIR8_TEST
static thread_local uint64_t pair8_accepted, pair8_capacity_rejected, pair8_legacy_groups;

extern "C" void bsw_pair8_test_routes(uint64_t *counts) {
    counts[0] = pair8_accepted;
    counts[1] = pair8_capacity_rejected;
    counts[2] = pair8_legacy_groups;
}
#endif

struct Pair8Shape {
    int nr[2] = {};
    int nc[2] = {};

    int reference_rows() const { return std::max(nr[0], nr[1]) + 1; }
    int query_rows() const { return std::max(nc[0], nc[1]) + 1; }
    int horizontal_rows() const { return std::max(2, query_rows()); }
    int second_slot_rows() const { return reference_rows() + 2 * query_rows() + horizontal_rows(); }
};

struct Pair8Half {
    int nr, nc, beg, end, nbeg, nend;
    int trim_end;
    bool done;
    __m512i head, tail, qlen, band, mlen, score, x, y, off, gtle;
    __mmask32 live;
};

static inline __m512i pair8_join(__m256i a, __m256i b) {
    return _mm512_inserti64x4(_mm512_castsi256_si512(a), b, 1);
}
static inline __m512i pair8_widen(__m512i a, int g) {
    return _mm512_cvtepu8_epi16(g ? _mm512_extracti64x4_epi64(a, 1) : _mm512_castsi512_si256(a));
}
static inline __m512i pair8_pack(__m512i a, __m512i b) {
    return pair8_join(_mm512_cvtusepi16_epi8(a), _mm512_cvtusepi16_epi8(b));
}
static inline __mmask64 pair8_mask(__mmask32 a, int g) { return uint64_t(a) << (32*g); }
static inline __mmask32 pair8_nz(const uint8_t *h, const uint8_t *f, int col, int g) {
    __m256i v = _mm256_or_si256(_mm256_load_si256((const __m256i *)(h+64*col+32*g)),
                               _mm256_load_si256((const __m256i *)(f+64*col+32*g)));
    return ~uint32_t(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, _mm256_setzero_si256())));
}

struct Pair8Row {
    __m512i s, head, tail, qlen, match, mis, amb, oi, ei, od, ed;
    __m512i e, h, mx, y, gs;
    __mmask64 live, valid, gu;
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
    // The deferred-block and row-endpoint modes use these slots independently.
    union { __m512i block_max, first_fresh; };
    union { __m512i winning_block, last_fresh; };
    int block_index;
#endif
#ifdef BWAOPT_BSW_ROW_RANGE_MASK
    __m512i span;
#endif
};

#ifdef BWAOPT_BSW_TAIL_STATS
struct Pair8TailStats {
    uint64_t pairs, eligible_halves, columns, half_rows, checkpoints, quick_rejects, scans, scan_columns, retired;
};
static thread_local Pair8TailStats pair8_tail_stats{};
extern "C" void pair8_tail_print_stats() {
    const auto &s = pair8_tail_stats;
    printf("tail stats pairs %lu eligible_halves %lu physical_columns %lu half_rows %lu checkpoints %lu "
           "quick_rejects %lu scans %lu scan_columns %lu retired %lu\n", s.pairs, s.eligible_halves,
           s.columns, s.half_rows, s.checkpoints, s.quick_rejects, s.scans, s.scan_columns, s.retired);
}
#endif

#ifdef BWAOPT_BSW_TAIL_PILOT
struct Pair8Certificate {
    __m512i reference_len, seed;
    __mmask32 sealed = 0;
    bool enabled;
#ifdef BWAOPT_BSW_TAIL_OBSERVER
    __m512i sealed_fields[6] = {};
#endif
};

// Only the default nonwrapping score model is covered by this certificate.
static bool pair8_tail_default(const int *par) {
    return par[0] == 6 && par[1] == 1 && par[2] == 6 && par[3] == 1 &&
           par[4] == 100 && par[5] == 5 && par[6] == 1 && par[7] == 4;
}

static inline __m512i pair8_gscore(const Pair8Row &row, int half) {
    return _mm512_mask_mov_epi16(_mm512_set1_epi16(-1), __mmask32(row.valid >> (32 * half)),
                                pair8_widen(row.gs, half));
}

static __attribute__((noinline)) __mmask32 pair8_tail_scan(
        const Pair8Half &s, const Pair8Certificate &certificate, __m512i gscore,
        int completed, const uint8_t *h, const uint8_t *f, int half, __mmask32 pending) {
    const __m512i one = _mm512_set1_epi16(1);
    const __m512i row = _mm512_set1_epi16(completed);
    // Live output rows end at mlen. Unlike a lane's tail, the shared column
    // end cannot jump over stale scratch: its scan stops at this row's end.
    const __m512i remain = _mm512_subs_epu16(s.mlen, row);
    const __m512i advance = _mm512_slli_epi16(_mm512_subs_epu16(remain, one), 1);
    const __m512i horizon = _mm512_min_epu16(_mm512_add_epi16(_mm512_set1_epi16(s.nend), advance),
                                           _mm512_add_epi16(s.mlen, s.band));
    const __mmask32 reachable = _mm512_mask_cmple_epu16_mask(pending, s.qlen, horizon);
    if (_mm512_mask_cmple_epi16_mask(reachable, gscore, _mm512_setzero_si512())) {
#ifdef BWAOPT_BSW_TAIL_STATS
        ++pair8_tail_stats.quick_rejects;
#endif
        return 0;
    }
    // A tied score can move gtle, so spend one less than a reachable gscore.
    const __m512i limit = _mm512_mask_min_epi16(s.score, reachable, s.score, _mm512_sub_epi16(gscore, one));
    const __m512i future = _mm512_subs_epu16(certificate.reference_len, row);
    const __m512i v = _mm512_subs_epu16(certificate.seed, _mm512_set1_epi16(completed + 7));
    const __m512i vbound = _mm512_add_epi16(v, _mm512_min_epu16(s.qlen, _mm512_subs_epu16(future, one)));
    __mmask32 possible = pending & ~(_mm512_test_epi16_mask(v, v) & _mm512_cmpgt_epi16_mask(vbound, limit));
    const __m256i byte_one = _mm256_set1_epi8(1);
    const __m256i zero = _mm256_setzero_si256();
#ifdef BWAOPT_BSW_TAIL_STATS
    if (possible) ++pair8_tail_stats.scans;
#endif
    h += 32 * half;
    f += 32 * half;
    for (int col = 0; col < s.nc && possible; ++col) {
        const __m512i j = _mm512_set1_epi16(col);
        const __mmask32 valid = _mm512_mask_cmpgt_epu16_mask(possible, s.qlen, j);
        if (!valid) break;
#ifdef BWAOPT_BSW_TAIL_STATS
        ++pair8_tail_stats.scan_columns;
#endif
        const __m256i hh = _mm256_load_si256(reinterpret_cast<const __m256i *>(h + 64 * col));
        const __m256i ff = _mm256_load_si256(reinterpret_cast<const __m256i *>(f + 64 * col));
        const __m256i any = _mm256_or_si256(hh, ff);
        const __mmask32 positive = ~uint32_t(_mm256_movemask_epi8(_mm256_cmpeq_epi8(any, zero)));
        // A positive F first consumes one row and column without another
        // match. On valid lanes the F allowance is exactly H's minus one.
        const __m256i base = _mm256_max_epu8(hh, _mm256_subs_epu8(ff, byte_one));
        const __m512i allowance = _mm512_min_epu16(_mm512_subs_epu16(s.qlen, j), future);
        const __m512i upper = _mm512_add_epi16(_mm512_cvtepu8_epi16(base), allowance);
        possible &= ~_mm512_mask_cmpgt_epi16_mask(valid & positive, upper, limit);
    }
    return possible;
}

#ifdef BWAOPT_BSW_TAIL_OBSERVER
static void pair8_tail_observe(Pair8Certificate &certificate, const Pair8Half &s, __m512i gscore,
                               __mmask32 newly_sealed) {
    const __m512i fields[] = {s.score, s.x, s.y, gscore, s.gtle, s.off};
    for (int field = 0; field < 6; ++field) {
        if (_mm512_mask_cmpneq_epi16_mask(certificate.sealed, certificate.sealed_fields[field], fields[field])) {
            fprintf(stderr, "Paired tail observer saw a sealed output change (field %d)\n", field);
            abort();
        }
        certificate.sealed_fields[field] = _mm512_mask_mov_epi16(certificate.sealed_fields[field],
                                                                 newly_sealed, fields[field]);
    }
}

#endif

#ifdef BWAOPT_BSW_TAIL_TRACE
extern "C" uint32_t pair8_tail_test_scan(int qlen, int reference_len, int mlen, int band,
                                        int nend, int score, int gscore, int seed, int completed,
                                        const uint8_t *h, const uint8_t *f) {
    Pair8Half s{};
    s.nc = qlen;
    s.nend = nend;
    s.score = _mm512_set1_epi16(score);
    s.qlen = _mm512_set1_epi16(qlen);
    s.mlen = _mm512_set1_epi16(mlen);
    s.band = _mm512_set1_epi16(band);
    Pair8Certificate certificate{};
    certificate.seed = _mm512_set1_epi16(seed);
    certificate.reference_len = _mm512_set1_epi16(reference_len);
    return pair8_tail_scan(s, certificate, _mm512_set1_epi16(gscore), completed, h, f, 0, 1);
}
#endif

static inline bool pair8_tail_checkpoint(Pair8Certificate &certificate, const Pair8Half &s,
                                          const Pair8Row &row, int completed, const uint8_t *h,
                                          const uint8_t *f, int half) {
#ifdef BWAOPT_BSW_TAIL_STATS
    ++pair8_tail_stats.checkpoints;
#endif
    const __mmask32 dead = ~s.live | _mm512_cmple_epi16_mask(s.mlen, _mm512_set1_epi16(completed));
    const __mmask32 pending = ~(certificate.sealed | dead);
    const __m512i gscore = pair8_gscore(row, half);
    __mmask32 newly_sealed = dead & ~certificate.sealed;
    if (pending) newly_sealed |= pair8_tail_scan(s, certificate, gscore, completed, h, f, half, pending);
#ifdef BWAOPT_BSW_TAIL_OBSERVER
    pair8_tail_observe(certificate, s, gscore, newly_sealed);
#endif
    certificate.sealed |= newly_sealed;
    return certificate.sealed == ~0u;
}
#endif

#ifdef BWAOPT_BSW_TAIL_TRACE
extern "C" void pair8_tail_trace_row(int, int, int, const int *, uint32_t, const int16_t *,
                                    const uint8_t *, const uint8_t *);

static void pair8_tail_emit(const Pair8Half &s, const Pair8Row &row, int half, int completed,
                           const uint8_t *h, const uint8_t *f) {
    const int geometry[] = {s.beg, s.end, s.nbeg, s.nend, s.trim_end};
    alignas(64) int16_t fields[8][32];
    _mm512_store_si512(fields[0], s.head);
    _mm512_store_si512(fields[1], s.tail);
    _mm512_store_si512(fields[2], s.score);
    _mm512_store_si512(fields[3], s.x);
    _mm512_store_si512(fields[4], s.y);
    _mm512_store_si512(fields[5], s.gtle);
    _mm512_store_si512(fields[6], s.off);
    const auto valid = __mmask32(row.valid >> (32 * half));
    _mm512_store_si512(fields[7], _mm512_mask_mov_epi16(_mm512_set1_epi16(-1), valid, pair8_widen(row.gs, half)));
    pair8_tail_trace_row(half, completed, s.nc, geometry, s.live, fields[0], h, f);
}
#endif

#ifdef BWAOPT_BSW_GEOMETRY_PILOT
#include "bandedSWA_pair8_geometry.h"

#ifdef BWAOPT_BSW_ROW_ENDPOINTS_PILOT
static bool pair8_row_endpoints_enabled()
{
    static const bool enabled = [] {
        const char *option = std::getenv("BWAOPT_BSW_ROW_ENDPOINTS");
        return option && std::strcmp(option, "1") == 0;
    }();
    return enabled;
}

#ifdef BWAOPT_BSW_ROW_RANGE_MASK
static bool pair8_fresh_fusion_enabled()
{
    static const bool enabled = [] {
        const char *option = std::getenv("BWAOPT_BSW_FRESH_FUSION");
        return option && std::strcmp(option, "1") == 0;
    }();
    return enabled;
}
#endif
#endif

struct Pair8TerminalQueries {
    uint64_t members[256] = {};
    alignas(64) uint8_t length[64];

    explicit Pair8TerminalQueries(__m512i qlen)
    {
        _mm512_store_si512(length, qlen);
        for (unsigned lane = 0; lane < 64; ++lane)
            members[length[lane]] |= uint64_t(1) << lane;
    }
};

static inline void pair8_row_gscore(Pair8Row &row, const Pair8Half (&s)[2],
                                    const Pair8TerminalQueries &queries, const uint8_t *h)
{
    const __m512i begin = pair8_join(_mm256_set1_epi8(s[0].beg), _mm256_set1_epi8(s[1].beg));
    const __m512i end = pair8_join(_mm256_set1_epi8(s[0].end), _mm256_set1_epi8(s[1].end));
    const __mmask64 terminal = row.live & _mm512_cmpgt_epu8_mask(row.qlen, begin) &
        _mm512_cmple_epu8_mask(row.qlen, end) & _mm512_cmple_epu8_mask(row.qlen, row.tail);

    // A terminal position within this half's interval has a fresh H value
    // after the shifted final store. Preserve zero scores and equal-score ties.
    __m512i values = _mm512_setzero_si512();
    for (__mmask64 pending = terminal; pending;) {
        const unsigned col = queries.length[__builtin_ctzll(pending)];
        const __mmask64 lanes = queries.members[col] & pending;
        values = _mm512_mask_mov_epi8(values, lanes, _mm512_load_si512(h + 64*col));
        pending &= ~lanes;
    }
    row.gu = terminal & (~row.valid | _mm512_cmpge_epu8_mask(values, row.gs));
    row.gs = _mm512_mask_mov_epi8(row.gs, row.gu, values);
    row.valid |= terminal;
}

#ifdef BWAOPT_BSW_ROW_RANGE_MASK
static inline Pair8RowEdges pair8_finish_fresh(const Pair8Half (&s)[2], const Pair8Row &row)
{
    Pair8RowEdges edges;
    const __m512i begin = pair8_join(_mm256_set1_epi8(s[0].beg), _mm256_set1_epi8(s[1].beg));
    const __m512i end = pair8_join(_mm256_set1_epi8(s[0].end), _mm256_set1_epi8(s[1].end));
    const __mmask64 active = pair8_mask(!s[0].done && s[0].beg < s[0].end ? ~0u : 0u, 0) |
                             pair8_mask(!s[1].done && s[1].beg < s[1].end ? ~0u : 0u, 1);
    const __m512i head_minus_one = _mm512_sub_epi8(row.head, _mm512_set1_epi8(1));
    const __mmask64 found = _mm512_cmpneq_epu8_mask(row.first_fresh, edges.first);
    edges.first = _mm512_mask_add_epi8(edges.first, found, head_minus_one, row.first_fresh);
    edges.last = _mm512_maskz_add_epi8(found, head_minus_one, row.last_fresh);

    // Each half's terminal H is its carry after its last active cell. F is zero.
    const __mmask64 terminal = _mm512_mask_test_epi8_mask(active, row.h, row.h);
    edges.first = _mm512_mask_min_epu8(edges.first, terminal, edges.first, end);
    edges.last = _mm512_mask_mov_epi8(edges.last, terminal, end);

    // The fresh observer also visits zero ties up to end, even above tail.
    edges.mx = row.mx;
    edges.low = _mm512_max_epu8(row.head, begin);
    const __mmask64 has_endpoint = _mm512_mask_cmpgt_epu8_mask(active, end, edges.low);
    const __m512i zero_score_yy = _mm512_maskz_mov_epi8(has_endpoint, end);
    const __mmask64 positive = _mm512_test_epi8_mask(row.mx, row.mx);
    edges.yy = _mm512_mask_add_epi8(zero_score_yy, positive, row.head, row.y);
    return edges;
}
#endif

#endif

template<bool BOTH, bool GS, bool AMB, bool SAME, bool TRIM = false, bool TRACK_YY = true, bool BLOCK_YY = false,
         bool ROW_ENDPOINTS = false, bool FRESH = false>
static inline __attribute__((always_inline)) void pair8_cols(Pair8Row &r, uint8_t *h, uint8_t *f, const uint8_t *q,
                             int beg, int end, __mmask64 active, __mmask64 trim = 0) {
    const __m512i one = _mm512_set1_epi8(1);
    __m512i jv = _mm512_set1_epi8(beg);
#ifdef BWAOPT_BSW_ROW_RANGE_MASK
    constexpr bool range_mask = ROW_ENDPOINTS;
#else
    constexpr bool range_mask = false;
#endif
    static_assert(!FRESH || range_mask, "fresh fusion requires row endpoint range counters");
#if defined(BWAOPT_BSW_ROW_RANGE_MASK) && defined(BWAOPT_BSW_GEOMETRY_PILOT)
    __m512i first_fresh, last_fresh, fresh_max, fresh_y;
    if constexpr (FRESH) {
#ifdef BWAOPT_BSW_FRESH_FUSION_DIAGNOSTIC
        static thread_local bool reported = false;
        if (beg < end && !reported) {
            std::fprintf(stderr, "[BSW-FRESH-FUSION] begin=%d end=%d trim=%d both=%d amb=%d\n",
                         beg, end, int(TRIM), int(BOTH), int(AMB));
            reported = true;
        }
#endif
        first_fresh = r.first_fresh;
        last_fresh = r.last_fresh;
        fresh_max = r.mx;
        fresh_y = r.y;
    }
#endif
    __mmask64 le = 0, in;
    if constexpr (range_mask) {
        jv = _mm512_sub_epi8(jv, r.head);
        in = _mm512_cmplt_epu8_mask(jv, r.span);
    } else {
        le = _mm512_cmple_epu8_mask(r.head, jv);
        in = le & _mm512_cmple_epu8_mask(jv, r.tail);
    }
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
    if constexpr (BLOCK_YY) {
        if (beg < end && r.block_index != beg / 8) {
            pair8_flush_block(r);
            r.block_index = beg / 8;
        }
    }
#endif
    const auto cell = [&](int j) __attribute__((always_inline)) {
        __m512i s2 = _mm512_load_si512(q+64*j);
        __m512i j1 = _mm512_add_epi8(jv, one);
        __mmask64 len = 0, inn, inb;
        if constexpr (range_mask) {
            inn = _mm512_cmplt_epu8_mask(j1, r.span);
            inb = in & inn;
        } else {
            len = _mm512_cmple_epu8_mask(r.head, j1);
            inn = len & _mm512_cmple_epu8_mask(j1, r.tail);
            inb = le & _mm512_cmple_epu8_mask(j1, r.tail);
        }
        const __mmask64 old_state = inb | ~trim;
        __m512i h00 = TRIM ? _mm512_maskz_loadu_epi8(old_state, h + 64*j) : _mm512_load_si512(h + 64*j);
        __m512i f11 = TRIM ? _mm512_maskz_loadu_epi8(old_state, f + 64*j) : _mm512_load_si512(f + 64*j);
        __mmask64 nz = _mm512_test_epi8_mask(h00, h00);
        __m512i mc = _mm512_maskz_subs_epu8(nz, h00, r.mis);
        __mmask64 eqm = nz;
        if (AMB) {
            __mmask64 am = _mm512_movepi8_mask(r.s) | _mm512_movepi8_mask(s2);
            mc = _mm512_mask_subs_epu8(mc, nz & am, h00, r.amb);
            eqm &= ~am;
        }
        __mmask64 eq = _mm512_mask_cmpeq_epi8_mask(eqm, r.s, s2);
        mc = _mm512_mask_add_epi8(mc, eq, h00, r.match);
        __m512i hn = _mm512_maskz_max_epu8(inn, _mm512_max_epu8(mc, r.e), f11);
        __m512i mo = _mm512_subs_epu8(mc, r.oi);
        __m512i en = _mm512_max_epu8(mo, _mm512_subs_epu8(r.e, r.ei));
        if (!SAME) mo = _mm512_subs_epu8(mc, r.od);
        __m512i fn = _mm512_maskz_max_epu8(in, mo, _mm512_subs_epu8(f11, r.ed));
#ifdef BWAOPT_BSW_PAIR8_TRACE
        pair8_check_cell(j,active,en,hn,fn,r.h);
#endif
        if (BOTH) {
            _mm512_store_si512(f+64*j, fn);
            _mm512_store_si512(h+64*j, r.h);
        } else {
            _mm512_mask_storeu_epi8(f+64*j, active, fn);
            _mm512_mask_storeu_epi8(h+64*j, active, r.h);
            inb &= active;
        }
#if defined(BWAOPT_BSW_ROW_RANGE_MASK) && defined(BWAOPT_BSW_GEOMETRY_PILOT)
        if constexpr (FRESH) {
            // H[j] is the entering carry and H[j+1] is this cell's result.
            // Occupancy includes every lane of the active half, even dead lanes.
            const __m512i filled = _mm512_or_si512(r.h, fn);
            const __mmask64 occupied = BOTH ? _mm512_test_epi8_mask(filled, filled) :
                _mm512_mask_test_epi8_mask(active, filled, filled);
            const __mmask64 eligible = BOTH ? in : in & active;
            const __mmask64 take = _mm512_mask_cmpge_epu8_mask(eligible, hn, fresh_max);
            // Tie each merge destination to its old value. GCC otherwise
            // inserts separate copies of the loop-carried vectors.
            asm("vpminub {%[column], %[first], %[first]%{%[occupied]%}|"
                          "%[first]%{%[occupied]%}, %[first], %[column]}\n\t"
                "vmovdqu8 {%[column], %[last]%{%[occupied]%}|%[last]%{%[occupied]%}, %[column]}"
                : [first] "+&v"(first_fresh), [last] "+&v"(last_fresh)
                : [column] "v"(j1), [occupied] "Yk"(occupied));
            asm("vpmaxub {%[score], %[max], %[max]%{%[eligible]%}|"
                          "%[max]%{%[eligible]%}, %[max], %[score]}\n\t"
                "vmovdqu8 {%[column], %[winner]%{%[take]%}|%[winner]%{%[take]%}, %[column]}"
                : [max] "+&v"(fresh_max), [winner] "+&v"(fresh_y)
                : [score] "v"(hn), [column] "v"(j1), [eligible] "Yk"(eligible), [take] "Yk"(take));
        }
#endif
        if constexpr (!ROW_ENDPOINTS) {
            if constexpr (TRACK_YY) {
                __mmask64 upd = _mm512_mask_cmpge_epu8_mask(inb, hn, r.mx);
                r.y = _mm512_mask_mov_epi8(r.y, upd, j1);
            }
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
            if constexpr (BLOCK_YY) {
                r.block_max = _mm512_mask_max_epu8(r.block_max, inb, r.block_max, hn);
            } else
#endif
            r.mx = _mm512_mask_max_epu8(r.mx, inb, r.mx, hn);
            if (GS) {
                __mmask64 gm = r.live & active & _mm512_cmpeq_epi8_mask(j1, r.qlen)
                             & _mm512_cmple_epu8_mask(j1, r.tail);
                __mmask64 gu = gm & (~r.valid | _mm512_cmpge_epu8_mask(hn, r.gs));
                r.gs = _mm512_mask_mov_epi8(r.gs, gu, hn);
                r.gu |= gu; r.valid |= gm;
            }
        }
        if (BOTH) { r.e=en; r.h=hn; }
        else { r.e=_mm512_mask_mov_epi8(r.e, active, en); r.h=_mm512_mask_mov_epi8(r.h, active, hn); }
        le=len; in=inn; jv=j1;
    };
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
    if constexpr (BLOCK_YY) {
        for (int j=beg; j<end; ) {
            const int boundary = (j | 7) + 1;
            const int stop = std::min(boundary,end);
            for (; j<stop; ++j) cell(j);
            if (j == boundary) {
                pair8_flush_block(r);
                ++r.block_index;
            }
        }
    } else
#endif
        for (int j=beg; j<end; ++j) cell(j);
#if defined(BWAOPT_BSW_ROW_RANGE_MASK) && defined(BWAOPT_BSW_GEOMETRY_PILOT)
    if constexpr (FRESH) {
        r.first_fresh = first_fresh;
        r.last_fresh = last_fresh;
        r.mx = fresh_max;
        r.y = fresh_y;
    }
#endif
}

static int pair8_trim_end(const Pair8Half &s, __m512i prev_head, __m512i prev_tail) {
    if (s.beg >= s.end ||
        (_mm512_cmpeq_epi16_mask(prev_head, s.head) & _mm512_cmpeq_epi16_mask(prev_tail, s.tail)) == ~0u ||
        _mm512_cmple_epi16_mask(s.head, _mm512_set1_epi16(s.beg)) == ~0u)
        return s.beg;
    // Heads are nonnegative. Reverse their unsigned order for a minpos reduction.
    const __m256i m16 = _mm256_max_epi16(_mm512_castsi512_si256(s.head), _mm512_extracti64x4_epi64(s.head, 1));
    const __m128i m8 = _mm_max_epi16(_mm256_castsi256_si128(m16), _mm256_extracti128_si256(m16, 1));
    const __m128i reversed = _mm_xor_si128(m8, _mm_set1_epi16(0x7fff));
    const int max_head = _mm_extract_epi16(_mm_minpos_epu16(reversed), 0) ^ 0x7fff;
    return std::min(max_head, s.end);
}

template<bool AMB, bool SAME, bool TRACK_YY = true, bool BLOCK_YY = false, bool ROW_ENDPOINTS = false, bool FRESH = false>
static inline int pair8_trim_segment(Pair8Row &r, uint8_t *h, uint8_t *f, const uint8_t *q,
                                     const Pair8Half *s, int beg, int end, int minq, __mmask64 active) {
    // A half can finish trimming independently without changing either half's
    // state. The recurrence still visits the same columns in each half.
    int next = end;
    __mmask64 trim = 0;
    for (int g = 0; g < 2; ++g) {
        const __mmask64 half = pair8_mask(~0u, g);
        if ((active & half) && beg < s[g].trim_end) {
            trim |= half;
            next = std::min(next, s[g].trim_end);
        }
    }
    if (!trim) return beg;
    const int split = ROW_ENDPOINTS ? next : std::max(beg, std::min(next, minq));
    if (active == ~uint64_t(0)) {
        pair8_cols<true, false, AMB, SAME, true, TRACK_YY, BLOCK_YY, ROW_ENDPOINTS, FRESH>(r, h, f, q, beg, split, active, trim);
        pair8_cols<true, true, AMB, SAME, true, TRACK_YY, BLOCK_YY, ROW_ENDPOINTS, FRESH>(r, h, f, q, split, next, active, trim);
    } else {
        pair8_cols<false, false, AMB, SAME, true, TRACK_YY, BLOCK_YY, ROW_ENDPOINTS, FRESH>(r, h, f, q, beg, split, active, trim);
        pair8_cols<false, true, AMB, SAME, true, TRACK_YY, BLOCK_YY, ROW_ENDPOINTS, FRESH>(r, h, f, q, split, next, active, trim);
    }
    return next;
}

template<bool AMB, bool SAME, bool TRACK_YY = true, bool BLOCK_YY = false, bool ROW_ENDPOINTS = false, bool FRESH = false>
static void pair8_segments(Pair8Row &r, uint8_t *h, uint8_t *f, const uint8_t *q,
                          Pair8Half *s, int minq) {
    int edges[4] = {s[0].beg, s[0].end, s[1].beg, s[1].end};
    std::sort(edges, edges+4);
    for (int k=0; k<3; ++k) {
        int b=edges[k], e=edges[k+1];
        if (b>=e) continue;
        __mmask64 active=0;
        for (int g=0;g<2;++g) if (!s[g].done && b>=s[g].beg && e<=s[g].end)
            active |= pair8_mask(~0u,g);
        if (!active) continue;
        while (b < e) {
            const int next = pair8_trim_segment<AMB, SAME, TRACK_YY, BLOCK_YY, ROW_ENDPOINTS, FRESH>(r, h, f, q, s, b, e, minq, active);
            if (next == b) break;
            b = next;
        }
        if (b == e) continue;
        const int split = ROW_ENDPOINTS ? e : std::max(b, std::min(e, minq));
        if (active==~uint64_t(0)) {
            pair8_cols<true,false,AMB,SAME,false,TRACK_YY,BLOCK_YY,ROW_ENDPOINTS, FRESH>(r,h,f,q,b,split,active);
            pair8_cols<true,true,AMB,SAME,false,TRACK_YY,BLOCK_YY,ROW_ENDPOINTS, FRESH>(r,h,f,q,split,e,active);
        } else {
            pair8_cols<false,false,AMB,SAME,false,TRACK_YY,BLOCK_YY,ROW_ENDPOINTS, FRESH>(r,h,f,q,b,split,active);
            pair8_cols<false,true,AMB,SAME,false,TRACK_YY,BLOCK_YY,ROW_ENDPOINTS, FRESH>(r,h,f,q,split,e,active);
        }
    }
}

static bool pair8_eligible(const int *p, const SeqPair *sp, int w, Pair8Shape &shape) {
    // No generic arithmetic: all penalties fit bytes, and 16-bit boundary
    // initialisation must not wrap. Row controls retain signed 16-bit math.
    if (p[6]<0 || p[6]>127 || p[7]<0 || p[7]>127 || w<0 || w>32767) return false;
    for (int k=0;k<4;k+=2)
        if (p[k]<0 || p[k+1]<1 || int64_t(p[k])+p[k+1]>255) return false;
    for (int l=0;l<64;++l) {
        const SeqPair &a=sp[l];
        if (a.len1<0 || a.len1>=32767 || a.len2<0 || a.len2>254 || a.h0<0 ||
            int64_t(a.h0)+int64_t(std::min(a.len1,a.len2))*p[6]>255) return false;
        shape.nr[l/32] = std::max(shape.nr[l/32], a.len1);
        shape.nc[l/32] = std::max(shape.nc[l/32], a.len2);
    }
    for (int l=0;l<64;++l)
        if (int64_t(sp[l].h0)-p[0]-int64_t(std::max(0,shape.nr[l/32]-1))*p[1]<-32768) return false;
    return true;
}

#ifdef BWAOPT_BSW_GEOMETRY_PILOT
static bool pair8_geometry_enabled()
{
    static const bool enable = [] {
        const char *option = std::getenv("BWAOPT_BSW_GEOMETRY");
        return option && std::strcmp(option,"1")==0;
    }();
    return enable;
}

static bool pair8_geometry_eligible(const int *par, const SeqPair *p, const Pair8Shape &shape)
{
    if (!pair8_tail_default(par) || shape.nr[0]+shape.nc[0]+510 >= INT16_MAX ||
                                    shape.nr[1]+shape.nc[1]+510 >= INT16_MAX)
        return false;
    for (int lane=0; lane<64; ++lane)
        if (p[lane].len1<=0 || p[lane].len2<=0 || p[lane].h0<=0) return false;
    return true;
}
#endif

template<bool QUERY>
static bool pair8_fill(uint8_t *dst, int rows, const uint8_t *base, const SeqPair *p) {
    const uint8_t *src[64];
    int32_t len[64];
    alignas(64) uint16_t len16[64];
    int minlen = rows;
    for (int lane = 0; lane < 64; ++lane) {
        len[lane] = QUERY ? p[lane].len2 : p[lane].len1;
        len16[lane] = len[lane];
        src[lane] = len[lane] ? base + (QUERY ? p[lane].idq : p[lane].idr) : nullptr;
        minlen = std::min(minlen, len[lane]);
    }
    kswv_soa::fill64(dst, rows, src, len, nullptr, 1, 255);
    const __m512i pad = _mm512_set1_epi8(QUERY ? DUMMY2 : DUMMY1);
    const __m512i len0 = _mm512_load_si512(len16);
    const __m512i len1 = _mm512_load_si512(len16 + 32);
    __mmask64 ambiguous = 0;
    for (int row = 0; row < rows; ++row) {
        if (!QUERY && row < minlen) continue;
        __m512i v = _mm512_load_si512(dst + 64 * row);
        if (row >= minlen) {
            const __m512i index = _mm512_set1_epi16(row);
            const __mmask64 padding = pair8_mask(_mm512_cmple_epu16_mask(len0, index), 0)
                                    | pair8_mask(_mm512_cmple_epu16_mask(len1, index), 1);
            v = _mm512_mask_mov_epi8(v, padding, pad);
            _mm512_store_si512(dst + 64 * row, v);
        }
        if (QUERY) ambiguous |= _mm512_cmpeq_epi8_mask(v, _mm512_set1_epi8(-1));
    }
    return ambiguous != 0;
}

static void pair8_boundaries(const int *par, const Pair8Half *s, uint8_t *h, uint8_t *f, uint8_t *hv) {
    const __m512i seed = pair8_pack(s[0].score, s[1].score);
    const __m512i ed = _mm512_set1_epi8(par[1]);
    const __m512i ei = _mm512_set1_epi8(par[3]);
    const int nr = std::max(s[0].nr, s[1].nr);
    const int nc = std::max(s[0].nc, s[1].nc);
    _mm512_store_si512(hv, seed);
    __m512i v = _mm512_subs_epu8(seed, _mm512_set1_epi8(par[0]));
    for (int row = 1; row <= nr; ++row) {
        v = _mm512_subs_epu8(v, ed);
        const __mmask64 terminal = pair8_mask(s[0].nr == row ? ~0u : 0u, 0)
                                 | pair8_mask(s[1].nr == row ? ~0u : 0u, 1);
        _mm512_store_si512(hv + 64 * row, _mm512_mask_mov_epi8(v, terminal, _mm512_set1_epi8(DUMMY1)));
    }
    _mm512_store_si512(h, seed);
    v = _mm512_subs_epu8(seed, _mm512_set1_epi8(par[2] + par[3]));
    _mm512_store_si512(h + 64, v);
    for (int col = 2; col <= nc; ++col) {
        v = _mm512_subs_epu8(v, ei);
        const __mmask64 terminal = pair8_mask(s[0].nc == col ? ~0u : 0u, 0)
                                 | pair8_mask(s[1].nc == col ? ~0u : 0u, 1);
        _mm512_store_si512(h + 64 * col, _mm512_maskz_mov_epi8(~terminal, v));
    }
    // Both halves' terminal F[ncol] are part of the cleared rectangle.
    memset(f, 0, (nc + 1) * 64);
}

template<bool JOINT, bool ROW_ENDPOINTS, bool FRESH>
static __attribute__((noinline)) void pair8_kernel_impl(const int *par, SeqPair *p, const uint8_t *ref, const uint8_t *qer,
                         int w, const Pair8Shape &shape, uint8_t *rs, uint8_t *qs,
                         uint8_t *h, uint8_t *f, uint8_t *hv) {
    const __m512i zero=_mm512_setzero_si512(), one=_mm512_set1_epi16(1), two=_mm512_set1_epi16(2);
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
    constexpr bool joint = JOINT;
    constexpr bool defer_yy = JOINT && !ROW_ENDPOINTS;
#else
    constexpr bool defer_yy = false;
#endif
    Pair8Half s[2];
#ifdef BWAOPT_BSW_TAIL_PILOT
    Pair8Certificate certificate[2];
    const bool tail_default = pair8_tail_default(par);
#endif
#ifdef BWAOPT_BSW_TAIL_STATS
    ++pair8_tail_stats.pairs;
#endif
    int minq=254;
    for (int g=0;g<2;++g) {
        auto &a=s[g]; a.nr=shape.nr[g]; a.nc=shape.nc[g]; a.done=false; a.nbeg=0;
        a.nend=a.nc;
        alignas(64) uint16_t ql[32],ba[32],ml[32],sc[32];
#ifdef BWAOPT_BSW_TAIL_PILOT
        alignas(64) uint16_t rl[32];
        certificate[g].enabled = tail_default;
#endif
        for (int l=0;l<32;++l) {
            int lane=32*g+l; const auto &t=p[lane];
            ql[l]=t.len2; sc[l]=t.h0;
            int qi=uint16_t(int64_t(t.len2)*par[6]+par[5]-par[2]);
            int qd=uint16_t(int64_t(t.len2)*par[6]+par[5]-par[0]);
            ba[l]=std::min(w,std::min(std::max(1,qi/par[3]+1),std::max(1,qd/par[1]+1)));
            ml[l]=std::min<uint16_t>(uint16_t(ql[l]+ba[l]),t.len1);
            if constexpr (!ROW_ENDPOINTS) minq=std::min(minq,t.len2-1);
#ifdef BWAOPT_BSW_TAIL_PILOT
            rl[l] = t.len1;
            certificate[g].enabled &= t.len1 > 0 && t.len2 > 0 && t.h0 > 0 && a.nr + ba[l] <= INT16_MAX;
#endif
        }
        a.qlen=_mm512_load_si512(ql); a.band=_mm512_load_si512(ba); a.mlen=_mm512_load_si512(ml);
        a.head=zero; a.tail=a.qlen; a.score=_mm512_load_si512(sc);
        a.x=a.y=a.off=a.gtle=zero; a.live=~0u;
#ifdef BWAOPT_BSW_TAIL_PILOT
        certificate[g].reference_len = _mm512_load_si512(rl);
        certificate[g].seed = a.score;
#ifdef BWAOPT_BSW_TAIL_STATS
        pair8_tail_stats.eligible_halves += certificate[g].enabled;
#endif
#endif
    }
    pair8_fill<false>(rs, shape.reference_rows(), ref, p);
    const bool qamb = pair8_fill<true>(qs, shape.query_rows(), qer, p);
    pair8_boundaries(par, s, h, f, hv);
    Pair8Row r;
    r.qlen=pair8_pack(s[0].qlen,s[1].qlen); r.match=_mm512_set1_epi8(par[6]);
    r.mis=_mm512_set1_epi8(par[7]); r.amb=_mm512_set1_epi8(1);
    r.oi=_mm512_set1_epi8(par[2]+par[3]); r.ei=_mm512_set1_epi8(par[3]);
    r.od=_mm512_set1_epi8(par[0]+par[1]); r.ed=_mm512_set1_epi8(par[1]);
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
    struct NoTerminalQueries { explicit NoTerminalQueries(__m512i) {} };
    const std::conditional_t<ROW_ENDPOINTS, Pair8TerminalQueries, NoTerminalQueries> queries(r.qlen);
#endif
    constexpr bool track_yy = !defer_yy && !ROW_ENDPOINTS;
    r.gs=zero; r.valid=0;
    for (int i=0;i<std::max(s[0].nr,s[1].nr);++i) {
#ifdef BWAOPT_BSW_PAIR8_TRACE
        pair8_check_row=i;
#endif
        __m512i iv=_mm512_set1_epi16(i), i1=_mm512_set1_epi16(i+1);
        r.e=r.h=r.mx=zero; r.live=r.gu=0;
        if constexpr (!defer_yy) r.y=zero;
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
        if constexpr (defer_yy) { r.block_max=r.winning_block=zero; r.block_index=0; }
#endif
        for (int g=0;g<2;++g) {
            auto &a=s[g];
            if (i>=a.nr) a.done=true;
            if (a.done) { a.beg=a.end=0; continue; }
            a.beg=std::max(a.nbeg,i-w); a.end=std::min(a.nend,std::min(i+w+1,a.nc));
            __m512i ph=a.head, pt=a.tail;
            a.head=_mm512_max_epi16(a.head,_mm512_sub_epi16(iv,a.band));
            a.tail=_mm512_min_epu16(a.qlen,_mm512_min_epu16(a.tail,_mm512_add_epi16(i1,a.band)));
            a.trim_end = pair8_trim_end(a, ph, pt);
            a.live &= ~(_mm512_cmpgt_epi16_mask(i1,a.mlen)|_mm512_cmpge_epi16_mask(a.head,a.tail));
            r.live |= pair8_mask(a.live,g);
            if (a.beg==0) {
                __mmask32 in=_mm512_cmple_epi16_mask(a.head,zero)&_mm512_cmple_epi16_mask(zero,a.tail);
                r.h=_mm512_mask_mov_epi8(r.h,pair8_mask(in,g),_mm512_load_si512(hv+64*(i+1)));
            }
        }
        if (s[0].done && s[1].done) break;
#ifdef BWAOPT_BSW_TAIL_STATS
        const int len0 = std::max(0, s[0].end - s[0].beg);
        const int len1 = std::max(0, s[1].end - s[1].beg);
        const int overlap = std::max(0, std::min(s[0].end, s[1].end) - std::max(s[0].beg, s[1].beg));
        pair8_tail_stats.columns += len0 + len1 - overlap;
        pair8_tail_stats.half_rows += !s[0].done + !s[1].done;
#endif
        r.head=pair8_pack(s[0].head,s[1].head); r.tail=pair8_pack(s[0].tail,s[1].tail);
#ifdef BWAOPT_BSW_ROW_RANGE_MASK
        if constexpr (ROW_ENDPOINTS) {
            // Packed tails are at most 254. For columns below head, the
            // unsigned wrapped distance is larger than this inclusive span.
            r.span = _mm512_subs_epu8(_mm512_add_epi8(r.tail, _mm512_set1_epi8(1)), r.head);
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
            if constexpr (FRESH) {
                r.first_fresh = _mm512_set1_epi8(-1);
                r.last_fresh = zero;
            }
#endif
        }
#endif
        r.s=_mm512_load_si512(rs+64*i);
        bool amb=qamb || _mm512_movepi8_mask(r.s);
        bool same=par[0]+par[1]==par[2]+par[3];
        if (amb) { if (same) pair8_segments<true,true,track_yy,defer_yy,ROW_ENDPOINTS, FRESH>(r,h,f,qs,s,minq); else pair8_segments<true,false,track_yy,defer_yy,ROW_ENDPOINTS, FRESH>(r,h,f,qs,s,minq); }
        else { if (same) pair8_segments<false,true,track_yy,defer_yy,ROW_ENDPOINTS, FRESH>(r,h,f,qs,s,minq); else pair8_segments<false,false,track_yy,defer_yy,ROW_ENDPOINTS, FRESH>(r,h,f,qs,s,minq); }
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
        std::conditional_t<ROW_ENDPOINTS, Pair8RowEdges, Pair8Edges> edges;
        if constexpr (joint) {
            for (int g=0; g<2; ++g) {
                if (s[g].done) continue;
                const int end = std::max(s[g].beg,s[g].end);
                _mm512_mask_storeu_epi8(h+64*end,pair8_mask(~0u,g),r.h);
                _mm512_mask_storeu_epi8(f+64*end,pair8_mask(~0u,g),zero);
            }
            if constexpr (defer_yy) {
                __mmask64 need_yy = 0;
                pair8_flush_block(r);
                for (int g=0; g<2; ++g) {
                    if (s[g].done) continue;
                    const __m512i mx = pair8_widen(r.mx,g);
                    const __mmask32 available = s[g].live & _mm512_test_epi16_mask(mx,mx);
                    const __m512i loss = _mm512_sub_epi16(s[g].score,mx);
                    const __mmask32 need = available &
                        (_mm512_cmpgt_epi16_mask(mx,s[g].score) |
                         _mm512_cmpgt_epi16_mask(loss,_mm512_set1_epi16(par[4])));
                    need_yy |= pair8_mask(need,g);
                }
                r.y = pair8_recover_yy(r,s,h,need_yy);
            }
            if constexpr (ROW_ENDPOINTS) {
                pair8_row_gscore(r, s, queries, h);
#ifdef BWAOPT_BSW_ROW_RANGE_MASK
                if constexpr (FRESH)
                    edges = pair8_finish_fresh(s, r);
                else
#endif
                    edges = pair8_joint_edges<Pair8RowEdges>(s, r, h, f);
                r.mx = edges.mx;
                r.y = edges.yy;
            } else {
                edges = pair8_joint_edges(s, r, h, f);
            }
        }
#endif
        for (int g=0;g<2;++g) {
            auto &a=s[g]; if (a.done) continue;
            // If the scalar band reaches ncol, the empty row below finishes
            // this half before the next row could put beg beyond ncol.
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
            if constexpr (!joint)
#endif
            {
                int end=std::max(a.beg,a.end);
                _mm512_mask_storeu_epi8(h+64*end,pair8_mask(~0u,g),r.h);
                _mm512_mask_storeu_epi8(f+64*end,pair8_mask(~0u,g),zero);
            }
#ifdef BWAOPT_BSW_PAIR8_TRACE
            pair8_check_snapshot(i,a.nc,g,h,f);
#endif
            a.gtle=_mm512_mask_mov_epi16(a.gtle,__mmask32(r.gu>>(32*g)),i1);
            __m512i mx=pair8_widen(r.mx,g);
            __mmask32 nz=_mm512_test_epi16_mask(mx,mx);
            if (!nz) {
#ifdef BWAOPT_BSW_TAIL_TRACE
                pair8_tail_emit(a, r, g, i + 1, h, f);
#endif
#ifdef BWAOPT_BSW_TAIL_OBSERVER
                if (certificate[g].sealed)
                    pair8_tail_observe(certificate[g], a, pair8_gscore(r, g), 0);
#endif
                a.done=true;
                continue;
            }
            const __m512i yy = pair8_widen(r.y,g);
            a.live &= nz;
            __m512i old=a.score;
            a.score=_mm512_mask_max_epi16(a.score,a.live,a.score,mx);
            __mmask32 up=_mm512_cmpgt_epi16_mask(a.score,old);
            a.x=_mm512_mask_mov_epi16(a.x,up,i1); a.y=_mm512_mask_mov_epi16(a.y,up,yy);
            a.off=_mm512_mask_max_epi16(a.off,up,a.off,_mm512_abs_epi16(_mm512_sub_epi16(yy,i1)));
            __m512i di=_mm512_sub_epi16(i1,a.x), dj=_mm512_sub_epi16(yy,a.y);
            __m512i d=_mm512_mask_blend_epi16(_mm512_cmpgt_epi16_mask(di,dj),
                _mm512_sub_epi16(dj,di),_mm512_sub_epi16(di,dj));
            // The 16-bit kernel's z-drop does not multiply this distance by e.
            __m512i zd=_mm512_sub_epi16(_mm512_sub_epi16(a.score,mx),d);
            a.live &= ~_mm512_cmpgt_epi16_mask(zd,_mm512_set1_epi16(par[4]));
#ifdef BWAOPT_BSW_GEOMETRY_PILOT
            if (joint && a.beg < a.end) {
                pair8_apply_edges(a,edges,h,f,g);
            } else
#endif
            {
                int j;
                for (j=a.beg;j<a.end;++j) { if (pair8_nz(h,f,j,g)) break; a.nbeg=j; }
                for (j=a.end;j>=a.beg;--j) if (pair8_nz(h,f,j,g)) break;
                a.nend=std::min(j+2,a.nc);
                __m512i fn=_mm512_set1_epi16(a.nend); __mmask32 need=a.live;
                for (j=a.nbeg;j<a.nend && need;++j) {
                    __mmask32 nz=pair8_nz(h,f,j,g);
                    fn=_mm512_mask_mov_epi16(fn,need&nz,_mm512_set1_epi16(j)); need &= ~nz;
                }
                a.head=_mm512_mask_mov_epi16(a.head,a.live&_mm512_cmpgt_epi16_mask(fn,_mm512_set1_epi16(a.nbeg)),fn);
                __m512i ln=_mm512_set1_epi16(a.nbeg-1); need=a.live;
                for (j=a.nend;j>=a.nbeg && need;--j) {
                    __mmask32 nz=pair8_nz(h,f,j,g);
                    ln=_mm512_mask_mov_epi16(ln,need&nz,_mm512_set1_epi16(j)); need &= ~nz;
                }
                __m512i ix=_mm512_mask_mov_epi16(a.tail,a.live&_mm512_cmplt_epi16_mask(ln,_mm512_set1_epi16(a.nend)),ln);
                a.tail=_mm512_min_epi16(_mm512_add_epi16(ix,two),a.qlen);
            }
#ifdef BWAOPT_BSW_TAIL_TRACE
            pair8_tail_emit(a, r, g, i + 1, h, f);
#endif
#ifdef BWAOPT_BSW_TAIL_PILOT
            if ((i & 7) == 7 && certificate[g].enabled && certificate[g].sealed != ~0u) {
                if (pair8_tail_checkpoint(certificate[g], a, r, i + 1, h, f, g)) {
#ifdef BWAOPT_BSW_TAIL_STATS
                    ++pair8_tail_stats.retired;
#endif
#ifndef BWAOPT_BSW_TAIL_OBSERVER
                    a.done = true;
#endif
                }
            }
#ifdef BWAOPT_BSW_TAIL_OBSERVER
            else if (certificate[g].sealed) {
                pair8_tail_observe(certificate[g], a, pair8_gscore(r, g), 0);
            }
#endif
#endif
        }
    }
    for (int g=0;g<2;++g) {
        auto &a=s[g]; alignas(64) int16_t out[7][32];
        _mm512_store_si512(out[0],a.score); _mm512_store_si512(out[1],a.x); _mm512_store_si512(out[2],a.y);
        _mm512_store_si512(out[3],a.off); _mm512_store_si512(out[4],a.gtle);
        __m512i gs=pair8_widen(r.gs,g);
        gs=_mm512_mask_mov_epi16(_mm512_set1_epi16(-1),__mmask32(r.valid>>(32*g)),gs);
        _mm512_store_si512(out[5],gs);
        for (int l=0;l<32;++l) {
            auto &t=p[g*32+l]; t.score=out[0][l];t.tle=out[1][l];t.qle=out[2][l];
            t.max_off=out[3][l];t.gtle=out[4][l];t.gscore=out[5][l];
        }
    }
}

// Only the existing geometry- and endpoint-eligible dispatch reaches this switch.
template<bool JOINT = false, bool ROW_ENDPOINTS = false>
static inline void pair8_kernel(const int *par, SeqPair *p, const uint8_t *ref, const uint8_t *qer,
                                int w, const Pair8Shape &shape, uint8_t *rs, uint8_t *qs,
                                uint8_t *h, uint8_t *f, uint8_t *hv)
{
#if defined(BWAOPT_BSW_GEOMETRY_PILOT) && defined(BWAOPT_BSW_ROW_ENDPOINTS_PILOT) && defined(BWAOPT_BSW_ROW_RANGE_MASK)
    if constexpr (JOINT && ROW_ENDPOINTS) {
        if (pair8_fresh_fusion_enabled()) {
            pair8_kernel_impl<JOINT, ROW_ENDPOINTS, true>(par, p, ref, qer, w, shape, rs, qs, h, f, hv);
            return;
        }
    }
#endif
    pair8_kernel_impl<JOINT, ROW_ENDPOINTS, false>(par, p, ref, qer, w, shape, rs, qs, h, f, hv);
}
