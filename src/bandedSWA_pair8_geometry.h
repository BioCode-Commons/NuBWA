#include <type_traits>
#pragma once

// Included from bandedSWA_pair8.h after Pair8Half and Pair8Row are defined.
struct Pair8Edges {
    __m512i first = _mm512_set1_epi8(-1);
    __m512i last = _mm512_setzero_si512();
};

struct Pair8RowEdges : Pair8Edges {
    __m512i mx = _mm512_setzero_si512(), yy = _mm512_setzero_si512(), low;
};

template<bool BOTH, class Edges>
static inline void pair8_observe_edges(Edges &edges, const uint8_t *h, const uint8_t *f,
                                      int begin, int end, __mmask64 active)
{
    for (int j = begin; j < end; ++j) {
        const __m512i hv = _mm512_load_si512(h + 64*j);
        const __m512i filled = _mm512_or_si512(hv, _mm512_load_si512(f + 64*j));
        __mmask64 occupied = _mm512_test_epi8_mask(filled, filled);
        if constexpr (!BOTH) occupied &= active;
        const __m512i coordinate = _mm512_set1_epi8(j);
        if constexpr (std::is_same_v<Edges, Pair8RowEdges>) {
            // H[j] is the fresh cell result to the right of the lower bound.
            // The recurrence already zeros cells beyond the lane's tail.
            __mmask64 valid = _mm512_cmpgt_epu8_mask(coordinate, edges.low);
            if constexpr (!BOTH) valid &= active;
            const __mmask64 take = _mm512_mask_cmpge_epu8_mask(valid, hv, edges.mx);
            edges.mx = _mm512_mask_max_epu8(edges.mx, valid, edges.mx, hv);
            edges.yy = _mm512_mask_mov_epi8(edges.yy, take, coordinate);
        }
        edges.first = _mm512_mask_min_epu8(edges.first, occupied, edges.first, coordinate);
        edges.last = _mm512_mask_mov_epi8(edges.last, occupied, coordinate);
    }
}

template<class Edges = Pair8Edges>
static inline Edges pair8_joint_edges(const Pair8Half (&s)[2], const Pair8Row &row,
                                      const uint8_t *h, const uint8_t *f)
{
    Edges edges;
    __mmask64 scan = ~uint64_t(0);
    if constexpr (std::is_same_v<Edges, Pair8RowEdges>) {
        const __m512i begin = pair8_join(_mm256_set1_epi8(s[0].beg), _mm256_set1_epi8(s[1].beg));
        edges.low = _mm512_max_epu8(row.head, begin);
    } else {
        scan = _mm512_test_epi8_mask(row.mx, row.mx);
    }
    const bool zero = !s[0].done && s[0].beg < s[0].end && uint32_t(scan);
    const bool one = !s[1].done && s[1].beg < s[1].end && (scan >> 32);
    if (zero && one) {
        const int a = s[0].beg <= s[1].beg ? 0 : 1;
        const int b = 1 - a;
        const int a_end = s[a].end + 1, b_end = s[b].end + 1;
        pair8_observe_edges<false>(edges, h, f, s[a].beg, std::min(a_end, s[b].beg), pair8_mask(~0u,a));
        pair8_observe_edges<true>(edges, h, f, s[b].beg, std::min(a_end,b_end), ~0ULL);
        const int last = a_end > b_end ? a : b;
        pair8_observe_edges<false>(edges, h, f, std::max(s[b].beg,std::min(a_end,b_end)),
                                  std::max(a_end,b_end), pair8_mask(~0u,last));
    } else if (zero || one) {
        const int g = zero ? 0 : 1;
        pair8_observe_edges<false>(edges, h, f, s[g].beg, s[g].end+1, pair8_mask(~0u,g));
    }
    return edges;
}

static inline void pair8_merge_exterior(__m512i &first, __m512i &last, const Pair8Half &s,
                                       const uint8_t *h, const uint8_t *f, int half, int begin, int end)
{
    for (int j=begin; j<end; ++j) {
        const __mmask32 positive = pair8_nz(h, f, j, half) & s.live;
        const __m512i pos = _mm512_set1_epi16(j);
        first = _mm512_mask_min_epi16(first, positive, first, pos);
        last = _mm512_mask_max_epi16(last, positive, last, pos);
    }
}

// These reductions use all 32 sixteen-bit coordinates, not 16 packed dwords.
static inline int pair8_reduce_min_coord(__m512i values)
{
    const __m256i fold = _mm256_min_epu16(_mm512_castsi512_si256(values), _mm512_extracti64x4_epi64(values,1));
    return _mm_extract_epi16(_mm_minpos_epu16(_mm_min_epu16(_mm256_castsi256_si128(fold),
                                                            _mm256_extracti128_si256(fold,1))),0);
}
static inline int pair8_reduce_max_coord(__m512i values)
{
    return 255 - pair8_reduce_min_coord(_mm512_sub_epi16(_mm512_set1_epi16(255), values));
}

static inline void pair8_apply_edges(Pair8Half &s, const Pair8Edges &edges,
                                    const uint8_t *h, const uint8_t *f, int half)
{
    const __m512i fresh_left = pair8_widen(edges.first, half);
    const __m512i fresh_right = pair8_widen(edges.last, half);
    const int left = std::min(pair8_reduce_min_coord(fresh_left), s.end);
    if (left != s.beg) s.nbeg = left - 1;
    const __mmask32 found = _mm512_cmpneq_epi16_mask(fresh_left, _mm512_set1_epi16(255));
    const int right = found ? pair8_reduce_max_coord(fresh_right) : s.beg - 1;
    s.nend = std::min(right + 2, s.nc);

    const __m512i begin = _mm512_set1_epi16(s.nbeg);
    const __m512i end = _mm512_set1_epi16(s.nend);
    __m512i first = _mm512_min_epi16(fresh_left, end);
    __m512i last = _mm512_mask_mov_epi16(_mm512_set1_epi16(s.nbeg - 1), found, fresh_right);
    pair8_merge_exterior(first,last,s,h,f,half,s.nbeg,std::min(s.beg,s.nend+1));
    pair8_merge_exterior(first,last,s,h,f,half,std::max(s.end+1,s.nbeg),s.nend+1);

    s.head = _mm512_mask_mov_epi16(s.head, s.live & _mm512_cmpgt_epi16_mask(first,begin), first);
    const __m512i edge = _mm512_mask_mov_epi16(s.tail, s.live & _mm512_cmplt_epi16_mask(last,end),last);
    s.tail = _mm512_min_epi16(_mm512_add_epi16(edge,_mm512_set1_epi16(2)),s.qlen);
}

static inline void pair8_flush_block(Pair8Row &row)
{
    const __mmask64 positive = _mm512_test_epi8_mask(row.block_max, row.block_max);
    const __mmask64 replace = _mm512_mask_cmpge_epu8_mask(positive, row.block_max, row.mx);
    row.winning_block = _mm512_mask_set1_epi8(row.winning_block, replace, row.block_index);
    row.mx = _mm512_max_epu8(row.mx, row.block_max);
    row.block_max = _mm512_setzero_si512();
}

static inline __m512i pair8_recover_yy(const Pair8Row &row, const Pair8Half (&s)[2],
                                     const uint8_t *h, __mmask64 need)
{
    __m512i endpoint = _mm512_setzero_si512();
    if (!need) return endpoint;
    alignas(64) uint8_t blocks[64];
    _mm512_store_si512(blocks, row.winning_block);
    const int final_column = std::max(s[0].end, s[1].end) - 1;
    while (need) {
        const int block = blocks[__builtin_ctzll(need)];
        __mmask64 pending = need & _mm512_cmpeq_epi8_mask(row.winning_block, _mm512_set1_epi8(block));
        need &= ~pending;
        for (int j = std::min(final_column, block * 8 + 7); j >= block * 8 && pending; --j) {
            __mmask64 active = 0;
            for (int g=0; g<2; ++g)
                if (!s[g].done && j >= s[g].beg && j < s[g].end) active |= pair8_mask(~0u,g);
            const __m512i jv = _mm512_set1_epi8(j);
            const __m512i j1 = _mm512_set1_epi8(j+1);
            const __mmask64 valid = pending & active & _mm512_cmple_epu8_mask(row.head,jv)
                                                       & _mm512_cmple_epu8_mask(j1,row.tail);
            if (!valid) continue;
            const __mmask64 hit = _mm512_mask_cmpeq_epi8_mask(valid, _mm512_load_si512(h+64*(j+1)),row.mx);
            endpoint = _mm512_mask_mov_epi8(endpoint, hit, j1);
            pending &= ~hit;
        }
        if (pending) abort();
    }
    return endpoint;
}
