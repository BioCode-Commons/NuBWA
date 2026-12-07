#include "cigar_antidiagonal.h"

#include <algorithm>
#include <cstdlib>
#include <immintrin.h>

namespace cigar_antidiagonal {

#include "stock_push.inc"

int score_directions(int qlen, const uint8_t *query, int tlen, const uint8_t *target,
                     int width, uint8_t *directions, uint8_t padding)
{
    alignas(32) uint8_t query_storage[max_length + 2 * vector_lanes];
    alignas(32) uint8_t target_storage[max_length + 2 * vector_lanes];
    uint8_t *const q = query_storage + vector_lanes;
    uint8_t *const reversed_t = target_storage + vector_lanes;
    std::memset(query_storage, padding, vector_lanes);
    std::memset(target_storage, padding, vector_lanes);
    std::memset(q + qlen, padding, vector_lanes);
    std::memset(reversed_t + tlen, padding, vector_lanes);
    std::memcpy(q, query, qlen);
    std::reverse_copy(target, target + tlen, reversed_t);

    const __m512i infinity = _mm512_set1_epi16(-16384);
    const __m512i one = _mm512_set1_epi16(1);
    const __m512i two = _mm512_set1_epi16(2);
    const __m512i four = _mm512_set1_epi16(4);
    const __m512i gap_open = _mm512_set1_epi16(7);
    const __m512i f_bit = _mm512_set1_epi16(32);
    const __m512i mismatch = _mm512_set1_epi16(-4);
    const __m512i ambiguity = _mm512_set1_epi16(-1);
    // _mm512_set_epi16 needs GCC 9; the same constant, element 0 first.
    alignas(64) static const int16_t previous_lanes[32] = {
        -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14,
        15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30};
    const __m512i previous_lane = _mm512_load_si512(previous_lanes);
    const __m512i next_lane = _mm512_add_epi16(previous_lane, two);

    __m512i h_two = infinity, h_one = infinity, e_next = infinity, f_next = infinity;
    const int last = qlen + tlen - 2;
    const int stride = width + 1;
    for (int diagonal = 0; diagonal <= last; ++diagonal, directions += stride) {
        const int parity = (diagonal + width) & 1;
        const int j0 = (diagonal - width + parity) / 2;
        const int i0 = diagonal - j0;
        const int begin = std::max(std::max(0, -j0), i0 - tlen + 1);
        const int end = std::min(std::min(stride - parity, qlen - j0), i0 + 1);
        const __mmask32 live = ((uint64_t{1} << end) - 1) ^ ((uint64_t{1} << begin) - 1);

        if (diagonal <= width) {
            // The diagonal predecessor at i=0 or j=0 is on a stock axis.
            // At diagonal 0 these two positions coincide at H(-1,-1).
            const __mmask32 axes = (uint32_t{1} << i0) | (uint32_t{1} << -j0);
            h_two = _mm512_mask_set1_epi16(h_two, axes, diagonal ? -6 - diagonal : 0);
        }
        const __m512i q_bases = _mm512_cvtepu8_epi16(
            _mm256_loadu_si256(reinterpret_cast<const __m256i *>(q + j0)));
        const __m512i t_bases = _mm512_cvtepu8_epi16(
            _mm256_loadu_si256(reinterpret_cast<const __m256i *>(reversed_t + tlen - 1 - i0)));
        const __mmask32 equal = _mm512_cmpeq_epi16_mask(q_bases, t_bases);
        const __mmask32 has_n = _mm512_test_epi16_mask(_mm512_or_si512(q_bases, t_bases), four);
        const __m512i substitution = _mm512_mask_mov_epi16(
            _mm512_mask_blend_epi16(equal, mismatch, one), has_n, ambiguity);
        const __m512i m = _mm512_add_epi16(h_two, substitution);

        __m512i e = e_next, f = f_next;
        // A permute wraps at a vector edge. E's wrapped destination is dead and
        // F's wrapped source was the dead last lane of the preceding odd parity.
        if (parity)
            e = _mm512_permutexvar_epi16(next_lane, e);
        else
            f = _mm512_permutexvar_epi16(previous_lane, f);

        const __m512i me = _mm512_max_epi16(m, e);
        const __mmask32 from_e = _mm512_cmpgt_epi16_mask(e, m);
        const __mmask32 from_f = _mm512_cmpgt_epi16_mask(f, me);
        __m512i direction = _mm512_maskz_set1_epi16(from_e, 1);
        direction = _mm512_mask_set1_epi16(direction, from_f, 2);
        const __m512i opened = _mm512_sub_epi16(m, gap_open);
        const __m512i extended_e = _mm512_sub_epi16(e, one);
        const __m512i extended_f = _mm512_sub_epi16(f, one);
        const __mmask32 extend_e = _mm512_cmpgt_epi16_mask(extended_e, opened);
        const __mmask32 extend_f = _mm512_cmpgt_epi16_mask(extended_f, opened);
        direction = _mm512_mask_add_epi16(direction, extend_e, direction, four);
        direction = _mm512_mask_add_epi16(direction, extend_f, direction, f_bit);

        h_two = h_one;
        h_one = _mm512_mask_max_epi16(infinity, live, me, f);
        e_next = _mm512_mask_max_epi16(infinity, live, extended_e, opened);
        f_next = _mm512_mask_max_epi16(infinity, live, extended_f, opened);
        // Store 32 bytes. A later diagonal overwrites the excess beyond stride.
        _mm512_mask_cvtepi16_storeu_epi8(directions, UINT32_MAX, direction);
    }

    alignas(64) int16_t endpoint[vector_lanes];
    _mm512_store_si512(endpoint, h_one);
    return endpoint[(qlen - tlen + width) / 2];
}

int vector_global2(int qlen, const uint8_t *query, int tlen, const uint8_t *target,
                   int w, int *n_cigar_, uint32_t **cigar_)
{
    uint8_t z[(2 * max_length - 1) * vector_lanes + trace_padding];
    const int score = score_directions(qlen, query, tlen, target, w, z, 0);
    int i, k;
#include "stock_antidiagonal_traceback.inc"
    return score;
}

} // namespace cigar_antidiagonal
