#pragma once

#include <cstdlib>
#include "env_default.h"
#include <immintrin.h>
#include "cpu_test.h"
#include "rescue_util.h"

namespace packed_pac {

inline constexpr int minimum_span = 67;  // 64 vector bases and at most three scalar head bases.

inline bool has_vbmi()
{
    return !cpu_test::no_icelake_extensions() && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw")
        && __builtin_cpu_supports("avx512vbmi");
}

inline bool requested()
{
    static const bool enabled = [] {
        return env_default_on("BWAOPT_PACKED_PAC_DECODE") && has_vbmi();
    }();
    return enabled;
}

__attribute__((target("avx512f,avx512bw,avx512vbmi"), noinline))
inline int64_t decode_vbmi(int64_t l_pac, const uint8_t *pac, int64_t beg, int64_t end,
                           uint8_t *dst)
{
    static const rescue_pac_lut lookup;
    if (end < beg) {
        const int64_t previous_beg = beg;
        beg = end;
        end = previous_beg;
    }
    const int64_t twice_pac = l_pac << 1;
    if (end > twice_pac) end = twice_pac;
    if (beg < 0) beg = 0;
    if (!(beg >= l_pac || end <= l_pac)) return INT64_MIN;
    const int64_t len = end - beg;
    const __m512i mask = _mm512_set1_epi8(3);
    int64_t l = 0;
    if (beg >= l_pac) {
        const __m128i reverse = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8,
                                             7, 6, 5, 4, 3, 2, 1, 0);
        const __m512i offsets = _mm512_set1_epi64(0x2624222006040200);
        int64_t k = twice_pac - 1 - beg;
        const int64_t kstop = twice_pac - 1 - end;
        for (; k > kstop && (k & 3) != 3; --k)
            dst[l++] = 3 - ((pac[k >> 2] >> ((~k & 3) << 1)) & 3);
        for (; k - 63 > kstop; k -= 64, l += 64) {
            const __m128i bytes = _mm_loadu_si128(reinterpret_cast<const __m128i *>(
                pac + (k >> 2) - 15));
            const __m512i widened = _mm512_cvtepu8_epi32(_mm_shuffle_epi8(bytes, reverse));
            const __m512i shifted = _mm512_multishift_epi64_epi8(offsets, widened);
            _mm512_storeu_si512(dst + l, _mm512_andnot_si512(shifted, mask));
        }
        for (; k - 3 > kstop; k -= 4, l += 4)
            memcpy(dst + l, &lookup.rev[pac[k >> 2]], 4);
        for (; k > kstop; --k)
            dst[l++] = 3 - ((pac[k >> 2] >> ((~k & 3) << 1)) & 3);
    } else {
        const __m512i offsets = _mm512_set1_epi64(0x2022242600020406);
        int64_t k = beg;
        for (; k < end && (k & 3) != 0; ++k)
            dst[l++] = (pac[k >> 2] >> ((~k & 3) << 1)) & 3;
        for (; k + 64 <= end; k += 64, l += 64) {
            const __m128i bytes = _mm_loadu_si128(reinterpret_cast<const __m128i *>(pac + (k >> 2)));
            // Two packed bytes occupy bits 0..7 and 32..39 in every widened qword.
            const __m512i widened = _mm512_cvtepu8_epi32(bytes);
            const __m512i shifted = _mm512_multishift_epi64_epi8(offsets, widened);
            _mm512_storeu_si512(dst + l, _mm512_and_si512(shifted, mask));
        }
        for (; k + 4 <= end; k += 4, l += 4)
            memcpy(dst + l, &lookup.fwd[pac[k >> 2]], 4);
        for (; k < end; ++k)
            dst[l++] = (pac[k >> 2] >> ((~k & 3) << 1)) & 3;
    }
    assert(l == (len > 0 ? len : 0));
    return len;
}

} // namespace packed_pac
