#pragma once

#include <cstdlib>
#include "env_default.h"
#include <cstring>
#ifdef __AVX512BW__
#include <immintrin.h>
#endif

namespace sam_vector_fields {

inline bool enabled()
{
#ifdef __AVX512BW__
    static const bool on = [] {
        return env_default_on("BWAOPT_SAM_VECTOR_FIELDS");
    }();
    return on;
#else
    return false;
#endif
}

template<bool Reverse, bool Sequence>
inline void copy(char *dst, const char *source, int length)
{
    if (length <= 0) return;
    if constexpr (!Reverse && !Sequence) {
        std::memcpy(dst, source, static_cast<size_t>(length));
        return;
    }

    constexpr const char *alphabet = Reverse ? "TGCAN" : "ACGTN";
    const char *pos = Reverse ? source + length : source;
#ifdef __AVX512BW__
    const __m128i lut = _mm_setr_epi8(alphabet[0], alphabet[1], alphabet[2], alphabet[3], alphabet[4],
                                     0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
    const __m128i reverse = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);

    while (length >= 64) {
        if constexpr (Reverse) pos -= 64;
        __m512i bytes = _mm512_loadu_si512(pos);
        if constexpr (Reverse) {
            bytes = _mm512_shuffle_epi8(bytes, _mm512_broadcast_i32x4(reverse));
            bytes = _mm512_shuffle_i64x2(bytes, bytes, 0x1b);
        } else {
            pos += 64;
        }
        if constexpr (Sequence) bytes = _mm512_shuffle_epi8(_mm512_broadcast_i32x4(lut), bytes);
        _mm512_storeu_si512(dst, bytes);
        dst += 64;
        length -= 64;
    }
    while (length >= 16) {
        if constexpr (Reverse) pos -= 16;
        __m128i bytes = _mm_loadu_si128(reinterpret_cast<const __m128i *>(pos));
        if constexpr (Reverse) bytes = _mm_shuffle_epi8(bytes, reverse);
        else pos += 16;
        if constexpr (Sequence) bytes = _mm_shuffle_epi8(lut, bytes);
        _mm_storeu_si128(reinterpret_cast<__m128i *>(dst), bytes);
        dst += 16;
        length -= 16;
    }
#endif
    for (int i = 0; i < length; ++i) {
        const char byte = Reverse ? *--pos : *pos++;
        *dst++ = Sequence ? alphabet[static_cast<unsigned char>(byte)] : byte;
    }
}

} // namespace sam_vector_fields
