#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <immintrin.h>
#include "cpu_test.h"

namespace pac_aln {

// AVX-512 VBMI and VL: the vector decoder.
inline bool available()
{
    static const bool vbmi = !cpu_test::no_icelake_extensions() &&
        __builtin_cpu_supports("avx512vbmi") && __builtin_cpu_supports("avx512vl");
    return vbmi;
}

inline uint8_t base(const uint8_t *pac, int64_t pos)
{
    return (pac[pos / 4] >> (6 - 2 * (pos % 4))) & 3;
}

template<bool Descending, bool Complement>
__attribute__((target("avx512f,avx512bw,avx512vl,avx512vbmi")))
inline void decode_vbmi(const uint8_t *pac, int64_t lo, int64_t hi, uint8_t *out)
{
    while (lo < hi && (Descending ? hi : lo) % 4 != 0) {
        *out++ = base(pac, Descending ? --hi : lo++) ^ (Complement ? 3 : 0);
    }

    constexpr uint64_t shifts = Descending ? 0x2624222006040200ULL : 0x2022242600020406ULL;
    const __m128i reverse = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    while (hi - lo >= 64) {
        const auto block = Descending ? (hi -= 64) : lo;
        const __m128i packed = _mm_loadu_si128(reinterpret_cast<const __m128i *>(pac + block / 4));
        const __m512i spread = _mm512_cvtepu8_epi32(Descending ? _mm_shuffle_epi8(packed, reverse) : packed);
        const __m512i values = _mm512_multishift_epi64_epi8(_mm512_set1_epi64(shifts), spread);
        const __m512i masked = _mm512_and_si512(values, _mm512_set1_epi8(3));
        _mm512_storeu_si512(out, Complement ? _mm512_xor_si512(masked, _mm512_set1_epi8(3)) : masked);
        out += 64;
        if (!Descending) lo += 64;
    }
    while (hi - lo >= 16) {
        const auto block = Descending ? (hi -= 16) : lo;
        uint32_t word;
        std::memcpy(&word, pac + block / 4, sizeof(word));
        if (Descending) word = __builtin_bswap32(word);
        const __m128i spread = _mm_cvtepu8_epi32(_mm_cvtsi32_si128(word));
        const __m128i values = _mm_multishift_epi64_epi8(_mm_set1_epi64x(shifts), spread);
        const __m128i masked = _mm_and_si128(values, _mm_set1_epi8(3));
        _mm_storeu_si128(reinterpret_cast<__m128i *>(out),
                         Complement ? _mm_xor_si128(masked, _mm_set1_epi8(3)) : masked);
        out += 16;
        if (!Descending) lo += 16;
    }
    while (hi - lo >= 4) {
        const auto block = Descending ? (hi -= 4) : lo;
        const uint32_t byte = pac[block / 4] ^ (Complement ? 255 : 0);
        const uint32_t word = ((byte & 0xc0) >> 6) | ((byte & 0x30) << 4)
                            | ((byte & 0x0c) << 14) | ((byte & 0x03) << 24);
        const uint32_t ordered = Descending ? __builtin_bswap32(word) : word;
        std::memcpy(out, &ordered, sizeof(ordered));
        out += 4;
        if (!Descending) lo += 4;
    }
    while (lo < hi) {
        *out++ = base(pac, Descending ? --hi : lo++) ^ (Complement ? 3 : 0);
    }
}

// The same bases without vector instructions.
template<bool Descending, bool Complement>
inline void decode_scalar(const uint8_t *pac, int64_t lo, int64_t hi, uint8_t *out)
{
    for (int64_t i = 0, n = hi - lo; i < n; ++i)
        out[i] = base(pac, Descending ? hi - 1 - i : lo + i) ^ (Complement ? 3 : 0);
}

// Bases [lo, hi) of the packed reference, in ascending order or (Descending) from hi - 1 down to lo, each
// complemented when Complement. Uses VBMI only where the CPU has it.
template<bool Descending, bool Complement>
inline void decode(const uint8_t *pac, int64_t lo, int64_t hi, uint8_t *out)
{
    if (available()) decode_vbmi<Descending, Complement>(pac, lo, hi, out);
    else decode_scalar<Descending, Complement>(pac, lo, hi, out);
}

template<bool ReverseOutput>
inline bool extract(const uint8_t *pac, int64_t n, int64_t lo, int64_t hi, uint8_t *out)
{
    if (lo < 0 || lo > hi || hi > 2 * n || (lo < n && hi > n)) return false;
    if (hi <= n) decode<ReverseOutput, false>(pac, lo, hi, out);
    else decode<!ReverseOutput, true>(pac, 2 * n - hi, 2 * n - lo, out);
    return true;
}

template<bool Reverse>
inline void fill(const uint8_t *pac, int64_t bases, int64_t lo, int64_t hi, uint8_t *output)
{
    if (!extract<Reverse>(pac, bases, lo, hi, output)) std::abort();
}

inline void prefetch_span(const uint8_t *pac, int64_t n, int64_t lo, int64_t hi)
{
    if (lo < n && lo < hi) {
        _mm_prefetch(pac + lo / 4, _MM_HINT_T0);
        _mm_prefetch(pac + (std::min(hi, n) - 1) / 4, _MM_HINT_T0);
    }
    if (hi > n && lo < hi) {
        _mm_prefetch(pac + (2 * n - hi) / 4, _MM_HINT_T0);
        _mm_prefetch(pac + (2 * n - std::max(lo, n) - 1) / 4, _MM_HINT_T0);
    }
}

inline void decode_span(const uint8_t *pac, int64_t n, int64_t lo, int64_t hi, uint8_t *out)
{
    if (lo < n && hi > n) {
        decode<false, false>(pac, lo, n, out);
        decode<true, true>(pac, 2 * n - hi, n, out + (n - lo));
    } else {
        extract<false>(pac, n, lo, hi, out);
    }
}

} // namespace pac_aln
