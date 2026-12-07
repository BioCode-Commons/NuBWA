#pragma once

// Minimizer index for the exact-read table (BWAOPT_EXACT_TABLE_INDEX=<file>).
//
// For every window of W consecutive 32-mers of the forward reference, the
// window's minimizer (the canonical 32-mer with the smallest mixed hash) is
// stored with its reference position. A read of length L >= W + 31 that
// equals the reference at some position contains all W k-mers of a reference
// window, so the read's own minimum-hash k-mer is a stored minimizer, and its
// position gives the read's candidate position. The candidate is accepted
// only after the read's bases are compared with the reference there; the
// index never decides anything else.
//
// File: Header, then 2^bits slots. A slot with key k holds the position of a
// minimizer with canonical key k, or MULTI when the key occurs at more than
// one minimizer position (then the read is not resolved through the index).
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

namespace exact_minindex {

constexpr int K = 32;
constexpr int W = 119;   // 150 - 32 + 1: one full window in a 150 bp read
constexpr uint32_t EMPTY = 0xffffffffu;
constexpr uint32_t MULTI = 0xfffffffeu;

struct Header {
    char magic[8];       // "XTMINI1"
    uint32_t k, w, bits, pad;
    uint64_t l_pac, entries;
    char pac_hash[24];
};

struct Slot {
    uint64_t key;        // canonical 32-mer, 2 bits per base, first base highest
    uint32_t pos;        // forward position of the minimizer, EMPTY or MULTI
    uint32_t forward;    // 1 if the reference k-mer at pos is the canonical one
};

inline uint64_t mix(uint64_t x)
{
    x ^= x >> 31; x *= 0x7fb5d329728ea185ULL;
    x ^= x >> 27; x *= 0x81dadef4bc2dd44dULL;
    x ^= x >> 33;
    return x;
}

inline uint64_t revcomp(uint64_t x)
{
    x = ~x;
    x = ((x >> 2) & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2);
    x = ((x >> 4) & 0x0f0f0f0f0f0f0f0fULL) | ((x & 0x0f0f0f0f0f0f0f0fULL) << 4);
    return __builtin_bswap64(x);
}

inline uint64_t slot_of(uint64_t key, uint32_t bits) { return mix(key ^ 0x51ed270b2a5d1c3fULL) >> (64 - bits); }

// 64-bit hash of the packed reference bases (the .pac contents up to l_pac).
inline std::string pac_hash(const uint8_t *pac, int64_t l_pac)
{
    uint64_t h = 0x9e3779b97f4a7c15ULL ^ (uint64_t)l_pac;
    const int64_t full = l_pac >> 2;
    int64_t i = 0;
    for (; i + 8 <= full; i += 8) {
        uint64_t word;
        memcpy(&word, pac + i, 8);
        h = (h ^ word) * 0x100000001b3ULL;
        h ^= h >> 29;
    }
    for (; i < full; ++i) h = ((h ^ pac[i]) * 0x100000001b3ULL) ^ (h >> 29);
    if (l_pac & 3) h = ((h ^ (pac[full] & (0xff << (8 - 2 * (l_pac & 3))))) * 0x100000001b3ULL) ^ (h >> 29);
    char buf[17];
    snprintf(buf, sizeof buf, "%016llx", (unsigned long long)h);
    return buf;
}

inline int pac_base(const uint8_t *pac, int64_t pos) { return (pac[pos >> 2] >> ((~pos & 3) << 1)) & 3; }

}  // namespace exact_minindex
