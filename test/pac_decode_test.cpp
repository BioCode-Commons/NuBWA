// The portable packed-reference decoder against the AVX-512 VBMI decoder (when this host has VBMI) and
// against single-base reads, for every start and end alignment and both orders and strands.
#include "pac_decode.h"

#include <cstdio>
#include <random>
#include <vector>

namespace {

template<bool Descending, bool Complement>
bool check(const std::vector<uint8_t> &pac, int64_t lo, int64_t hi, bool vbmi)
{
    std::vector<uint8_t> scalar(hi - lo + 1, 0xee), vector(hi - lo + 1, 0xee);
    pac_aln::decode_scalar<Descending, Complement>(pac.data(), lo, hi, scalar.data());
    for (int64_t i = 0; i < hi - lo; ++i) {
        const uint8_t want = pac_aln::base(pac.data(), Descending ? hi - 1 - i : lo + i) ^ (Complement ? 3 : 0);
        if (scalar[i] != want) return false;
    }
    if (scalar[hi - lo] != 0xee) return false;
    if (!vbmi) return true;
    pac_aln::decode_vbmi<Descending, Complement>(pac.data(), lo, hi, vector.data());
    return scalar == vector;
}

} // namespace

int main()
{
    const bool vbmi = __builtin_cpu_supports("avx512vbmi") && __builtin_cpu_supports("avx512vl");
    std::mt19937_64 rng(11);
    std::vector<uint8_t> pac(1 << 12);
    for (auto &byte : pac) byte = uint8_t(rng());
    const int64_t bases = int64_t(pac.size()) * 4;
    long cases = 0;
    for (int64_t lo = 0; lo < 260; ++lo) {
        for (int64_t length = 0; length < 300; ++length) {
            const int64_t hi = std::min(bases, lo + length);
            if (!check<false, false>(pac, lo, hi, vbmi) || !check<false, true>(pac, lo, hi, vbmi) ||
                !check<true, false>(pac, lo, hi, vbmi) || !check<true, true>(pac, lo, hi, vbmi)) {
                std::fprintf(stderr, "packed-reference decoders differ for [%ld, %ld)\n", long(lo), long(hi));
                return 1;
            }
            cases += 4;
        }
    }
    std::printf("packed-reference decoders agree on %ld ranges (%s)\n", cases,
                vbmi ? "portable and VBMI" : "portable only; this host lacks AVX-512 VBMI");
    return 0;
}
