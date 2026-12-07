// bwa_gen_cigar2 exact fast path against the stock code. Build against a tree compiled with
// -DBWAOPT_CIGAR_EXACT_AUDIT and run with BWAOPT_CIGAR_EXACT=1: every fast-path call is
// recomputed by the stock code and compared byte for byte (the process exits on a difference).
// Cases: both strands, exact copies, one or more mismatches, N in the query, lengths 1-300,
// the first and last reference positions, and non-uniform diagonals (fast path not taken).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>
#include "bwa.h"
#include "bntseq.h"
#include "macro.h"
#include "profiling.h"

uint64_t prof[LIM_R];
tprof_row tprof[LIM_R];

int main(int argc, char **argv)
{
    const long N = argc > 1 ? atol(argv[1]) : 200000;
    std::mt19937_64 g(42);
    const int64_t l_pac = 200003;
    std::vector<uint8_t> pac((l_pac + 3) / 4, 0);
    for (int64_t i = 0; i < l_pac; ++i) pac[i >> 2] |= uint8_t(g() & 3) << ((~i & 3) << 1);
    int8_t mat[25], odd[25];
    bwa_fill_scmat(1, 4, mat);
    memcpy(odd, mat, sizeof odd); odd[6] = 2;
    long calls = 0, exact = 0;
    for (long it = 0; it < N; ++it) {
        const int len = 1 + int(g() % 300);
        int64_t rb = int64_t(g() % uint64_t(2 * l_pac - len));
        if (it % 50 == 0) rb = 0;
        if (it % 50 == 1) rb = l_pac - len;
        if (it % 50 == 2) rb = l_pac;
        if (it % 50 == 3) rb = 2 * l_pac - len;
        const int64_t re = rb + len;
        if (rb < l_pac && re > l_pac) continue;
        int64_t rlen;
        uint8_t *ref = bns_get_seq(l_pac, pac.data(), rb, re, &rlen);
        std::vector<uint8_t> q(ref, ref + rlen);
        free(ref);
        const int kind = int(g() % 4);
        if (kind == 1) q[g() % q.size()] ^= 1 + g() % 3 & 3;
        if (kind == 2) q[g() % q.size()] = 4;
        if (kind == 3) for (int k = 0; k < 3; ++k) q[g() % q.size()] = uint8_t(g() % 5);
        int score, n_cigar, NM;
        uint32_t *c = bwa_gen_cigar2(it % 10 == 9 ? odd : mat, 6, 1, 6, 1, 0, l_pac, pac.data(), len, q.data(),
                                     rb, re, &score, &n_cigar, &NM);
        free(c);
        ++calls; exact += kind == 0;
    }
    // The audit build reports its comparison count at exit; require that it ran.
    const char *e = getenv("BWAOPT_CIGAR_EXACT");
    if (!e || strcmp(e, "1")) { fprintf(stderr, "run with BWAOPT_CIGAR_EXACT=1\n"); return 2; }
    printf("calls %ld (exact copies %ld); fast-path calls are compared by the audit (count on stderr at exit)\n", calls, exact);
    return 0;
}
