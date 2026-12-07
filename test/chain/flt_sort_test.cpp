// Checks that sorting (w, idx) proxy keys with ksx::introsort permutes exactly like
// ks_introsort(mem_flt) on the full chains, including ties.
// Build after libbwa.a: g++-15 -std=c++17 -O2 -mavx512bw -fpermissive -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0
//   -DSAIS=1 -Isrc -Iext/safestringlib/include test/chain/flt_sort_test.cpp -L. -lbwa -Lext/safestringlib
//   -lsafestring -lz -lpthread -lm -o flt_sort_test   (the same for the other tests in test/chain)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <cassert>
#include "ksort.h"
#include "ksort_exact.h"

typedef struct { int seqid, cseed, n, m, first, rid; unsigned w:29, kept:2, is_alt:1; float frac_rep; long pos; void *seeds; } chain_t;
#define flt_lt(a, b) ((a).w > (b).w)
KSORT_INIT(mem_flt, chain_t, flt_lt)
typedef struct { int w; int idx; } key_t_;

int main()
{
    srand(12345);
    long tests = 0;
    for (int iter = 0; iter < 200000; ++iter) {
        int n = iter < 3000 ? iter % 60 : rand() % (iter % 50 == 0 ? 3000 : 120);
        int range = 1 + rand() % (iter % 3 == 0 ? 4 : 400);   // small range => many ties
        std::vector<chain_t> a(n), b;
        for (int i = 0; i < n; ++i) { memset(&a[i], 0, sizeof(chain_t)); a[i].w = rand() % range; a[i].pos = i; }
        if (iter % 7 == 0) for (int i = 0; i < n; ++i) a[i].w = (i * 13) % range; // structured inputs
        if (iter % 11 == 0) for (int i = 0; i < n; ++i) a[i].w = i % 2 ? i : n - i;
        b = a;
        ks_introsort(mem_flt, n, a.data());
        std::vector<key_t_> k(n);
        for (int i = 0; i < n; ++i) { k[i].w = (int) b[i].w; k[i].idx = i; }
        ksx::introsort((size_t) n, k.data(), [](const key_t_ &x, const key_t_ &y) { return x.w > y.w; });
        for (int i = 0; i < n; ++i)
            if (a[i].pos != b[k[i].idx].pos) { printf("MISMATCH iter %d n %d i %d\n", iter, n, i); return 1; }
        ++tests;
    }
    printf("flt_sort_test OK (%ld cases)\n", tests);
    return 0;
}
