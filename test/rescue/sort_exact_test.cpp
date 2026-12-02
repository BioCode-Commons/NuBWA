// ksx::introsort (src/ksort_exact.h) must produce exactly the permutation of
// klib's ks_introsort (src/ksort.h), including the order of equal keys and the
// combsort fallback at the depth limit.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <random>
#define KSX_TEST_HOOKS
#include "ksort.h"
#include "ksort_exact.h"
long ksx::combsort_calls = 0;

typedef struct { int64_t key; int64_t key2; int id; char pad[100]; } rec_t;
#define rlt(a, b) ((a).key < (b).key || ((a).key == (b).key && (a).key2 > (b).key2))
KSORT_INIT(rec, rec_t, rlt)
struct px { int64_t key, key2; int idx; };

static int check(rec_t *a, px *k, int n, const char *what, long it) {
    ks_introsort(rec, n, a);
    ksx::introsort((size_t)n, k, [](const px &x, const px &y) { return rlt(x, y); });
    for (int i = 0; i < n; ++i)
        if (a[i].id != k[i].idx) { printf("FAIL %s it=%ld n=%d i=%d\n", what, it, n, i); return 1; }
    return 0;
}

int main() {
    std::mt19937_64 rng(12345);
    static rec_t a[5000]; static px k[5000];
    for (long it = 0; it < 300000; ++it) {
        int n = (it % 7 == 0) ? (int)(rng() % 2000) : (int)(rng() % 300);
        int range = 1 + rng() % (1 + (rng() % 3 == 0 ? 3 : 1000));
        int pattern = rng() % 4;
        for (int i = 0; i < n; ++i) {
            int64_t v = rng() % range;
            if (pattern == 1) v = i / (1 + rng() % 3);   // nearly sorted with ties
            if (pattern == 2) v = n - i + (rng() % 2);   // reversed
            if (pattern == 3) v = i % 5;                 // many ties, periodic
            a[i].key = v; a[i].key2 = rng() % 3; a[i].id = i;
            k[i].key = a[i].key; k[i].key2 = a[i].key2; k[i].idx = i;
        }
        if (check(a, k, n, "random", it)) return 1;
    }
    long before = ksx::combsort_calls;
    // adversarial inputs (organ pipe / short period): reach the depth-limit combsort fallback
    for (long it = 0; it < 3000; ++it) {
        int n = 17 + rng() % 4000;
        for (int i = 0; i < n; ++i) {
            int64_t v = (i < n/2) ? i : n - i; if (it % 2) v = (i * 7919) % 13;
            a[i].key = v; a[i].key2 = 0; a[i].id = i; k[i].key = v; k[i].key2 = 0; k[i].idx = i;
        }
        if (check(a, k, n, "adversarial", it)) return 1;
    }
    // median-of-3 killer style input: guarantees deep recursion
    for (int n : {64, 257, 1000, 4096}) {
        for (int i = 0; i < n; ++i) { int64_t v = (i & 1) ? i : n - i; v %= 7; a[i].key = v; a[i].key2 = i % 2; a[i].id = i; k[i].key = v; k[i].key2 = i % 2; k[i].idx = i; }
        if (check(a, k, n, "killer", n)) return 1;
    }
    long comb = ksx::combsort_calls - before;
    if (comb <= 0) { printf("FAIL combsort fallback never reached\n"); return 1; }
    printf("sort_exact_test OK (combsort fallback reached %ld times)\n", comb);
    return 0;
}
