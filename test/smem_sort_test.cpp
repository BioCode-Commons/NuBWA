/* Unit test: FMI_search::sortSMEMsFast against the stock SMEM sort
 * (qsort with compare_smem, then ks_introsort(intv_lt1) per read, exactly as
 * in mem_collect_smem).
 *
 * build (from the repository root, after building libbwa.a):
 *   g++ -O2 -mavx512bw -Isrc test/smem_sort_test.cpp -L. -lbwa \
 *       ext/safestringlib/libsafestring.a -lz -lpthread -o smem_sort_test
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <vector>
#include <random>
#include "FMI_search.h"
#include "ksort.h"

int compare_smem(const void *a, const void *b);  // FMI_search.cpp

#define intv_lt1(a, b) ((((uint64_t)(a).m) <<32 | ((uint64_t)(a).n)) < (((uint64_t)(b).m) <<32 | ((uint64_t)(b).n)))
KSORT_INIT(mem_intv1, SMEM, intv_lt1)

static void stock_sort(SMEM *matchArray, int64_t tot_smem, int nseq)
{
    qsort(matchArray, tot_smem, sizeof(SMEM), compare_smem);
    int64_t pos = 0, smem_ptr = 0;
    for (int l = 0; l < nseq && pos < tot_smem - 1; l++) {
        pos = smem_ptr - 1;
        do {
            pos++;
        } while (pos < tot_smem - 1 && matchArray[pos].rid == matchArray[pos + 1].rid);
        int64_t n = pos + 1 - smem_ptr;
        if (n > 0) ks_introsort(mem_intv1, n, &matchArray[smem_ptr]);
        smem_ptr = pos + 1;
    }
}

// The SMEM fields that matter (padding excluded).
static bool same(const SMEM *a, const SMEM *b, int64_t n)
{
    for (int64_t i = 0; i < n; i++)
        if (a[i].rid != b[i].rid || a[i].m != b[i].m || a[i].n != b[i].n ||
            a[i].k != b[i].k || a[i].l != b[i].l || a[i].s != b[i].s) return false;
    return true;
}

int main()
{
    std::mt19937_64 rng(12345);
    int fails = 0, cases = 0, fallbacks = 0;
    for (int iter = 0; iter < 3000; iter++) {
        int nseq = 1 + rng() % 600;
        int64_t n = rng() % 4000;
        if (iter % 10 == 0) n = rng() % 4;          // tiny arrays
        int maxlen = (iter % 7 == 0) ? 40000 : 151;  // long reads too
        bool plantDiffTie = (iter % 5 == 4);
        std::vector<SMEM> a(n);
        for (int64_t i = 0; i < n; i++) {
            SMEM &x = a[i];
            memset(&x, 0, sizeof(x));
            x.rid = rng() % nseq;
            if (iter % 3 == 0) x.rid = rng() % 3;    // many SMEMs per read
            x.m = rng() % maxlen;
            x.n = x.m + rng() % 30;
            // (k, l, s) a function of (rid, m, n): ties are identical
            uint64_t h = ((uint64_t)x.rid * 1000003ULL + x.m) * 1000033ULL + x.n;
            x.k = (int64_t)(h % 6000000000ULL);
            x.l = (int64_t)((h * 7) % 6000000000ULL);
            x.s = (int64_t)(h % 97) + 1;
        }
        // duplicate some entries (ties)
        for (int64_t i = 0; i + 1 < n && i < 50; i++) a[rng() % n] = a[rng() % n];
        bool planted = false;
        if (plantDiffTie && n >= 2) {
            int64_t i = rng() % n, j = rng() % n;
            if (i != j) { a[j] = a[i]; a[j].s += 1; planted = true; }
        }
        std::vector<SMEM> ref(a), fast(a);
        stock_sort(ref.data(), n, nseq);
        bool ok = FMI_search::sortSMEMsFast(fast.data(), n, nseq);
        cases++;
        if (!ok) {
            fallbacks++;
            if (!planted) { fails++; fprintf(stderr, "iter %d: unexpected fallback\n", iter); }
            if (!same(fast.data(), a.data(), n)) { fails++; fprintf(stderr, "iter %d: array modified on fallback\n", iter); }
            continue;
        }
        if (planted) {
            // the planted pair may not be adjacent-equal only if keys differ;
            // they share (rid, m, n), so a fallback was required
            fails++;
            fprintf(stderr, "iter %d: differing tie not detected\n", iter);
        }
        if (!same(ref.data(), fast.data(), n)) {
            fails++;
            fprintf(stderr, "iter %d: order differs (n=%ld nseq=%d)\n", iter, (long)n, nseq);
        }
    }
    printf("smem_sort_test: %d cases, %d fallbacks (planted), %d failures\n", cases, fallbacks, fails);
    return fails ? 1 : 0;
}
