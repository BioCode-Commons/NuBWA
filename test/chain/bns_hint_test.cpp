// bns_intv2rid_hint() must equal bns_intv2rid() for every interval and hint state.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "bntseq.h"

static int fails = 0;
static void check(const bntseq_t *bns, int64_t rb, int64_t re, int *hint)
{
    int a = bns_intv2rid(bns, rb, re), b = bns_intv2rid_hint(bns, rb, re, hint);
    if (a != b) { printf("MISMATCH rb=%ld re=%ld stock=%d hint=%d\n", (long) rb, (long) re, a, b); ++fails; }
}

int main()
{
    // contigs (lengths): 100, 1, 0 (empty), 0, 57, 200, 3 ; l_pac = sum
    int lens[] = {100, 1, 0, 0, 57, 200, 3};
    bntseq_t bns = {};
    bns.n_seqs = sizeof(lens) / sizeof(int);
    std::vector<bntann1_t> anns(bns.n_seqs);
    int64_t off = 0;
    for (int i = 0; i < bns.n_seqs; ++i) { anns[i] = {}; anns[i].offset = off; anns[i].len = lens[i]; off += lens[i]; }
    bns.anns = anns.data(); bns.l_pac = off;
    int64_t L = bns.l_pac;

    // 1. exhaustive: all intervals within [0, 2L], all with a fresh hint and with a hint left by the previous query
    int hint = 0;
    for (int64_t rb = 0; rb <= 2 * L; ++rb)
        for (int64_t re = rb; re <= 2 * L; ++re) {
            int h0 = 0; check(&bns, rb, re, &h0);   // fresh hint
            check(&bns, rb, re, &hint);              // hint carried from earlier query (arbitrary contig)
        }
    // 2. boundary-spanning seed (-1) followed by the next seed on a neighbouring contig, both strands, with rb==re
    int h = 0;
    int64_t bounds[] = {100, 101, 157, 357};
    for (int64_t bd : bounds)
        for (int rev = 0; rev < 2; ++rev) {
            int64_t a = rev ? 2 * L - bd - 3 : bd - 3, e = a + 6;   // spans the contig boundary
            check(&bns, a, e, &h);                    // -1 expected (or -2 across l_pac)
            check(&bns, e, e + 2, &h);                // next seed right after
            check(&bns, a, a, &h);                    // empty interval
        }
    // 3. explicit -2 (forward/reverse boundary) and out-of-range hints
    check(&bns, L - 2, L + 2, &h);
    h = 1000; check(&bns, 5, 10, &h);
    h = -7;   check(&bns, 5, 10, &h);
    if (bns_intv2rid_hint(&bns, L - 2, L + 2, &h) != -2) { printf("expected -2\n"); ++fails; }
    printf(fails ? "bns_hint_test FAIL (%d)\n" : "bns_hint_test OK\n", fails);
    return fails != 0;
}
