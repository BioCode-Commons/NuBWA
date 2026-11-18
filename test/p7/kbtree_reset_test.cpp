// Consecutive "reads" on one tree emptied with kb_reset must behave like a fresh kb_init tree
// (same traversal, same kb_intervalp answers, same sizes), for single-node and split trees.
#include <assert.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <stdint.h>
#include "kbtree.h"

typedef struct { int32_t seqid, cseed, n, m, first, rid; uint32_t w:29, kept:2, is_alt:1; float frac_rep; int64_t pos; void *seeds; int64_t pad[2]; } chain_t;
#define chain_cmp(a, b) (((b).pos < (a).pos) - ((a).pos < (b).pos))
KBTREE_INIT(chn, chain_t, chain_cmp)

static std::vector<int64_t> dump(kbtree_t(chn) *t)
{
    std::vector<int64_t> v;
#define trav(p_) v.push_back((p_)->pos * 1000 + (p_)->n)
    __kb_traverse(chain_t, t, trav);
#undef trav
    return v;
}

int main()
{
    srand(7);
    kbtree_t(chn) *reused = kb_init(chn, KB_DEFAULT_SIZE + 8);
    int split_seen = 0, single_seen = 0;
    for (int read = 0; read < 20000; ++read) {
        int n = (read % 5 == 0) ? 1 + rand() % 400 : rand() % 6;   // many reads stay single-node, some split
        if (read > 0) reused = kb_reset(chn, reused, KB_DEFAULT_SIZE + 8);
        kbtree_t(chn) *fresh = kb_init(chn, KB_DEFAULT_SIZE + 8);
        if (kb_size(reused) != 0 || reused->n_nodes != 1) { printf("reset state wrong\n"); return 1; }
        for (int i = 0; i < n; ++i) {
            chain_t c; memset(&c, 0, sizeof c);
            c.pos = rand() % 50000; c.n = i; // duplicates of pos are allowed: kb_putp keeps the first
            chain_t q = c;
            chain_t *lo1, *up1, *lo2, *up2;
            kb_intervalp(chn, reused, &q, &lo1, &up1); kb_intervalp(chn, fresh, &q, &lo2, &up2);
            if ((lo1 == 0) != (lo2 == 0) || (up1 == 0) != (up2 == 0) || (lo1 && lo1->pos != lo2->pos) || (up1 && up1->pos != up2->pos)) { printf("interval mismatch read %d\n", read); return 1; }
            kb_putp(chn, reused, &c); kb_putp(chn, fresh, &c);
        }
        if (kb_size(reused) != kb_size(fresh) || reused->n_nodes != fresh->n_nodes || dump(reused) != dump(fresh)) { printf("tree mismatch read %d\n", read); return 1; }
        (fresh->n_nodes > 1 ? split_seen : single_seen)++;
        __kb_destroy(fresh);
    }
    __kb_destroy(reused);
    printf("kbtree_reset_test OK (single-node reads %d, split reads %d)\n", single_seen, split_seen);
    return split_seen && single_seen ? 0 : 1;
}
