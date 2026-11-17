#!/usr/bin/env python3
"""Paired 30 kb reads that force batched mate rescue with windows > 32767 bp.

usage: mk_reads.py <ref.fa> <out_prefix> [n_pairs]
Most pairs are proper FR pairs (insert 31-40 kb) so the insert-size estimate
gets a wide [low, high] range; every 5th pair has a mate taken from a random
place, which triggers rescue SW in a ~(high-low)+30 kb window around read 1.
"""
import random, sys
random.seed(7)
ref, out = sys.argv[1], sys.argv[2]
n_pairs = int(sys.argv[3]) if len(sys.argv) > 3 else 40
g = ''.join(l.strip().upper() for l in open(ref) if not l.startswith('>'))
comp = str.maketrans('ACGTN', 'TGCAN')
rc = lambda s: s.translate(comp)[::-1]
L = 30000
def mut(s, k):
    s = list(s)
    for _ in range(k):
        i = random.randrange(len(s)); s[i] = random.choice('ACGT')
    return ''.join(s)
with open(out + '_R1.fq', 'w') as r1, open(out + '_R2.fq', 'w') as r2:
    for i in range(n_pairs):
        ins = random.randrange(31000, 40000)
        p = random.randrange(0, len(g) - ins)
        a = g[p:p + L]
        if i % 5 == 4:
            q = random.randrange(0, len(g) - L)
            b = rc(g[q:q + L])
        else:
            b = rc(g[p + ins - L:p + ins])
        a, b = mut(a, 30), mut(b, 30)
        for f, s in ((r1, a), (r2, b)):
            f.write('@lp%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)))
