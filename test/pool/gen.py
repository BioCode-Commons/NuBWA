#!/usr/bin/env python3
"""Inputs for test/pool/err_regress.sh.

usage: gen.py SRC_R1.fq SRC_R2.fq OUTDIR
Writes OUTDIR/cases.tsv (name|expect|K|opts|files) and the FASTQ files.
Malformed records are placed relative to the 512-read blocks and to the -K batch
boundaries that the stock batching rule produces for well-formed input
(break after the pair where the cumulative bases reach K). A malformed mate-1
record ends the batch and misaligns the mates, so a later batch fails in the SAM
stage with "paired reads have different names" (error run); a malformed mate-2
record only drops that pair (successful run).
"""
import os, sys

def read_fq(fn):
    recs = []
    with open(fn) as f:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline(); p = f.readline(); q = f.readline()
            recs.append([h, s, p, q])
    return recs

def write(fn, recs):
    with open(fn, 'w') as f:
        for r in recs: f.write(''.join(r))

def batches(r1, r2, K):
    """start pair index of each batch for well-formed input"""
    starts, size = [0], 0
    for i in range(len(r1)):
        size += len(r1[i][1].strip()) + len(r2[i][1].strip())
        if size >= K and i + 1 < len(r1):
            starts.append(i + 1); size = 0
    return starts

def malform(rec, kind):
    h, s, p, q = rec
    if kind == 'qshort': return [h, s, p, q.rstrip('\n')[:-10] + '\n']
    if kind == 'qlong':  return [h, s, p, q.rstrip('\n') + 'FFFFF\n']
    if kind == 'qmiss':  return [h, s, p]          # '+' then next header: qual length differs
    raise ValueError(kind)

def main():
    src1, src2, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    r1, r2 = read_fq(src1), read_fq(src2)
    assert len(r1) == len(r2)
    cases = []
    P = lambda n: os.path.join(out, n)
    write(P('ok_1.fq'), r1); write(P('ok_2.fq'), r2)
    for K in (1500000, 3000000):
        st = batches(r1, r2, K)
        b = 1   # second batch: the error hits a later batch with older ones complete
        s, e = st[b], st[b + 1] - 1
        pos = {'blk255': s + 255, 'blk256': s + 256, 'blk257': s + 257,
               'blk511': s + 511, 'blk512': s + 512, 'Klast': e, 'Kfirst': e + 1}
        for pname, pi in pos.items():
            for mate in (1, 2):
                for kind in (('qshort', 'qmiss') if pname in ('blk256', 'Klast') else ('qshort',)):
                    a1 = [list(x) for x in r1]; a2 = [list(x) for x in r2]
                    if mate == 1: a1[pi] = malform(a1[pi], kind)
                    else: a2[pi] = malform(a2[pi], kind)
                    n = 'mal_K%d_%s_m%d_%s' % (K, pname, mate, kind)
                    write(P(n + '_1.fq'), a1); write(P(n + '_2.fq'), a2)
                    cases.append((n, 'err' if mate == 1 else 'ok', K, '', P(n + '_1.fq') + ' ' + P(n + '_2.fq')))
    # two malformed mate-1 records: the first one decides the failing batch
    st = batches(r1, r2, 1500000)
    a1 = [list(x) for x in r1]
    for pi in (st[1] + 256, st[2] + 100):
        a1[pi] = malform(a1[pi], 'qshort')
    write(P('mal_two_1.fq'), a1)
    cases.append(('mal_K1500000_two_m1', 'err', 1500000, '', P('mal_two_1.fq') + ' ' + P('ok_2.fq')))
    # SE with malformed records (no fatal path): strict identity
    a1 = [list(x) for x in r1]
    for pi in (255, 256, 511, 512, st[1], st[1] + 256):
        a1[pi] = malform(a1[pi], 'qshort')
    write(P('se_mal.fq'), a1)
    cases.append(('se_mal_K1500000', 'ok', 1500000, '', P('se_mal.fq')))
    # interleaved -p: singletons + pairs, malformed records around a block boundary
    il = []
    for i in range(len(r1)):
        if i % 7 == 3: il.append(r1[i])
        elif i % 11 == 5: il.append(r2[i])
        else: il.append(r1[i]); il.append(r2[i])
    for pi in (511, 512, 1023, 9000):
        il[pi] = malform(il[pi], 'qshort')
    write(P('il_mixed_mal.fq'), il)
    cases.append(('p_mixed_mal_K1500000', 'ok', 1500000, '-p', P('il_mixed_mal.fq')))
    cases.append(('p_mixed_mal_K300001', 'ok', 300001, '-p', P('il_mixed_mal.fq')))
    with open(P('cases.tsv'), 'w') as f:
        for c in cases: f.write('|'.join(str(x) for x in c) + '\n')
    print(len(cases), 'cases')

main()
