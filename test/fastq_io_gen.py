#!/usr/bin/env python3
"""Generate FASTQ inputs for fastq_io_regress.sh. Usage: fastq_io_gen.py SRC_R1 SRC_R2 OUTDIR REF_FA
Writes OUTDIR/cases.tsv: name<TAB>opts<TAB>file1[<TAB>file2]"""
import sys, os, random, gzip
src1, src2, out, ref = sys.argv[1:5]
random.seed(7)
def rd(f, n):
    recs = []
    with open(f) as fh:
        while len(recs) < n:
            l = [fh.readline() for _ in range(4)]
            if not l[3]: break
            recs.append([x.rstrip('\n') for x in l])
    return recs
N = 400
R1, R2 = rd(src1, N), rd(src2, N)
cases = []
def wr(path, recs, tail=''):
    with open(path, 'w') as f:
        for r in recs: f.write('\n'.join(r) + '\n')
        f.write(tail)
def add(name, opts, *files): cases.append((name, opts) + files)
def P(n): return os.path.join(out, n)

# ---- unequal tails (large), both directions, incl. empty mate vs 20k+ reads
big1, big2 = rd(src1, 21000), rd(src2, 21000)
wr(P('empty.fq'), [])
wr(P('big1.fq'), big1); wr(P('big2.fq'), big2)
wr(P('big1_m1.fq'), big1[:20999]); wr(P('small2.fq'), big2[:100]); wr(P('small1.fq'), big1[:100])
add('tail_R1empty_R2big', '', P('empty.fq'), P('big2.fq'))
add('tail_R1big_R2empty', '', P('big1.fq'), P('empty.fq'))
add('tail_R1big_R2small', '', P('big1.fq'), P('small2.fq'))
add('tail_R1small_R2big', '', P('small1.fq'), P('big2.fq'))
add('tail_R1big_R2big_minus1', '', P('big1.fq'), P('big1_m1.fq'))
add('tail_R1big_R2big_minus1_smallK', '-K 30000', P('big1.fq'), P('big1_m1.fq'))
add('tail_R1empty_R2big_smallK', '-K 3000', P('empty.fq'), P('big2.fq'))

# ---- fatal input/data errors: one late name mismatch in a large batch
# Keep earlier batches available to the writer; no assertion about partial SAM.
late1 = [list(x) for x in big1]
late2 = [list(x) for x in big2]
assert len(late2) > 12000, "need at least 12001 source pairs"
late2[12000][0] = '@W1_late_mismatched_name'
wr(P('late_name_1.fq'), late1); wr(P('late_name_2.fq'), late2)
for mode in ('', '-1'):
    add('error_late_name' + ('_stock_io' if mode else ''),
        '-K 1500000 ' + mode, P('late_name_1.fq'), P('late_name_2.fq'))

# Concatenate a valid gzip member and a member with a corrupt CRC. This is a
# decompression error, rather than a truncated FASTQ accepted as end-of-input.
valid = gzip.compress(('\n'.join('\n'.join(x) for x in big1) + '\n').encode(), mtime=0)
bad = bytearray(gzip.compress(('\n'.join('\n'.join(x) for x in R1) + '\n').encode(), mtime=0))
bad[-8] ^= 1
with open(P('corrupt.fq.gz'), 'wb') as f: f.write(valid + bad)
for mode in ('', '-1'):
    add('error_corrupt_gzip' + ('_stock_io' if mode else ''),
        '-K 1500000 ' + mode, P('corrupt.fq.gz'))

# ---- malformed records
wr(P('ok_1.fq'), R1); wr(P('ok_2.fq'), R2)
def corrupt(rec, kind):
    n, s, p, q = rec
    if kind == 'qual_over':   return [n, s, p, q + 'FF']
    if kind == 'qual_under':  return [n, s, p, q[:-5]]
    if kind == 'qual_missing':return [n, s, p]            # '+' line then next header eats as qual
    if kind == 'seq_only':    return [n, s]
    raise ValueError(kind)
KINDS = ['qual_over', 'qual_under', 'qual_missing', 'seq_only']
lens1 = [len(r[1]) for r in R1]; lens2 = [len(r[1]) for r in R2]
bse = 100                      # SE boundary: after 100 reads
bpe = 50                       # PE boundary: after 50 pairs
Kse = sum(lens1[:bse]); Kpe = sum(lens1[:bpe]) + sum(lens2[:bpe])
positions_se = {'start': 0, 'mid': 150, 'end': N - 1, 'Kb-1': bse - 1, 'Kb': bse, 'Kb+1': bse + 1}
positions_pe = {'start': 0, 'mid': 150, 'end': N - 1, 'Kb-1': bpe - 1, 'Kb': bpe, 'Kb+1': bpe + 1}
for kind in KINDS:
    for pos, i in positions_se.items():
        r = [list(x) for x in R1]; r[i] = corrupt(r[i], kind)
        f = P(f'mal_se_{kind}_{pos}.fq'); wr(f, r)
        add(f'mal_SE_{kind}_{pos}', f'-K {Kse}', f)
    for pos, i in positions_pe.items():
        for mate in (1, 2):
            a = [list(x) for x in R1]; b = [list(x) for x in R2]
            (a if mate == 1 else b)[i] = corrupt((a if mate == 1 else b)[i], kind)
            f1 = P(f'mal_pe{mate}_{kind}_{pos}_1.fq'); f2 = P(f'mal_pe{mate}_{kind}_{pos}_2.fq')
            wr(f1, a); wr(f2, b)
            add(f'mal_PE_m{mate}_{kind}_{pos}', f'-K {Kpe}', f1, f2)
# truncated at EOF
for name, tail in [('trunc_header', '@r_trunc'), ('trunc_header_nl', '@r_trunc\n'), ('trunc_seq', '@r_trunc\nACGTACGTAC'),
                   ('trunc_plus', '@r_trunc\nACGTACGTAC\n+'), ('trunc_qual', '@r_trunc\nACGTACGTAC\n+\nFFF')]:
    wr(P(f'{name}_1.fq'), R1, tail); wr(P(f'{name}_2.fq'), R2, tail)
    wr(P(f'{name}_1only.fq'), R1, tail)
    add(f'EOF_SE_{name}', f'-K {Kse}', P(f'{name}_1only.fq'))
    add(f'EOF_PE_{name}_m1', '', P(f'{name}_1.fq'), P('ok_2.fq'))
    add(f'EOF_PE_{name}_both', '', P(f'{name}_1.fq'), P(f'{name}_2.fq'))
# no trailing newline at all
with open(P('nonl_1.fq'), 'w') as f: f.write('\n'.join('\n'.join(r) for r in R1))
add('EOF_SE_no_final_newline', '', P('nonl_1.fq'))

# ---- variable read lengths crossing -K exactly / by one base
vr = []
for i in range(300):
    L = random.randint(40, 200)
    n, s, p, q = R1[i % N]
    s2 = (s * 2)[:L]; q2 = (q * 2)[:L]
    vr.append([n.split()[0] + f'v{i}', s2, p, q2])
wr(P('var_1.fq'), vr)
vr2 = [[r[0], r[1][::-1], r[2], r[3]] for r in vr]
wr(P('var_2.fq'), vr2)
pre = sum(len(r[1]) for r in vr[:100])
for d in (-1, 0, 1):
    add(f'varlen_SE_K{d:+d}', f'-K {pre + d}', P('var_1.fq'))
prep = sum(len(r[1]) for r in vr[:60]) * 2
for d in (-1, 0, 1):
    add(f'varlen_PE_K{d:+d}', f'-K {prep + d}', P('var_1.fq'), P('var_2.fq'))
add('varlen_SE_K1', '-K 1', P('var_1.fq'))

# ---- parser read-ahead memory: reads whose *name* is 1 MiB (stock cannot align 100 kb+ reads: it segfaults),
# tiny -K, peak RSS compared by the shell script (new must stay within 1.5 GiB of stock)
long_ = []
for i in range(300):
    n, s, p, q = R1[i % N]
    long_.append(['@L%d_' % i + 'n' * (1 << 20), s, p, q])
wr(P('long_1.fq'), long_)
add('longname_1MiB_SE_tinyK', '-K 1000', P('long_1.fq'))
wr(P('long_2.fq'), [['@L%d_' % i + 'n' * (1 << 20), r[1], r[2], r[3]] for i, r in enumerate(R2[:300])])
add('longname_1MiB_PE_tinyK', '-K 1000', P('long_1.fq'), P('long_2.fq'))

# ---- mixed gz/plain
def gz(path, recs):
    with gzip.open(path, 'wt') as f:
        for r in recs: f.write('\n'.join(r) + '\n')
gz(P('mix_1.fq.gz'), R1); wr(P('mix_2.fq'), R2)
add('mixed_gz_plain', '', P('mix_1.fq.gz'), P('mix_2.fq'))
add('mixed_plain_gz', '', P('mix_2.fq'), P('mix_1.fq.gz'))

# ---- options
for o in ['-5', '-S', '-P', '-j', '-1', '-C', '-M', '-Y', '-5 -S -P', '-K 20000']:
    add('opt' + o.replace(' ', '_'), o, P('ok_1.fq'), P('ok_2.fq'))
for o in ['-5', '-S', '-P', '-j']:
    add('opt_SE' + o, o, P('ok_1.fq'))
open(P('hdr.txt'), 'w').write('@CO\tfile-header\n@CO\tsecond\n')
add('hdr_literal', '-H @CO\\tliteral', P('ok_1.fq'), P('ok_2.fq'))
add('hdr_file', '-H ' + P('hdr.txt'), P('ok_1.fq'), P('ok_2.fq'))
add('rg', '-R @RG\\tID:x\\tSM:y', P('ok_1.fq'), P('ok_2.fq'))
# interleaved
with open(P('il.fq'), 'w') as f:
    for a, b in zip(R1, R2): f.write('\n'.join(a) + '\n' + '\n'.join(b) + '\n')
add('interleaved', '-p', P('il.fq'))
add('interleaved_oddcount', '-p', P('il.fq') )
with open(P('il_odd.fq'), 'w') as f:
    for a, b in zip(R1[:-1], R2[:-1]): f.write('\n'.join(a) + '\n' + '\n'.join(b) + '\n')
    f.write('\n'.join(R1[-1]) + '\n')
add('interleaved_odd_tail', '-p', P('il_odd.fq'))
add('interleaved_smallK', '-p -K 20000', P('il.fq'))

# ---- SAM line size around the 8 MiB writer buffer (-C with a huge comment; BIGC calibrated by the shell script)
C0 = int(os.environ.get('BIGC', '0'))
if C0:
    rnd = ''.join(random.choice('ACGT') for _ in range(100))
    for d in (-1, 0, 1):
        wr(P(f'big_{d:+d}.fq'), [['@bigread ' + 'x' * (C0 + d), rnd, '+', 'F' * 100]])
        add(f'bigsam_{d:+d}', '-C', P(f'big_{d:+d}.fq'))
    small = ['@a1 c1', rnd, '+', 'F' * 100]
    wr(P('big_mixed.fq'), [small] * 3 + [['@bigread ' + 'x' * C0, rnd, '+', 'F' * 100]] + [small] * 5)
    add('bigsam_mixed', '-C', P('big_mixed.fq'))
    wr(P('big_many.fq'), [['@r%d %s' % (i, 'y' * (700000 + i)), rnd, '+', 'F' * 100] for i in range(40)])
    add('bigsam_many_700k', '-C', P('big_many.fq'))
with open(os.path.join(out, 'cases.tsv'), 'w') as f:
    for c in cases: f.write('|'.join(c) + '\n')
print(len(cases), 'cases')
