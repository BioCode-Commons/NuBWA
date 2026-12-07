#!/usr/bin/env python3
import random
import sys
from pathlib import Path

out, tiny = map(Path, sys.argv[1:])
rng = random.Random(1741)
def bases(n):
    return ''.join(rng.choices('ACGT', k=n))
def comp(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
def alter(s, i, c=None):
    return s[:i] + (c if c else 'ACGT'[('ACGT'.index(s[i]) + 1) % 4]) + s[i+1:]
def write_fastq(path, cases):
    with path.open('w') as f:
        for name, seq in cases:
            f.write(f'@{name}\n{seq}\n+\n{"I" * len(seq)}\n')

ref = tiny.read_bytes().translate(bytes.maketrans(bytes(range(4)), b'ACGT')).decode()
positions = [0, 1, 1000, len(ref)-151, len(ref)//2-30]
tiny_cases = []
for i in range(320):
    size = (31, 75, 151)[i % 3]
    p = positions[i] if i < len(positions) else rng.randrange(len(ref)-size+1)
    seq = ref[p:p+size]
    tiny_cases.append((f'tiny.{i}', seq))
    for shape, q in [('rightN', seq + 'N' + bases(7)), ('leftN', 'NN' + seq),
                     ('mut', alter(seq, size//2)), ('amb', alter(seq, size//2, 'N'))]:
        tiny_cases.append((f'tiny.{i}.{shape}', q))
write_fastq(out / 'tiny.fq', tiny_cases)

# Overlapping copied strings create several maximal repeated prefixes per
# pivot. Wider repeated regions and ambiguity exercise clipping and fallback.
source = bases(420)
sequences = [source, source[32:260], source[66:287], source[90:302],
             source[112:325], source[137:345], source[154:363],
             source[170:382], source[197:410], source[:310], source[8:318]]
reference = sequences[0] + ''.join(bases(283) + s for s in sequences[1:]) + bases(36000)
with (out / 'synthetic.fa').open('w') as f:
    f.write('>synthetic\n')
    for i in range(0, len(reference), 80):
        f.write(reference[i:i+80] + '\n')

cases = []
for i, (lo, hi) in enumerate([(0, 151), (20, 191), (30, 258), (75, 290), (82, 332),
                             (90, 345), (120, 376), (180, 414), (200, 420),
                             (35, 365), (0, 420), (421, 472)]):
    for ori, seq in [('fwd', reference[lo:hi]), ('rev', comp(reference[lo:hi]))]:
        for shape, q in [('exact', seq), ('leftN', 'N' + seq), ('rightN', seq + 'N'),
                         ('bothN', 'NAN' + seq + 'NCN'), ('both', bases(3) + seq + bases(3)),
                         ('mleft', alter(seq, 0)), ('mright', alter(seq, len(seq)-1)),
                         ('amb', alter(seq, len(seq)//2, 'N'))]:
            cases.append((f'repeat.{i}.{ori}.{shape}', q))
cases.extend([('left.outer.zero', reference[:151]), ('right.outer.zero', comp(reference[:151])),
              ('short', source[:7]), ('ambiguous', 'N'*55), ('middle.join', reference[-25:] + comp(reference[-25:])),
              ('long.fallback', reference[-800:]), ('very.long', reference[-35000:])])
write_fastq(out / 'synthetic.fq', cases)
