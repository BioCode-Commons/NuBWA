#!/usr/bin/env bash
# Exact-table reads in a block whose other reads hold exactly one SMEM.
# Stock chains such a block (its count includes the table pair's SMEMs); NuBWA
# must too. Usage: one_smem_block.sh STOCK NUBWA EXACT_TABLE_TOOL WORKDIR
set -euo pipefail
stock=$1 nubwa=$2 tool=$3 work=$4
mkdir -p "$work" && cd "$work"
python3 -I - <<'PY'
import random
rng = random.Random(7)
rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
left, unit, right = rnd(20000), rnd(30), rnd(20000)
ref = left + unit * 300 + right
open('ref.fa', 'w', encoding='utf-8').write('>chrT\n' + '\n'.join(ref[i:i+70] for i in range(0, len(ref), 70)) + '\n')
comp = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(comp)[::-1]
q = 'I' * 151
# pA: a unique exact FR pair (table reads); pB: a read with > 20 exact
# occurrences (one SMEM) and an all-N mate (none).
pairs = (('pA', ref[5000:5151], rc(ref[5300:5451])), ('pB', ref[23000:23151], 'N' * 151))
with open('R1.fq', 'w', encoding='utf-8') as f1, open('R2.fq', 'w', encoding='utf-8') as f2:
    for name, s1, s2 in pairs:
        f1.write(f'@{name}\n{s1}\n+\n{q}\n')
        f2.write(f'@{name}\n{s2}\n+\n{q}\n')
PY
"$stock" index ref.fa > /dev/null 2>&1
len=$(awk 'NR > 1' ref.fa | tr -d '\n' | wc -c)
rm -f cert.log
"$tool" generate ref.fa 151 0 "$len" | BWAOPT_EXACT_TABLE_CERT_LOG=$PWD/cert.log "$nubwa" mem -t 2 -K 20000000 ref.fa - 2> /dev/null |
    "$tool" build ref.fa 151 0 "$len" table.raw > build.txt
# Certify only after the aligner has exited.
"$tool" certify table.raw 0 "$len" cert.log table.bin >> build.txt
{ echo read_length=151; grep -v '^complete=' table.bin.meta; echo alt=0; echo "contig=chrT $len"; } > meta.tmp
mv meta.tmp table.bin.meta
status=0
for t in 1 4; do
    "$stock" mem -t $t -K 100000000 ref.fa R1.fq R2.fq 2> /dev/null | grep -v '^@PG' > stock.sam
    BWAOPT_EXACT_TABLE=$PWD/table.bin "$nubwa" mem -t $t -K 100000000 ref.fa R1.fq R2.fq 2> nubwa.err |
        grep -v '^@PG' > nubwa.sam
    grep -q 'exact-table\] fast reads 2' nubwa.err || { echo "t$t: the table pair was not used"; status=1; }
    if cmp -s stock.sam nubwa.sam; then echo "t$t: identical"; else echo "t$t: DIFFERENT"; status=1; fi
done
exit $status
