#!/usr/bin/env bash
# Exact-table minimizer index (pairs found before seeding) against stock, 150 bp reads, two contigs:
#  - unique exact pairs on both strands, including reads at both ends of each contig;
#  - a pair inside a segment that has a second exact copy (table entry ineligible);
#  - a pair with an N in one read, and a read that spans the boundary between contigs;
#  - 30 more unique FR pairs so that insert-size estimation opens FR (the keep path runs).
# Compares stock, NuBWA with the table, and NuBWA with the table and the index.
# Usage: index_checks.sh STOCK NUBWA EXACT_TABLE_TOOL WORKDIR
set -euo pipefail
stock=$1 nubwa=$2 tool=$3 work=$4
rm -rf "$work"; mkdir -p "$work" && cd "$work"
python3 -I - <<'PY'
import random
rng = random.Random(23)
rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
a = list(rnd(60000)); b = list(rnd(50000))
dup = rnd(400); a[20000:20400] = dup; b[30000:30400] = dup   # a second exact copy in the other contig
a = ''.join(a); b = ''.join(b)
with open('ref.fa', 'w', encoding='utf-8') as f:
    for name, s in (('chrA', a), ('chrB', b)):
        f.write(f'>{name}\n' + '\n'.join(s[i:i+70] for i in range(0, len(s), 70)) + '\n')
comp = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(comp)[::-1]
q = 'I' * 150
pairs = []
def pair(name, s, p, ins, flip=False):
    r1, r2 = s[p:p+150], rc(s[p+ins-150:p+ins])
    pairs.append((name, r2 if flip else r1, r1 if flip else r2))
pair('startA', a, 0, 450); pair('endA', a, len(a) - 450, 450, True)
pair('startB', b, 0, 460, True); pair('endB', b, len(b) - 470, 470)
pair('dup', a, 20100, 300)
r1 = list(a[40000:40150]); r1[75] = 'N'
pairs.append(('withN', ''.join(r1), rc(a[40300:40450])))
pairs.append(('span', a[-100:] + b[:50], rc(b[200:350])))
for i in range(30):
    pair(f'u{i:02d}', a if i % 2 else b, 2000 + 1300 * i, 430 + (i * 7) % 40, i % 3 == 0)
with open('R1.fq', 'w', encoding='utf-8') as f1, open('R2.fq', 'w', encoding='utf-8') as f2:
    for name, s1, s2 in pairs:
        f1.write(f'@{name}\n{s1}\n+\n{q}\n'); f2.write(f'@{name}\n{s2}\n+\n{q}\n')
PY
"$stock" index ref.fa > /dev/null 2>&1
samtools faidx ref.fa
contig_lines=$(awk '{print "contig=" $1 " " $2}' ref.fa.fai)
: > table.bin
first=1
while read -r name len _; do
    samtools faidx ref.fa "$name" > "$name.fa"
    rm -f "$name.cert"
    "$tool" generate "$name.fa" 150 0 "$len" |
        BWAOPT_EXACT_TABLE_CERT_LOG="$PWD/$name.cert" "$nubwa" mem -t 2 -K 20000000 ref.fa - 2> /dev/null |
        "$tool" build "$name.fa" 150 0 "$len" "$name.raw" > /dev/null
    "$tool" certify "$name.raw" 0 "$len" "$name.cert" "$name.bin" > /dev/null
    cat "$name.bin" >> table.bin
    if (( first )); then grep -E '^(options|pac_hash)=' "$name.bin.meta" > meta.head; first=0; fi
done < ref.fa.fai
{ echo read_length=150; cat meta.head; echo alt=0; echo "$contig_lines"; } > table.bin.meta
"$tool" minindex ref.fa ref.minindex 16 > minindex.txt
status=0
for t in 1 4; do
    "$stock" mem -t $t -K 100000000 ref.fa R1.fq R2.fq 2> /dev/null | grep -v '^@PG' > stock.sam
    for mode in table index; do
        extra=(); [[ $mode == index ]] && extra=(BWAOPT_EXACT_TABLE_INDEX=$PWD/ref.minindex)
        env BWAOPT_EXACT_TABLE=$PWD/table.bin "${extra[@]}" "$nubwa" mem -t $t -K 100000000 ref.fa R1.fq R2.fq \
            2> $mode.err | grep -v '^@PG' > $mode.sam
        counts=$(grep -o 'fast reads.*' $mode.err || echo none)
        same=identical; cmp -s stock.sam $mode.sam || { same=DIFFERENT; status=1; }
        if [[ $mode == index ]] && ! grep -q 'found through the index [1-9]' <<< "$counts"; then
            same="$same, index unused"; status=1
        fi
        echo "t$t $mode: $same ($counts)"
    done
done
cat minindex.txt
exit $status
