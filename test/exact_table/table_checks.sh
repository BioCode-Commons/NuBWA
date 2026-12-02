#!/usr/bin/env bash
# Exact-read table checks against stock on a synthetic reference with 42 FR
# pairs (enough for insert-size estimation, so the keep path runs):
#  - default options: identical, with pairs kept by the table;
#  - options that change stock's result for a table read (-c 2, -k 25, -U 120):
#    the table is refused and the output is identical;
#  - a forced certificate failure at the N-th kernel call (N = 1..8, left and right
#    extension): a block rerun, and identical output;
#  - a builder run whose every lane fails the certificate: an all-255 table.
# Usage: table_checks.sh STOCK NUBWA EXACT_TABLE_TOOL WORKDIR
set -euo pipefail
stock=$1 nubwa=$2 tool=$3 work=$4
rm -rf "$work"; mkdir -p "$work" && cd "$work"
python3 -I - <<'PY'
import random
rng = random.Random(11)
rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
ref = list(rnd(80000))
X, Y = rnd(40), rnd(22)   # a 3-copy 40-mer and a 2-copy 22-mer inside two reads
def put(pos, s): ref[pos:pos + len(s)] = list(s)
put(5055, X); put(30000, X); put(45000, X); put(9065, Y); put(52000, Y)
ref = ''.join(ref)
open('ref.fa', 'w', encoding='utf-8').write('>chrT\n' + '\n'.join(ref[i:i+70] for i in range(0, len(ref), 70)) + '\n')
comp = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(comp)[::-1]
q = 'I' * 151
starts = [5000, 9000] + [12000 + 1500 * i for i in range(40)]
with open('R1.fq', 'w', encoding='utf-8') as f1, open('R2.fq', 'w', encoding='utf-8') as f2:
    for i, p in enumerate(starts):
        ins = 440 + (i * 7) % 30
        f1.write(f'@p{i:02d}\n{ref[p:p+151]}\n+\n{q}\n')
        f2.write(f'@p{i:02d}\n{rc(ref[p+ins-151:p+ins])}\n+\n{q}\n')
PY
"$stock" index ref.fa > /dev/null 2>&1
len=$(awk 'NR > 1' ref.fa | tr -d '\n' | wc -c)
make_table() {   # make_table NAME [ENV...]: build, then certify after the aligner has exited
    local name=$1; shift
    rm -f "$name.cert"
    "$tool" generate ref.fa 151 0 "$len" |
        env BWAOPT_EXACT_TABLE_CERT_LOG="$PWD/$name.cert" "$@" "$nubwa" mem -t 2 -K 20000000 ref.fa - 2> /dev/null |
        "$tool" build ref.fa 151 0 "$len" "$name.raw" > /dev/null
    "$tool" certify "$name.raw" 0 "$len" "$name.cert" "$name.bin"
    { echo read_length=151; grep -v '^complete=' "$name.bin.meta"; echo alt=0; echo "contig=chrT $len"; } > "$name.bin.meta.tmp"
    mv "$name.bin.meta.tmp" "$name.bin.meta"
}
status=0
check() {   # check TAG TABLE EXPECT(kept|none) [OPTIONS...]
    local tag=$1 table=$2 expect=$3; shift 3
    "$stock" mem -t 1 "$@" ref.fa R1.fq R2.fq 2> /dev/null | grep -v '^@PG' > stock.sam
    env BWAOPT_EXACT_TABLE="$PWD/$table" ${HOOK:-} "$nubwa" mem -t 1 "$@" ref.fa R1.fq R2.fq 2> "$tag.err" |
        grep -v '^@PG' > nubwa.sam
    local counts; counts=$(grep -o 'fast reads.*' "$tag.err" || echo 'fast reads 0')
    local same=identical; cmp -s stock.sam nubwa.sam || { same=DIFFERENT; status=1; }
    case $expect in
        kept) grep -q 'pairs kept [1-9]' <<< "$counts" || { same="$same, keep path not reached"; status=1; } ;;
        none) grep -q '^fast reads 0' <<< "$counts" || { same="$same, table used"; status=1; } ;;
        rerun) grep -q 'blocks rerun [1-9]' <<< "$counts" || { same="$same, no block rerun"; status=1; } ;;
    esac
    echo "$tag: $same ($counts)"
}
make_table good
check default good.bin kept
check c2 good.bin none -c 2
check k25 good.bin none -k 25
check U120 good.bin none -U 120
# Calls 1-4 are the left 16- and 8-bit tries, 5-8 the right ones.
# With the chain-head schedule (the default; BWAOPT_BSW_CHAIN_HEAD=0 turns it off) a block whose reads all
# take the table makes no kernel calls, so there is no call for the hook to fail
# (test/bsw/chain_head_checks.sh covers that hook in this mode).
if [[ ${BWAOPT_BSW_CHAIN_HEAD:-1} != 0 ]]; then echo "rerun1-8: skipped (chain-head mode, no kernel calls)"
else for n in 1 2 3 4 5 6 7 8; do HOOK=BWAOPT_BSW_REGROUP_RERUN_TEST=$n check rerun$n good.bin rerun; done; fi
make_table bad BWAOPT_EXACT_TABLE_CERT_TEST=1
if python3 -I -c "import sys; d=open('bad.bin','rb').read(); sys.exit(0 if d and set(d) == {255} else 1)"; then
    echo "forced certificate failure: all entries ineligible"
else echo "forced certificate failure: ELIGIBLE ENTRIES REMAIN"; status=1; fi
check uncertified bad.bin none
exit $status
