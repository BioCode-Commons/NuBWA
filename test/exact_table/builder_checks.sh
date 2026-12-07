#!/usr/bin/env bash
# The whole-table builder (tools/exact_table/build_table.sh: aligner builder mode, certify-job, assemble)
# against the per-range procedure (generate | mem | build, certify) on a synthetic reference with four contigs:
# a segment duplicated in another contig, tandem copies a few bases apart, an N run, an IUPAC base, lower-case
# bases, a contig shorter than the read length and an all-N contig. Ranges of 20 kb in jobs of about 50 kb,
# two jobs at a time.
#  - default: every range's .bin and .bin.meta, and the assembled table and .meta, are identical;
#  - stock: every range's uncertified bytes equal the bytes that `exact_table build` reads from stock's SAM
#    (STOCK mem) for the same reads, except for reads in the certificate log;
#  - other layouts (threads, range and job sizes, jobs at a time): the same table and .meta;
#  - BWAOPT_EXACT_TABLE_BUILD_VERIFY=1: every read's byte from its regions equals the byte from its SAM records;
#  - a builder run whose every lane fails the certificate: identical, with fewer eligible entries (reads with
#    one full-length seed and no other chain have no extension lane and stay eligible);
#  - a second run with the same arguments reuses the finished jobs; other arguments are refused.
# Usage: builder_checks.sh STOCK NUBWA EXACT_TABLE_TOOL WORKDIR
set -euo pipefail
stock=$1 nubwa=$2 tool=$3 work=$4
driver=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../tools/exact_table" && pwd)/build_table.sh
rm -rf "$work"; mkdir -p "$work" && cd "$work"
python3 -I - <<'PY'
import random
rng = random.Random(31)
rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
a = list(rnd(60000)); b = list(rnd(50000))
dup = rnd(400); a[20000:20400] = dup; b[30000:30400] = dup   # an exact copy in the other contig
unit = rnd(5); a[41000:41300] = list(unit * 60)                  # tandem copies 5 bases apart
a[10000:10050] = ['N'] * 50; a[15000] = 'R'                       # an N run and an IUPAC base
a[25000:26000] = [c.lower() for c in a[25000:26000]]              # soft-masked bases
contigs = (('chrA', ''.join(a)), ('chrB', ''.join(b)), ('chrS', rnd(120)), ('chrN', 'N' * 300))
with open('ref.fa', 'w', encoding='utf-8') as f:
    for name, s in contigs:
        f.write(f'>{name} test contig\n' + '\n'.join(s[i:i+60] for i in range(0, len(s), 60)) + '\n')
PY
"$stock" index ref.fa > /dev/null 2>&1
samtools faidx ref.fa
range=20000
status=0
# The per-range procedure: every range of every contig, certified after its aligner has exited, then the
# table: each range at 2 x (contig offset + range start), and the .meta lines.
per_range() {   # per_range DIR [ENV...]
    local dir=$1 name len b e first=1; shift
    mkdir -p "$dir"
    : > "$dir/table"
    while read -r name len _; do
        samtools faidx ref.fa "$name" > "$dir/$name.fa"
        for ((b = 0; b < len; b += range)); do
            e=$((b + range < len ? b + range : len))
            rm -f "$dir/$name.$b.cert"
            "$tool" generate "$dir/$name.fa" 150 $b $e |
                env BWAOPT_EXACT_TABLE_CERT_LOG="$dir/$name.$b.cert" "$@" "$nubwa" mem -t 2 -K 20000000 ref.fa - 2> /dev/null |
                "$tool" build "$dir/$name.fa" 150 $b $e "$dir/$name.$b.raw" > /dev/null
            "$tool" certify "$dir/$name.$b.raw" $b $e "$dir/$name.$b.cert" "$dir/$name.$b.bin" > /dev/null
            cat "$dir/$name.$b.bin" >> "$dir/table"
            if (( first )) && grep -q '^complete=1' "$dir/$name.$b.bin.meta"; then
                grep -E '^(options|pac_hash)=' "$dir/$name.$b.bin.meta" > "$dir/meta.head"; first=0
            fi
        done
    done < ref.fa.fai
    { echo read_length=150; cat "$dir/meta.head"; echo alt=0; awk '{print "contig=" $1 " " $2}' ref.fa.fai; } > "$dir/table.meta"
}
# Each range of a build against the per-range result for the same contig range.
compare() {   # compare TAG OLD_DIR WORK_DIR TABLE
    local tag=$1 old=$2 new=$3 table=$4 job kind contig b e prefix same=identical n=0
    for job in "$new"/job-*.txt.certified; do
        while read -r kind contig b e _ _ _ _ prefix; do
            [[ $kind == range ]] || continue
            n=$((n + 1))
            cmp -s "$prefix.bin" "$old/$contig.$b.bin" && cmp -s "$prefix.bin.meta" "$old/$contig.$b.bin.meta" ||
                { same="DIFFERENT range $contig:$b-$e"; status=1; }
        done < "$job"
    done
    cmp -s "$table" "$old/table" && cmp -s "$table.meta" "$old/table.meta" || { same="$same, DIFFERENT table"; status=1; }
    echo "$tag: $same ($n ranges, $(ls "$new"/job-*.txt | wc -l) jobs)"
}
build() {   # build TAG [DRIVER OPTIONS...] [-- ENV...]: the whole-table builder, ranges and job logs kept
    local tag=$1 options=() environment=(); shift
    while (( $# )) && [[ $1 != -- ]]; do options+=("$1"); shift; done
    (( $# )) && shift && environment=("$@")
    (( ${#options[@]} )) || options=(-t 2 -j 2 -r $range -g 50000)
    env "${environment[@]}" NUBWA_BIN="$nubwa" EXACT_TABLE_TOOL="$tool" "$driver" "${options[@]}" -k \
        ref.fa ref.fa 150 "$tag.table" "$tag.work" 2> "$tag.log"
}
per_range old
build new
compare default old new.work new.table
# Stock's SAM for the reads of every range, read by `exact_table build`: the builder's uncertified bytes
# must be the same, except for reads that its certificate log lists.
same=identical n=0
for job in new.work/job-*.txt.built; do
    while read -r kind contig b e offset _ _ _ prefix; do
        [[ $kind == range ]] || continue
        n=$((n + 1))
        "$tool" generate "old/$contig.fa" 150 $b $e | "$stock" mem -t 4 -K 20000000 ref.fa - 2> /dev/null |
            "$tool" build "old/$contig.fa" 150 $b $e "$prefix.stock.raw" > /dev/null
        python3 -I - "$prefix.raw" "$prefix.stock.raw" "${job%.built}.cert" $offset $b <<'PY' || { same="DIFFERENT range $contig:$b-$e"; status=1; }
import os, sys
mine, stock = open(sys.argv[1], 'rb').read(), open(sys.argv[2], 'rb').read()
start = 2 * (int(sys.argv[4]) + int(sys.argv[5]))
logged = set()
if os.path.exists(sys.argv[3]):
    for line in open(sys.argv[3], encoding='utf-8'):
        if line[0] != '#' and 0 <= int(line) - start < len(mine): logged.add(int(line) - start)
sys.exit(0 if len(mine) == len(stock) and all(m == s for i, (m, s) in enumerate(zip(mine, stock)) if i not in logged) else 1)
PY
    done < "$job"
done
echo "stock: $same ($n ranges)"
build layout-a -t 1 -j 1 -r 7000 -g 1000000
build layout-b -t 4 -j 3 -r 50000 -g 20000
for tag in layout-a layout-b; do
    if cmp -s $tag.table new.table && cmp -s $tag.table.meta new.table.meta; then
        echo "$tag ($(grep -o 'range_bases=[0-9]* job_bases=[0-9]*' $tag.work/plan.args)): identical table"
    else echo "$tag: DIFFERENT table"; status=1; fi
done
build verify -- BWAOPT_EXACT_TABLE_BUILD_VERIFY=1
compare verify old verify.work verify.table
per_range old-fail BWAOPT_EXACT_TABLE_CERT_TEST=1
build fail -- BWAOPT_EXACT_TABLE_CERT_TEST=1
compare forced-certificate-failure old-fail fail.work fail.table
eligible() { python3 -I -c "import sys; print(sum(x != 255 for x in open(sys.argv[1], 'rb').read()))" "$1"; }
n_default=$(eligible new.table) n_fail=$(eligible fail.table)
if (( n_default > 50000 && n_fail < n_default )); then
    echo "eligible entries: $n_default by default, $n_fail with every lane failing the certificate"
else echo "eligible entries: UNEXPECTED $n_default by default, $n_fail with every lane failing"; status=1; fi
build new
if [[ $(grep -c ' done in ' new.log || true) == 0 ]] && cmp -s new.table old/table; then echo "resume: finished jobs reused"
else echo "resume: JOBS RUN AGAIN"; status=1; fi
if NUBWA_BIN="$nubwa" EXACT_TABLE_TOOL="$tool" "$driver" -t 2 -r 30000 ref.fa ref.fa 150 x.table new.work 2> other.log; then
    echo "other arguments: NOT REFUSED"; status=1
else echo "other arguments: refused"; fi
exit $status
