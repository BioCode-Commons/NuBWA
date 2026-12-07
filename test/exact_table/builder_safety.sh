#!/usr/bin/env bash
# Safety of the whole-table builder (tools/exact_table/build_table.sh) on a small synthetic reference with
# 40 exact FR pairs:
#  - publication: assemble stopped between the table and its .meta (as a crash there would) leaves the table
#    without a .meta, so a run does not use it; a table replaced while a run loads it is not used; a finished
#    table is used and the output is identical to stock; the lock file TABLE.lock stays next to the table;
#  - ALT contigs: the builder and the per-range procedure refuse an index with ALT contigs; with -j the
#    per-range procedure gives the bytes of the index without them;
#  - stale or damaged files: certify-job refuses a damaged raw file and the certificate log of another run;
#    assemble refuses a damaged range file, another range's file and jobs built from other reference bases;
#  - resume: a job whose range file is missing is run again, the others are kept; without -k the work
#    directory is removed;
#  - a reference without table reads (all N, or contigs shorter than the read length): an all-255 table that
#    a run uses, with output identical to stock.
# Usage: builder_safety.sh STOCK NUBWA EXACT_TABLE_TOOL WORKDIR
set -euo pipefail
stock=$1 nubwa=$2 tool=$3 work=$4
driver=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../tools/exact_table" && pwd)/build_table.sh
rm -rf "$work"; mkdir -p "$work" && cd "$work"
python3 -I - <<'PY'
import random
rng = random.Random(47)
rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
a, b = rnd(40000), rnd(30000)
def write(path, contigs):
    with open(path, 'w', encoding='utf-8') as f:
        for name, s in contigs:
            f.write(f'>{name}\n' + '\n'.join(s[i:i+60] for i in range(0, len(s), 60)) + '\n')
write('ref.fa', (('chrA', a), ('chrB', b)))
write('other.fa', (('chrA', a[:20000] + ('C' if a[20000] != 'C' else 'G') + a[20001:]), ('chrB', b)))  # one base changed
write('empty.fa', (('chrN', 'N' * 500), ('chrS', rnd(100))))
comp = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(comp)[::-1]
q = 'I' * 150
with open('R1.fq', 'w', encoding='utf-8') as f1, open('R2.fq', 'w', encoding='utf-8') as f2:
    for i in range(40):
        s, p = (a, 1000 + 900 * i) if i % 2 else (b, 1000 + 700 * i)
        ins = 420 + (i * 7) % 40
        f1.write(f'@p{i:02d}\n{s[p:p+150]}\n+\n{q}\n'); f2.write(f'@p{i:02d}\n{rc(s[p+ins-150:p+ins])}\n+\n{q}\n')
PY
for fa in ref other empty; do "$stock" index $fa.fa > /dev/null 2>&1; done
samtools faidx ref.fa
status=0
ok() { echo "$1: ok"; }
bad() { echo "$1: FAILED${2:+ ($2)}"; status=1; }
build() {   # build REF LENGTH OUT WORK [DRIVER OPTIONS...]
    local ref=$1 length=$2 out=$3 dir=$4; shift 4
    NUBWA_BIN="$nubwa" EXACT_TABLE_TOOL="$tool" "$driver" -t 2 -r 15000 -g 30000 "$@" $ref $ref $length "$out" "$dir"
}
align() {   # align INDEX TABLE TAG [ENV...]: stock and NuBWA with the table; the SAM must be identical
    local index=$1 table=$2 tag=$3; shift 3
    "$stock" mem -t 2 "$index" R1.fq R2.fq 2> /dev/null | grep -v '^@PG' > $tag.stock.sam
    env BWAOPT_EXACT_TABLE="$table" "$@" "$nubwa" mem -t 2 "$index" R1.fq R2.fq 2> $tag.err | grep -v '^@PG' > $tag.sam
    cmp -s $tag.stock.sam $tag.sam
}
mkdir -p tables
build ref.fa 150 tables/ref.exact w150 -k 2> w150.log
align ref.fa tables/ref.exact used && grep -q 'fast reads [1-9]' used.err && ok "finished table used" ||
    bad "finished table used" "$(grep -o 'fast reads.*\|not used.*' used.err | head -1)"
[[ -f tables/ref.exact.lock && -w tables/ref.exact.lock ]] && ok "lock file kept next to the table" ||
    bad "lock file kept next to the table"

# Publication: a 151 build into the same path, stopped after the table is renamed into place.
if EXACT_TABLE_ASSEMBLE_STOP_TEST=1 build ref.fa 151 tables/ref.exact w151 -k 2> w151.log; then
    bad "stopped publication" "assemble did not stop"
elif [[ ! -e tables/ref.exact.meta && $(stat -c %s tables/ref.exact) == 140000 ]] &&
     align ref.fa tables/ref.exact stopped && grep -q 'not used: .*cannot open its .meta file' stopped.err; then
    ok "stopped publication (151 bytes in place, no .meta, table not used)"
else bad "stopped publication"; fi
build ref.fa 151 tables/ref.exact w151 -k 2>> w151.log
grep -qx 'read_length=151' tables/ref.exact.meta && align ref.fa tables/ref.exact rebuilt &&
    ok "publication completed by a rerun" || bad "publication completed by a rerun"
build ref.fa 150 tables/ref.exact w150 -k 2>> w150.log
cp tables/ref.exact tables/replacement
if align ref.fa tables/ref.exact replaced BWAOPT_EXACT_TABLE_REPLACE_TEST=$PWD/tables/replacement &&
   grep -q 'not used: .*replaced while it was loaded' replaced.err && [[ ! -e tables/replacement ]]; then
    ok "table replaced while loaded: not used"
else bad "table replaced while loaded"; fi

# ALT contigs.
mkdir -p alt
for f in ref.fa.*; do ln -sf "../$f" alt/; done; ln -sf ../ref.fa alt/ref.fa
printf 'chrB\n' > alt/ref.fa.alt
if build alt/ref.fa 150 alt.exact walt 2> walt.log; then bad "builder on an ALT index" "not refused"
elif grep -q 'the index has ALT contigs' walt/job-*.txt.log; then ok "builder on an ALT index refused"
else bad "builder on an ALT index" "other failure"; fi
samtools faidx ref.fa chrB > chrB.fa
per_range_raw() {   # per_range_raw INDEX OUT [MEM OPTIONS...]: chrB 0-20000 with the per-range procedure
    local index=$1 out=$2; shift 2
    rm -f $out.cert
    "$tool" generate chrB.fa 150 0 20000 | BWAOPT_EXACT_TABLE_CERT_LOG=$PWD/$out.cert "$nubwa" mem "$@" -t 2 $index - 2> $out.err |
        "$tool" build chrB.fa 150 0 20000 $out.raw > /dev/null 2>> $out.err
}
if per_range_raw alt/ref.fa alt-range; then bad "per-range procedure on an ALT index" "not refused"
elif grep -q 'the index has ALT contigs' alt-range.err; then ok "per-range procedure on an ALT index refused"
else bad "per-range procedure on an ALT index" "other failure"; fi
per_range_raw ref.fa plain-range && per_range_raw alt/ref.fa alt-j-range -j && cmp -s plain-range.raw alt-j-range.raw &&
    ok "per-range procedure with -j: the bytes of the index without ALT contigs" || bad "per-range procedure with -j"

# Stale or damaged files.
job=w150/job-0001.txt
flip() { python3 -I -c "import sys; p=sys.argv[1]; d=bytearray(open(p,'rb').read()); d[100]^=1; open(p,'wb').write(bytes(d))" "$1"; }
read -r _ _ _ _ _ _ _ _ prefix < <(grep '^range' $job.built | head -1)
# A range of the same size elsewhere (chrB 0-15000), which holds other bytes.
read -r _ _ _ _ _ _ _ _ other < <(grep -h '^range chrB 0 ' w150/job-*.txt.built)
cmp -s $prefix.bin $other.bin && bad "test setup" "the two ranges hold the same bytes"
cp $prefix.raw raw.keep; flip $prefix.raw
if "$tool" certify-job $job.built $job.cert stale.certified > /dev/null 2> stale.err; then bad "damaged raw file" "accepted"
else grep -q 'is not the file of this run' stale.err && ok "damaged raw file refused" || bad "damaged raw file"; fi
cp raw.keep $prefix.raw
if "$tool" certify-job $job.built w151/job-0001.txt.cert stale.certified > /dev/null 2> stale.err; then bad "log of another run" "accepted"
else grep -q 'is not the log of the run' stale.err && ok "certificate log of another run refused" || bad "log of another run"; fi
manifests=(w150/job-*.txt.certified)
cp $prefix.bin bin.keep; flip $prefix.bin
if "$tool" assemble ref.fa x.exact "${manifests[@]}" > /dev/null 2> stale.err; then bad "damaged range file" "accepted"
else grep -q 'is not the file listed in' stale.err && ok "damaged range file refused" || bad "damaged range file"; fi
cp $other.bin $prefix.bin
if "$tool" assemble ref.fa x.exact "${manifests[@]}" > /dev/null 2> stale.err; then bad "another range's file" "accepted"
else grep -q 'is not the file listed in' stale.err && ok "another range's file refused" || bad "another range's file"; fi
cp bin.keep $prefix.bin
if "$tool" assemble other.fa x.exact "${manifests[@]}" > /dev/null 2> stale.err; then bad "other reference bases" "accepted"
else grep -q 'built from other reference bases' stale.err && ok "jobs of other reference bases refused" || bad "other reference bases"; fi

# Resume: the job whose range file is missing runs again.
cp tables/ref.exact before.exact
rm $prefix.bin
build ref.fa 150 tables/ref.exact w150 -k 2> resume.log
if [[ $(grep -c ' done in ' resume.log) == 1 ]] && grep -q "$(basename $job) done in" resume.log &&
   cmp -s before.exact tables/ref.exact; then ok "resume: the job with a missing range file ran again"
else bad "resume"; fi
build ref.fa 150 clean.exact wclean 2> clean.log
[[ ! -e wclean ]] && cmp -s clean.exact tables/ref.exact && ok "build without -k: work directory removed" ||
    bad "build without -k"

# No table reads.
build empty.fa 150 empty.exact wempty 2> empty.log
if python3 -I -c "import sys; d=open('empty.exact','rb').read(); sys.exit(0 if len(d) == 1200 and set(d) == {255} else 1)" &&
   grep -q '^options=a=1' empty.exact.meta && align empty.fa empty.exact empty &&
   grep -q 'empty.exact: read length 150' empty.err && ! grep -q 'not used' empty.err; then
    ok "reference without table reads: all-255 table used"
else bad "reference without table reads"; fi
exit $status
