#!/usr/bin/env bash
# SMEM-level and SAM-level differential test of the interleaved SMEM kernels.
# usage: test/smem_diff.sh <bwa-mem2 binary> <index prefix> <R1.fq[.gz]> <R2.fq[.gz]> <workdir> [threads]
# Runs the same binary with BWAOPT_SMEM_IMPL=stock (original kernels) and with
# the default interleaved kernels (SIMD and scalar occ counting), dumping every
# SMEM of every pass, then compares per-read SMEM sequences/multisets and SAMs.
set -euo pipefail
bin=$1; idx=$2; r1=$3; r2=$4; wd=$5; t=${6:-1}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$wd"
run() { # tag env...
  local tag=$1; shift
  env "$@" BWAOPT_SMEM_DUMP="$wd/dump.$tag.tsv" "$bin" mem -t "$t" -K 100000000 "$idx" "$r1" "$r2" \
      > "$wd/out.$tag.sam" 2> "$wd/err.$tag.log"
}
run stock BWAOPT_SMEM_IMPL=stock
run simd BWAOPT_SMEM_SIMD=1
run scalar BWAOPT_SMEM_SIMD=0
rc=0
for tag in simd scalar; do
  echo "== stock vs $tag"
  python3 "$here/smem_dump_cmp.py" "$wd/dump.stock.tsv" "$wd/dump.$tag.tsv" || rc=1
  if [ "$t" = 1 ]; then cmp "$wd/dump.stock.tsv" "$wd/dump.$tag.tsv" && echo "dump byte-identical" || rc=1; fi
  if diff <(grep -v '^@PG' "$wd/out.stock.sam") <(grep -v '^@PG' "$wd/out.$tag.sam") > /dev/null; then
    echo "SAM identical (ignoring @PG)"; else echo "SAM DIFFERS"; rc=1; fi
done
exit $rc
