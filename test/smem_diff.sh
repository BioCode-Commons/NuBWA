#!/usr/bin/env bash
# SMEM-level and SAM-level differential test of the interleaved SMEM kernels.
#
# usage: test/smem_diff.sh <bwa-mem2 binary> <index prefix> <R1.fq[.gz]> <R2.fq[.gz] | -> <workdir>
#                          [threads] [independent stock binary] [K] [k-mer table k]
# (R2 = "-" runs single-end)
#
# Extra alignment options (e.g. "-k 5 -y 100") are taken from the
# SMEM_DIFF_OPTS environment variable and passed to every run, including the
# independent stock binary.
#
# Runs the binary five times with an explicit configuration each.
# BWAOPT_SMEM_IMPL / _SIMD / _K / _KMER / _KMER_K / _KMER_PASSES / _FASTSORT
# are always set and BWAOPT_SMEM_ROTATE is cleared (except in "rot"), so an
# inherited environment cannot change what is tested; each run's "[SMEM]"
# line (which prints the effective settings) is asserted.
#   ref    : BWAOPT_SMEM_IMPL=stock    (original kernels and sort, no k-mer table)
#   simd   : batched, SIMD occ, k-mer table (all passes), fast sort
#   scalar : batched, scalar occ, k-mer table (all passes), fast sort
#   nokt   : batched, SIMD occ, no k-mer table, stock sort
#   rot    : as simd, with BWAOPT_SMEM_ROTATE=0,1,256,16,32 (blocks rotate
#            through table on/off, stock sort, K = 8 / 12)
# Dumps hold passes 1-3 (before the sort) and pass 4 (the sorted array).
# checks the "[SMEM]" configuration line each run prints, compares every
# SMEM dump against ref (exact records, per block/pass order), and compares
# the SAMs byte-for-byte (minus @PG) against ref and, if given, against the
# output of an independent stock binary.
set -euo pipefail
bin=$1; idx=$2; r1=$3; r2=$4; wd=$5; t=${6:-1}; stock=${7:-}; k=${8:-16}; kk=${9:-KDEF}
[ "$kk" = KDEF ] && kk=$(sed -n 's/^#define SMEM_KT_K_DEFAULT \([0-9]*\).*/\1/p' "$(dirname "$0")/../src/FMI_search.h")
reads=("$r1"); [ "$r2" != "-" ] && reads+=("$r2")
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$wd"
rc=0

read -r -a opts <<< "${SMEM_DIFF_OPTS:-}"
rot_list=0,1,256,16,32
run() { # tag impl simd kmer fastsort [rotate]
  local tag=$1 impl=$2 simd=$3 kmer=$4 fsort=$5 rot=${6:-}
  local renv=(-u BWAOPT_SMEM_ROTATE)
  [ -n "$rot" ] && renv=(BWAOPT_SMEM_ROTATE="$rot")
  env "${renv[@]}" BWAOPT_SMEM_IMPL="$impl" BWAOPT_SMEM_SIMD="$simd" BWAOPT_SMEM_K="$k" \
      BWAOPT_SMEM_KMER="$kmer" BWAOPT_SMEM_KMER_K="$kk" BWAOPT_SMEM_KMER_PASSES=7 \
      BWAOPT_SMEM_FASTSORT="$fsort" BWAOPT_SMEM_DUMP="$wd/dump.$tag.tsv" \
      "$bin" mem -t "$t" -K 100000000 "${opts[@]}" "$idx" "${reads[@]}" > "$wd/out.$tag.sam" 2> "$wd/err.$tag.log"
}
echo "options: ${SMEM_DIFF_OPTS:-(defaults)}"
check_cfg() { # tag expected-line
  local got
  got=$(grep -m1 '^\[SMEM\]' "$wd/err.$1.log" || true)
  if [ "$got" = "$2" ]; then echo "config $1: $got"; else
    echo "CONFIG MISMATCH $1: expected '$2', got '$got'"; rc=1; fi
}
same_sam() { # a b label
  if cmp -s <(grep -v '^@PG' "$1") <(grep -v '^@PG' "$2"); then echo "SAM $3: identical (bytes, minus @PG)"
  else echo "SAM $3: DIFFERENT"; rc=1; fi
}

run ref stock 0 0 0
run simd batched 1 1 1
run scalar batched 0 1 1
run nokt batched 1 0 0
run rot batched 1 1 1 "$rot_list"
sb=$(grep -m1 '^\[SMEM\]' "$wd/err.ref.log" | sed -n 's/.*simd_build=\([01]\).*/\1/p')
check_cfg ref "[SMEM] kernels=stock simd_build=$sb"
if [ "$sb" = 1 ]; then occ=simd; else occ=scalar; fi
check_cfg simd "[SMEM] kernels=batched K=$k occ=$occ simd_build=$sb kmer=$kk passes=7 sort=fast rotate=none"
check_cfg scalar "[SMEM] kernels=batched K=$k occ=scalar simd_build=$sb kmer=$kk passes=7 sort=fast rotate=none"
check_cfg nokt "[SMEM] kernels=batched K=$k occ=$occ simd_build=$sb kmer=0 passes=0 sort=stock rotate=none"
check_cfg rot "[SMEM] kernels=batched K=$k occ=$occ simd_build=$sb kmer=$kk passes=7 sort=fast rotate=$rot_list"
grep -q "^\[SMEM-ROT\] slot 1 variant 1:" "$wd/err.rot.log" || { echo "ROTATION DID NOT RUN A NO-TABLE BLOCK"; rc=1; }

for tag in simd scalar nokt rot; do
  echo "== dump: ref vs $tag"
  python3 "$here/smem_dump_cmp.py" "$wd/dump.ref.tsv" "$wd/dump.$tag.tsv" "$wd" || rc=1
  same_sam "$wd/out.ref.sam" "$wd/out.$tag.sam" "ref vs $tag"
done
if [ -n "$stock" ]; then
  "$stock" mem -t "$t" -K 100000000 "${opts[@]}" "$idx" "${reads[@]}" > "$wd/out.stockbin.sam" 2> "$wd/err.stockbin.log"
  for tag in ref simd scalar nokt rot; do same_sam "$wd/out.stockbin.sam" "$wd/out.$tag.sam" "stock binary vs $tag"; done
fi
[ $rc = 0 ] && echo "ALL IDENTICAL" || echo "FAILURES"
exit $rc
