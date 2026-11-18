#!/usr/bin/env bash
# Requires a BWAOPT_EXPERIMENTAL binary; compares exact pass dumps and SAM.
# Usage: binary index R1 R2|- workdir [threads] [stock binary] [slot width]
set -euo pipefail
bin=$1; idx=$2; r1=$3; r2=$4; wd=$5; t=${6:-1}; stock=${7:-}; k=${8:-16}
reads=("$r1"); [ "$r2" != "-" ] && reads+=("$r2")
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$wd"
rc=0

read -r -a opts <<< "${SMEM_DIFF_OPTS:-}"
rot_list=0,256,16,32
run() { # tag impl simd fastsort [rotate]
  local tag=$1 impl=$2 simd=$3 fsort=$4 rot=${5:-}
  local renv=(-u BWAOPT_SMEM_ROTATE)
  [ -n "$rot" ] && renv=(BWAOPT_SMEM_ROTATE="$rot")
  env "${renv[@]}" BWAOPT_SMEM_IMPL="$impl" BWAOPT_SMEM_SIMD="$simd" BWAOPT_SMEM_K="$k" \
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

run ref stock 0 0
grep -q "^\[SMEM\] kernels=stock" "$wd/err.ref.log" || { echo "Requires a clean BWAOPT_EXPERIMENTAL build"; exit 2; }
run simd batched 1 1
run scalar batched 0 1
run stocksort batched 1 0
run rot batched 1 1 "$rot_list"
sb=$(grep -m1 '^\[SMEM\]' "$wd/err.ref.log" | sed -n 's/.*simd_build=\([01]\).*/\1/p')
check_cfg ref "[SMEM] kernels=stock simd_build=$sb"
if [ "$sb" = 1 ]; then occ=simd; else occ=scalar; fi
check_cfg simd "[SMEM] kernels=batched K=$k occ=$occ simd_build=$sb sort=fast rotate=none"
check_cfg scalar "[SMEM] kernels=batched K=$k occ=scalar simd_build=$sb sort=fast rotate=none"
check_cfg stocksort "[SMEM] kernels=batched K=$k occ=$occ simd_build=$sb sort=stock rotate=none"
check_cfg rot "[SMEM] kernels=batched K=$k occ=$occ simd_build=$sb sort=fast rotate=$rot_list"
grep -q "^\[SMEM-ROT\] slot 1 variant 256:" "$wd/err.rot.log" || { echo "ROTATION DID NOT RUN A STOCK-SORT BLOCK"; rc=1; }

for tag in simd scalar stocksort rot; do
  echo "== dump: ref vs $tag"
  python3 "$here/smem_dump_cmp.py" "$wd/dump.ref.tsv" "$wd/dump.$tag.tsv" "$wd" || rc=1
  same_sam "$wd/out.ref.sam" "$wd/out.$tag.sam" "ref vs $tag"
done
if [ -n "$stock" ]; then
  "$stock" mem -t "$t" -K 100000000 "${opts[@]}" "$idx" "${reads[@]}" > "$wd/out.stockbin.sam" 2> "$wd/err.stockbin.log"
  for tag in ref simd scalar stocksort rot; do same_sam "$wd/out.stockbin.sam" "$wd/out.$tag.sam" "stock binary vs $tag"; done
fi
[ $rc = 0 ] && echo "ALL IDENTICAL" || echo "FAILURES"
exit $rc
