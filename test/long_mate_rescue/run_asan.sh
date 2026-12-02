#!/usr/bin/env bash
# ASan repro for the batched mate-rescue overflow with long mates.
# usage: run_asan.sh <bwa-mem2 binary built with -fsanitize=address> <ref.fa (indexed)> <workdir>
#
# 30 kb mates with -I 35000,1500,42000,28000 give rescue windows of 14 kb + 30 kb.
# kswv512_u8/16 take the block's longest window as int16_t nrow; 44 kb narrows to
# a negative nrow, and stock bwa-mem2 (97978f9) then stores rowMax[-1]
# (heap-buffer-overflow in kswv::kswv512_16, called from mem_sam_pe_batch).
# Fixed build: the narrowed behaviour is kept, the store lands in a spare row.
#
# Exit status: 0 only if bwa-mem2 exits 0, no sanitizer report is printed and the
# output has the expected number of records; 1 otherwise.
set -u
bin=$1; ref=$2; w=$3
mkdir -p "$w"
python3 "$(dirname "$0")/mk_reads.py" "$ref" "$w/long" 40 || { echo "FAIL: read generation"; exit 1; }
ASAN_OPTIONS=${ASAN_OPTIONS:-detect_leaks=0} "$bin" mem -t 1 -K 100000000 -I 35000,1500,42000,28000 "$ref" \
    "$w/long_R1.fq" "$w/long_R2.fq" > "$w/out.sam" 2> "$w/err.log"
rc=$?
echo "exit=$rc"
fail=0
if [ $rc -ne 0 ]; then echo "FAIL: bwa-mem2 exited with $rc"; fail=1; fi
if grep -qE "Sanitizer|runtime error:" "$w/err.log"; then
    grep -m3 -E "ERROR: |SUMMARY|#[0-9] .* in kswv" "$w/err.log"
    echo "FAIL: sanitizer report"; fail=1
fi
nrec=$(grep -c -v '^@' "$w/out.sam" || true)
echo "records=$nrec"
if [ "$nrec" -ne 80 ]; then echo "FAIL: expected 80 records"; fail=1; fi
[ $fail -eq 0 ] && echo "PASS"
exit $fail
