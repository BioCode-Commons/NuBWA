#!/usr/bin/env bash
# ASan repro for the batched mate-rescue overflow with long mates.
# usage: run_asan.sh <bwa-mem2 binary built with -fsanitize=address> <ref.fa (indexed)> <workdir>
# Stock bwa-mem2 (97978f9): heap-buffer-overflow in kswv::kswv512_16 (rowMax[-1] store)
# called from mem_sam_pe_batch, because nrow/ncol are int16_t and the rescue window
# is > 32767 bp (-I fixes the insert-size window to 28-42 kb, so the window is
# 14 kb + 30 kb). Fixed build: no ASan report, exit 0.
set -u
bin=$1; ref=$2; w=$3
mkdir -p "$w"
python3 "$(dirname "$0")/mk_reads.py" "$ref" "$w/long" 40
"$bin" mem -t 1 -K 100000000 -I 35000,1500,42000,28000 "$ref" "$w/long_R1.fq" "$w/long_R2.fq" > "$w/out.sam" 2> "$w/err.log"
rc=$?
echo "exit=$rc"
grep -m3 "ERROR: AddressSanitizer\|SUMMARY\|#[0-9] .* in kswv" "$w/err.log" || echo "no ASan report"
grep -c -v '^@' "$w/out.sam"
