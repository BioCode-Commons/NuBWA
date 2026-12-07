#!/usr/bin/env bash
# Chain-head schedule (BWAOPT_BSW_CHAIN_HEAD=1) against stock on paired reads, at 1 and 4 threads:
# plain; with BWAOPT_BSW_LAZY_SKIP_TEST=1 (each block's first seed is left out, so the purge loop must stop
# and the block must be extended again with the stock schedule); with BWAOPT_BSW_REGROUP_RERUN_TEST=3
# (the third certified kernel call of each block fails its certificate).
# Usage: chain_head_checks.sh STOCK NUBWA REF.fa R1.fq R2.fq WORKDIR
set -euo pipefail
stock=$1 nubwa=$2 ref=$3 r1=$4 r2=$5 work=$6
rm -rf "$work"; mkdir -p "$work"; cd "$work"
status=0
for t in 1 4; do
    "$stock" mem -t $t -K 1000000 "$ref" "$r1" "$r2" 2> /dev/null | grep -v '^@PG' > stock.sam
    for mode in plain skip-test rerun-test; do
        extra=(BWAOPT_BSW_CHAIN_HEAD=1 BWAOPT_BSW_PATH_REPORT=1)
        [[ $mode == skip-test ]] && extra+=(BWAOPT_BSW_LAZY_SKIP_TEST=1)
        [[ $mode == rerun-test ]] && extra+=(BWAOPT_BSW_REGROUP_RERUN_TEST=3)
        env "${extra[@]}" "$nubwa" mem -t $t -K 1000000 "$ref" "$r1" "$r2" 2> $mode.err | grep -v '^@PG' > $mode.sam
        same=identical; cmp -s stock.sam $mode.sam || { same=DIFFERENT; status=1; }
        grep -q 'chain-head schedule' $mode.err || { same="$same, chain-head mode not active"; status=1; }
        reruns=$(grep -o 'lazy extension: [0-9]* blocks' $mode.err | grep -o '[0-9]*' || echo 0)
        if [[ $mode == skip-test ]] && (( reruns == 0 )); then same="$same, no rerun"; status=1; fi
        echo "t$t $mode: $same (blocks extended again after a skipped seed: $reruns)"
    done
done
exit $status
