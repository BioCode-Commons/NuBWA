#!/usr/bin/env bash
# Skipped-seed reruns of the chain-head schedule: when the purge loop is about to keep a seed the schedule
# skipped, the block is restored and extended again with the stock schedule. BWAOPT_BSW_LAZY_SKIP_TEST forces
# that: 1 leaves each block's first seed out, 2 the last head or eager seed of round 0. Mode 3 extends every
# deferred seed in round 1. The output must equal stock's, and modes 1 and 2 must report reruns.
# Usage: lazy_skip_rerun.sh STOCK NUBWA REF.fa R1.fq R2.fq WORKDIR
set -euo pipefail
stock=$1 nubwa=$2 ref=$3 r1=$4 r2=$5 work=$6
rm -rf "$work"; mkdir -p "$work"; cd "$work"
"$stock" mem -t 2 -K 1000000 "$ref" "$r1" "$r2" 2> /dev/null | grep -v '^@PG' > stock.sam
status=0
for mode in 1 2 3; do
    env BWAOPT_BSW_CHAIN_HEAD=1 BWAOPT_BSW_PATH_REPORT=1 BWAOPT_BSW_LAZY_SKIP_TEST=$mode "$nubwa" mem -t 2 -K 1000000 "$ref" "$r1" "$r2" \
        2> skip$mode.err | grep -v '^@PG' > skip$mode.sam
    same=identical; cmp -s stock.sam skip$mode.sam || { same=DIFFERENT; status=1; }
    reruns=$(grep -o 'lazy extension: [0-9]* blocks' skip$mode.err | grep -o '[0-9]*' || echo 0)
    grep -q 'chain-head schedule' skip$mode.err || { same="$same, chain-head schedule not active"; status=1; }
    if (( mode < 3 && reruns == 0 )); then same="$same, no rerun"; status=1; fi
    echo "skip-test $mode: $same (blocks rerun: $reruns)"
done
exit $status
