#!/usr/bin/env bash
# Runs test/smem_diff.sh once per alignment-option set, to cover option-
# dependent kernel paths, in particular the pass-3 table path that stops
# inside the table (minSeedLen = -k + 1 <= 12) and different pass-3
# thresholds (-y = max_mem_intv; -y 0 skips pass 3).
#
# usage: test/smem_diff_opts.sh <binary> <index> <R1> <R2|-> <workdir> [threads] [stock binary]
set -uo pipefail
bin=$1; idx=$2; r1=$3; r2=$4; wd=$5; t=${6:-1}; stock=${7:-}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$wd"
sets=("-k 1" "-k 5" "-k 11" "-k 12" "-k 13" "-k 19"
      "-k 1 -y 1000" "-k 5 -y 2" "-k 11 -y 1" "-k 11 -y 100000" "-k 12 -y 50"
      "-k 13 -y 1000" "-k 19 -y 1" "-k 19 -y 0" "-k 8 -y 0")
fail=0
for o in "${sets[@]}"; do
  d="$wd/$(echo "$o" | tr -d ' -')"
  echo "=== options: $o"
  if SMEM_DIFF_OPTS="$o" bash "$here/smem_diff.sh" "$bin" "$idx" "$r1" "$r2" "$d" "$t" "$stock" > "$d.log" 2>&1; then
    echo "ALL IDENTICAL"
  else
    echo "FAILURES (see $d.log)"; fail=1
  fi
  grep -E "^A: " "$d.log" | head -1
  rm -f "$d"/dump.*.tsv "$d"/out.*.sam
done
[ $fail = 0 ] && echo "OPTION MATRIX: ALL IDENTICAL" || echo "OPTION MATRIX: FAILURES"
exit $fail
