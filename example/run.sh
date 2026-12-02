#!/usr/bin/env bash
# Builds the index of a 12 kb reference, aligns 1,024 read pairs with NuBWA and compares the SAM with
# example/expected.sam, which stock BWA-MEM2 2.3 wrote for the same command (@PG lines removed).
# Usage: example/run.sh [WORKDIR]   (default: example/work). Build NuBWA with make first.
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
nubwa=$here/../tools/nubwa
work=${1:-$here/work}
mkdir -p -- "$work"
cp -- "$here/ref.fa" "$work/ref.fa"
"$nubwa" index "$work/ref.fa" > "$work/index.log" 2>&1
# A fixed batch size (-K) makes the output independent of the thread count.
"$nubwa" mem -t 4 -K 100000 "$work/ref.fa" "$here/R1.fq" "$here/R2.fq" 2> "$work/mem.log" |
    grep -v '^@PG' > "$work/out.sam"
if cmp -s "$here/expected.sam" "$work/out.sam"; then
    echo "OK: $(grep -vc '^@' "$work/out.sam") alignments, identical to stock BWA-MEM2 (@PG excluded)"
else
    echo "DIFFERENT: compare $work/out.sam with $here/expected.sam" >&2
    exit 1
fi
