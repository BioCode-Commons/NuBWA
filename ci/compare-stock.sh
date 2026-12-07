#!/usr/bin/env bash
# Builds stock BWA-MEM2 at NuBWA's base commit on this machine and compares its SAM with NuBWA's on the example
# data (@PG excluded), for every instruction set this CPU runs. This is the identity check that does not depend
# on a stored file: a platform's C library or compiler may change stock's output as well.
# Usage: ci/compare-stock.sh WORKDIR [MAKE ARGS...]
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
work=$1; shift
mkdir -p "$work"
if [[ ! -d $work/stock ]]; then
    git clone -q https://github.com/bwa-mem2/bwa-mem2.git "$work/stock"
    git -C "$work/stock" checkout -q 97978f9
    git -C "$work/stock" submodule update -q --init --recursive
    # Upstream's bundled safestringlib calls C library functions without their headers, an error since
    # GCC 14; the C compiler gets the older behaviour back.
    # Its makefile passes CC on unquoted, so the flag goes in through a wrapper.
    cc=cc
    for arg in "$@"; do [[ $arg != CC=* ]] || cc=${arg#CC=}; done
    printf '#!/bin/sh\nexec %s "$@" -Wno-error=implicit-function-declaration\n' "$cc" > "$work/stock-cc"
    chmod +x "$work/stock-cc"
    make -C "$work/stock" -j4 "$@" "CC=$work/stock-cc" > "$work/stock-build.log" 2>&1 ||
        { tail -40 "$work/stock-build.log"; exit 1; }
fi
cp "$root/example/ref.fa" "$work/ref.fa"
"$root/bwa-mem2" index "$work/ref.fa" > /dev/null 2>&1
status=0
# Every instruction set at 1, 2 and 4 threads, REPEAT times (default 3): an intermittent difference is caught.
for isa in sse41 sse42 avx avx2 avx512bw; do
    [[ -x $root/bwa-mem2.$isa && -x $work/stock/bwa-mem2.$isa ]] || continue
    # Only instruction sets this CPU and its OS enable (the kernel lists only usable ones).
    flag=${isa/sse41/sse4_1}; flag=${flag/sse42/sse4_2}
    grep -qw "$flag" /proc/cpuinfo || { echo "$isa: skipped, not available on this CPU"; continue; }
    same=0
    for rep in $(seq 1 "${REPEAT:-3}"); do
        for threads in 1 2 4; do
            if ! "$work/stock/bwa-mem2.$isa" mem -t "$threads" -K 100000 "$work/ref.fa" "$root/example/R1.fq" \
                    "$root/example/R2.fq" > "$work/stock.raw" 2> "$work/stock.err"; then
                echo "FAILED stock $isa (threads $threads)" >&2
                tail -5 "$work/stock.err" >&2
                status=1
                continue
            fi
            if ! NUBWA_BIN=$root/bwa-mem2.$isa "$root/tools/nubwa" mem -t "$threads" -K 100000 "$work/ref.fa" \
                    "$root/example/R1.fq" "$root/example/R2.fq" > "$work/nubwa.raw" 2> "$work/nubwa.err"; then
                echo "FAILED NuBWA $isa (threads $threads)" >&2
                tail -5 "$work/nubwa.err" >&2
                status=1
                continue
            fi
            grep -v '^@PG' "$work/stock.raw" > "$work/stock.$isa.sam" || true
            grep -v '^@PG' "$work/nubwa.raw" > "$work/nubwa.$isa.sam" || true
            if cmp -s "$work/stock.$isa.sam" "$work/nubwa.$isa.sam"; then
                same=$((same + 1))
            else
                echo "DIFFERENT $isa (threads $threads, repeat $rep): NuBWA and stock built here differ" >&2
                diff "$work/stock.$isa.sam" "$work/nubwa.$isa.sam" | head -20 >&2
                mkdir -p "$work/differences"
                cp "$work/stock.$isa.sam" "$work/differences/stock.$isa.t$threads.r$rep.sam"
                cp "$work/nubwa.$isa.sam" "$work/differences/nubwa.$isa.t$threads.r$rep.sam"
                status=1
            fi
        done
    done
    echo "$isa: $same of $((3 * ${REPEAT:-3})) runs identical to stock built here ($(grep -vc '^@' "$work/nubwa.$isa.sam") records)"
    if ! cmp -s "$work/stock.$isa.sam" "$root/example/expected.sam"; then
        echo "note $isa: stock built here differs from example/expected.sam:" >&2
        diff "$root/example/expected.sam" "$work/stock.$isa.sam" | head -10 >&2
    fi
done
exit $status
