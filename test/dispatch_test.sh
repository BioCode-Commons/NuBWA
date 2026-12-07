#!/usr/bin/env bash
# The multi-ISA dispatcher picks an executable only for vector state the OS enables (XCR0), not just for the
# CPU's feature bits: in a VM or container that masks AVX-512 it must not start the AVX-512 executable.
# Skipped for single-ISA builds. Expectations are capped by what this host's CPU reports.
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
dispatcher=$root/bwa-mem2
if [[ ! -x $root/bwa-mem2.sse41 ]]; then
    echo "SKIP dispatcher test: not a multi-ISA build"
    exit 0
fi
picked() {
    NUBWA_TEST_XCR0=$1 "$dispatcher" version 2>&1 >/dev/null | sed -n 's/.*simd = \(\.[a-z0-9]*\).*/\1/p' | tail -n 1
}
flags=$(grep -m1 '^flags' /proc/cpuinfo)
has() { [[ " $flags " == *" $1 "* ]]; }
check() {   # check XCR0 WANT DESCRIPTION
    local got
    got=$(picked "$1")
    [[ $got == "$2" ]] || { echo "FAIL: $3: expected $2, got ${got:-nothing}" >&2; exit 1; }
    echo "ok: $3 -> $2"
}
best_sse=.sse41; has sse4_2 && best_sse=.sse42
check 0x3 "$best_sse" "no AVX state (XCR0=0x3)"
if has avx2; then
    check 0x7 .avx2 "AVX state but no AVX-512 state (XCR0=0x7)"
    check 0x27 .avx2 "partial AVX-512 state (XCR0=0x27)"
fi
if has avx512bw; then
    check 0xe7 .avx512bw "full AVX-512 state (XCR0=0xe7)"
fi
echo "dispatcher test passed"
