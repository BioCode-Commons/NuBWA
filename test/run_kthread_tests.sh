#!/usr/bin/env bash
# Exhaustively inject thread creation failures and verify exact work coverage.
set -euo pipefail
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <build directory>" >&2
    exit 2
fi
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$1"
out=$(cd "$1" && pwd)
"${CXX:-g++}" -std=c++17 -O2 -g -pthread \
    -I"$root/src" -I"$root/ext/safestringlib/include" \
    "$root/test/kthread_fail_test.cpp" "$root/src/kthread.cpp" \
    -Wl,--wrap=pthread_create -Wl,--wrap=pthread_join -o "$out/kthread_fail_test"
"$out/kthread_fail_test"
