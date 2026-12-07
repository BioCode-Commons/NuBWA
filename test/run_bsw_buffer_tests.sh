#!/usr/bin/env bash
# Requires an AVX512BW libbwa.a build. Also runs the two callers of the buffer under sanitizers.
set -euo pipefail
if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <build directory>" >&2
    exit 2
fi
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$1"
out=$(cd "$1" && pwd)
cxx=${CXX:-g++}
flags=(-std=c++17 -O3 -g -fpermissive -mavx512bw -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1
       -I"$root/src" -I"$root/ext/safestringlib/include")
libs=(-L"$root" -lbwa -L"$root/ext/safestringlib" -lsafestring -lz -lpthread -lm)
san=(-fsanitize=address,undefined -fno-sanitize-recover=undefined)
"$cxx" "${flags[@]}" "$root/test/bsw_buffer_test.cpp" -Wl,--wrap=posix_memalign -o "$out/bsw_buffer_test"
"$out/bsw_buffer_test"
"$cxx" "${flags[@]}" "$root/test/bsw_buffer_paths_test.cpp" "${libs[@]}" -o "$out/bsw_buffer_paths_test"
"$out/bsw_buffer_paths_test"
"$cxx" "${flags[@]}" "${san[@]}" "$root/test/bsw_buffer_test.cpp" -Wl,--wrap=posix_memalign -o "$out/bsw_buffer_test.san"
"$out/bsw_buffer_test.san"
for src in bwamem bwamem_pair; do
    "$cxx" "${flags[@]}" "${san[@]}" -c "$root/src/$src.cpp" -o "$out/$src.san.o"
done
"$cxx" "${flags[@]}" "${san[@]}" "$root/test/bsw_buffer_paths_test.cpp" \
    "$out/bwamem.san.o" "$out/bwamem_pair.san.o" "${libs[@]}" -o "$out/bsw_buffer_paths_test.san"
"$out/bsw_buffer_paths_test.san"
