#!/usr/bin/env bash
# Build test/bsw/bsw_test: stock BandedPairWiseSW (from git, upstream commit
# 97978f9) and the one in src/, linked side by side.
# Usage: test/bsw/build.sh [outdir]   (default: test/bsw/build)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out=${1:-$here/build}
CXX=${CXX:-g++-15}
FLAGS=${FLAGS:--O3 -g -mavx512bw}
mkdir -p "$out/stock"
git -C "$root" show 97978f9:src/bandedSWA.cpp > "$out/stock/bandedSWA.cpp"
git -C "$root" show 97978f9:src/bandedSWA.h > "$out/stock/bandedSWA.h"
git -C "$root" show 97978f9:src/macro.h > "$out/stock/macro.h"
S="-DBandedPairWiseSW=StockBSW -DsortPairsLen=stock_sortPairsLen -DsortPairsId=stock_sortPairsId"
$CXX $FLAGS $S -I"$out/stock" -c "$out/stock/bandedSWA.cpp" -o "$out/stock_bsw.o"
$CXX $FLAGS $S -I"$out/stock" -DWRAP_NAME=stock_run -c "$here/wrap.cpp" -o "$out/stock_wrap.o"
$CXX $FLAGS ${EXTRA:-} -I"$root/src" -c "$root/src/bandedSWA.cpp" -o "$out/new_bsw.o"
$CXX $FLAGS ${EXTRA:-} -I"$root/src" -DWRAP_NAME=new_run -c "$here/wrap.cpp" -o "$out/new_wrap.o"
$CXX $FLAGS -I"$root/src" -c "$here/bsw_test.cpp" -o "$out/bsw_test.o"
$CXX $FLAGS "$out"/*.o -o "$out/bsw_test"
echo "built $out/bsw_test"
