#!/usr/bin/env bash
# Link the stock and NuBWA BandedPairWiseSW implementations for comparison.
# The stock test oracle explicitly zeroes F[ncol] without an int16 loop overflow.
# NuBWA's kernels are built with the AVX-512BW release macros of the Makefile.
# Usage: test/bsw/build.sh [outdir]   (default: test/bsw/build)
# Run: bsw_test regress; BSW_TEST_NO_STATE=1 bsw_test synth SEED BATCHES
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out=${1:-$here/build}
CXX=${CXX:-g++-15}
FLAGS=${FLAGS:--std=c++17 -O3 -g -mavx512bw}
mkdir -p "$out/stock"
git -C "$root" show 97978f9:src/bandedSWA.cpp > "$out/stock/bandedSWA.cpp"
git -C "$root" show 97978f9:src/bandedSWA.h > "$out/stock/bandedSWA.h"
git -C "$root" show 97978f9:src/macro.h > "$out/stock/macro.h"
python3 - "$out/stock/bandedSWA.cpp" <<'PY'
import sys
p = sys.argv[1]
s = open(p, 'rb').read()
k = s.index(b'void BandedPairWiseSW::smithWaterman512_16(')
old = b'    for(j = 0; j < ncol; j++)\r\n        _mm512_store_si512((__m512i *)(F + j * SIMD_WIDTH16), zero512);\r\n'
i = s.index(old, k)
new = old + b'    _mm512_store_si512((__m512i *)(F + (int32_t) ncol * SIMD_WIDTH16), zero512);  // F[ncol] = 0\r\n'
open(p, 'wb').write(s[:i] + new + s[i + len(old):])
PY
S="-DBandedPairWiseSW=StockBSW -DsortPairsLen=stock_sortPairsLen -DsortPairsId=stock_sortPairsId"
$CXX $FLAGS $S -I"$out/stock" -c "$out/stock/bandedSWA.cpp" -o "$out/stock_bsw.o"
$CXX $FLAGS $S -I"$out/stock" -DWRAP_NAME=stock_run -c "$here/wrap.cpp" -o "$out/stock_wrap.o"
RELEASE="-DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1 -DBWAOPT_BSW_TAIL -DBWAOPT_BSW_GEOMETRY
    -DBWAOPT_BSW_ROW_ENDPOINTS -DBWAOPT_BSW_ROW_RANGE_MASK -DBWAOPT_NATIVE8_GEOMETRY -DBWAOPT_BSW_COMPACT_UNGAPPED_VECTOR"
$CXX $FLAGS $RELEASE ${EXTRA:-} -I"$root/src" -c "$root/src/bandedSWA.cpp" -o "$out/new_bsw.o"
for f in utils memcpy_bwamem; do
    $CXX $FLAGS -I"$root/src" -I"$root/ext/safestringlib/include" -c "$root/src/$f.cpp" -o "$out/$f.o"
done
$CXX $FLAGS $RELEASE ${EXTRA:-} -I"$root/src" -DWRAP_NAME=new_run -c "$here/wrap.cpp" -o "$out/new_wrap.o"
$CXX $FLAGS -I"$root/src" -c "$here/bsw_test.cpp" -o "$out/bsw_test.o"
$CXX $FLAGS "$out"/*.o "$root/ext/safestringlib/libsafestring.a" -lz -o "$out/bsw_test"
echo "built $out/bsw_test"
