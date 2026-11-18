#!/usr/bin/env bash
# Build test/bsw/bsw_test: the reference BandedPairWiseSW and the one in src/,
# linked side by side.  The reference is stock (upstream 97978f9, from git) with
# F[ncol] zeroed in the AVX-512 16-bit kernel, as in build/stock-z (the
# project's reference semantics, bench/FNCOL0_EVIDENCE.md); stock-z writes
# "j <= ncol", here an explicit store (no int16 wrap at ncol = 32767).
# Usage: test/bsw/build.sh [outdir]   (default: test/bsw/build)
set -euo pipefail
# compiler temporaries stay in the workspace (not /tmp)
[ -d "$(dirname "$0")/../../../../tmp" ] && export TMPDIR=${TMPDIR:-$(cd "$(dirname "$0")/../../../../tmp" && pwd)}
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
new = old + b'    _mm512_store_si512((__m512i *)(F + (int32_t) ncol * SIMD_WIDTH16), zero512);  // stock-z\r\n'
open(p, 'wb').write(s[:i] + new + s[i + len(old):])
PY
S="-DBandedPairWiseSW=StockBSW -DsortPairsLen=stock_sortPairsLen -DsortPairsId=stock_sortPairsId"
$CXX $FLAGS $S -I"$out/stock" -c "$out/stock/bandedSWA.cpp" -o "$out/stock_bsw.o"
$CXX $FLAGS $S -I"$out/stock" -DWRAP_NAME=stock_run -c "$here/wrap.cpp" -o "$out/stock_wrap.o"
$CXX $FLAGS ${EXTRA:-} -I"$root/src" -c "$root/src/bandedSWA.cpp" -o "$out/new_bsw.o"
$CXX $FLAGS ${EXTRA:-} -I"$root/src" -DWRAP_NAME=new_run -c "$here/wrap.cpp" -o "$out/new_wrap.o"
$CXX $FLAGS -I"$root/src" -c "$here/bsw_test.cpp" -o "$out/bsw_test.o"
$CXX $FLAGS "$out"/*.o -o "$out/bsw_test"
echo "built $out/bsw_test"
