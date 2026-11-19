#!/usr/bin/env bash
# Test the ordinary wrapper against the matched trim-only source.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
control=${1:?control src directory required}
out=${2:?output directory required}
export TMPDIR=${TMPDIR:?set workspace TMPDIR}
mkdir -p "$out"
CXX=${CXX:-g++-15}
flags=(-std=c++17 -O3 -g -fpermissive -mavx512bw -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1)
if [[ ${SANITIZE:-0} == 1 ]]; then
    flags+=(-O1 -fsanitize=address -fno-omit-frame-pointer)
fi
symbols=(-DBandedPairWiseSW=StockBSW -DsortPairsLen=stock_sortPairsLen -DsortPairsId=stock_sortPairsId)
"$CXX" "${flags[@]}" "${symbols[@]}" -I"$control" -DWRAP_NAME=stock_run -c "$here/wrap.cpp" -o "$out/stock_wrap.o"
python3 "$here/trace_pair8.py" "$control/bandedSWA.cpp" "$out/stock_traced.cpp"
"$CXX" "${flags[@]}" "${symbols[@]}" -I"$control" -c "$out/stock_traced.cpp" -o "$out/stock_traced.o"
"$CXX" "${flags[@]}" -DBWAOPT_BSW_PAIR8_TEST -DBWAOPT_BSW_PAIR8_TRACE -I"$root/src" -I"$here" \
    -c "$root/src/bandedSWA.cpp" -o "$out/production_traced.o"
"$CXX" "${flags[@]}" -I"$root/src" -c "$here/pair8_production.cpp" -o "$out/pair8_production.o"
"$CXX" "${flags[@]}" "$out"/{stock_wrap,stock_traced,production_traced,pair8_production}.o -o "$out/pair8_production"

"$CXX" "${flags[@]}" "${symbols[@]}" -I"$control" -c "$control/bandedSWA.cpp" -o "$out/stock_bsw.o"
"$CXX" "${flags[@]}" -I"$root/src" -c "$root/src/bandedSWA.cpp" -o "$out/production_bsw.o"
"$CXX" "${flags[@]}" -I"$root/src" -DWRAP_NAME=new_run -c "$here/wrap.cpp" -o "$out/new_wrap.o"
"$CXX" "${flags[@]}" -I"$root/src" -c "$here/bsw_test.cpp" -o "$out/bsw_test.o"
"$CXX" "${flags[@]}" "$out"/{stock_bsw,stock_wrap,production_bsw,new_wrap,bsw_test}.o -o "$out/bsw_test"
