#!/usr/bin/env bash
# Compare the guarded pilot against the ordinary f2366e0 wrapper.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out=${1:?output directory required}
export TMPDIR=${TMPDIR:?set workspace TMPDIR}
mkdir -p "$out/control"
git -C "$root" archive f2366e0 src | tar -x -C "$out/control"
CXX=${CXX:-g++-15}
flags=(-std=c++17 -O3 -g -fpermissive -mavx512bw -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1)
symbols=(-DBandedPairWiseSW=StockBSW -DsortPairsLen=stock_sortPairsLen -DsortPairsId=stock_sortPairsId)
pilot=-DBWAOPT_BSW_TAIL_PILOT
stats=-DBWAOPT_BSW_TAIL_STATS
trace=-DBWAOPT_BSW_TAIL_TRACE

pids=()
compile() {
    local name=$1
    shift
    "$CXX" "${flags[@]}" "$@" -o "$out/$name.o" > "$out/$name.build.log" 2>&1 &
    pids+=("$!")
}
finish_compiles() {
    local status=0 pid
    for pid in "${pids[@]}"; do wait "$pid" || status=1; done
    pids=()
    return "$status"
}
compile stock_bsw "${symbols[@]}" -I"$out/control/src" -c "$out/control/src/bandedSWA.cpp"
compile stock_wrap "${symbols[@]}" -I"$out/control/src" -DWRAP_NAME=stock_run -c "$here/wrap.cpp"
compile new_wrap -I"$root/src" -DWRAP_NAME=new_run -c "$here/wrap.cpp"
compile bsw_test -I"$root/src" -c "$here/bsw_test.cpp"
finish_compiles
compile pilot -I"$root/src" "$pilot" -c "$root/src/bandedSWA.cpp"
compile control_stats -I"$root/src" "$stats" -c "$root/src/bandedSWA.cpp"
compile pilot_stats -I"$root/src" "$pilot" "$stats" -c "$root/src/bandedSWA.cpp"
compile observer -I"$root/src" "$pilot" "$stats" -DBWAOPT_BSW_TAIL_OBSERVER -c "$root/src/bandedSWA.cpp"
finish_compiles
for arm in pilot control_stats pilot_stats observer; do
    "$CXX" "${flags[@]}" "$out"/{stock_bsw,stock_wrap,new_wrap,bsw_test}.o "$out/$arm.o" -o "$out/$arm"
done
compile control_trace -I"$root/src" "${symbols[@]}" "$trace" -c "$root/src/bandedSWA.cpp"
compile pilot_trace -I"$root/src" "$pilot" "$stats" "$trace" -c "$root/src/bandedSWA.cpp"
compile pair8_tail_test -I"$root/src" -c "$here/pair8_tail_test.cpp"
compile tail_wrap -I"$root/src" -DWRAP_NAME=new_run -DBWAOPT_BSW_TAIL_WRAP_TEST -c "$here/wrap.cpp"
finish_compiles
"$CXX" "${flags[@]}" "$out"/{stock_wrap,tail_wrap,control_trace,pilot_trace,pair8_tail_test}.o -o "$out/pair8_tail_test"
