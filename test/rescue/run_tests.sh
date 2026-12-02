#!/bin/bash
# SAM-stage and mate-rescue equivalence tests against stock. Usage: test/rescue/run_tests.sh [build_dir]
# Needs libbwa.a from `make arch=avx512` in the repository root. For a build with BAM, sorting or SRA
# support, list the libraries it links in EXTRA_LIBS (htslib, libdeflate.a, libncbi-vdb.a).
set -euo pipefail
T=$(cd "$(dirname "$0")" && pwd); R=$(cd "$T/../.." && pwd)
B=${1:-$T/build}; mkdir -p "$B"
CXX=${CXX:-g++-15}
F="-std=c++17 -O2 -g -fpermissive -mavx512bw -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1 -I$R/src -I$R/ext/safestringlib/include -I$T"
L="-L$R -lbwa -L$R/ext/safestringlib -lsafestring ${EXTRA_LIBS:-} -lz -lpthread -lm -ldl"
[ -f "$R/libbwa.a" ] || { echo "build libbwa.a first (make arch=avx512 ...)"; exit 2; }
"$T/build_kswv_stock.sh" "$B"
$CXX $F "$T/sort_exact_test.cpp" -o "$B/sort_exact_test"
$CXX $F "$T/rescue_util_test.cpp" $L -o "$B/rescue_util_test"
$CXX $F "$T/dedup_test.cpp" $L -o "$B/dedup_test"
for v in plain asan; do
  X=""; [ $v = asan ] && X="-fsanitize=address -fno-omit-frame-pointer"
  $CXX $F -DKSWV_TEST_HOOKS $X -I"$B" -Dkswv=kswv_stock -c "$B/kswv_stock.cpp" -o "$B/kswv_stock.$v.o"
  $CXX $F -DKSWV_TEST_HOOKS $X -c "$R/src/kswv.cpp" -o "$B/kswv_new.$v.o"
  $CXX $F -DKSWV_TEST_HOOKS $X -I"$B" "$T/kswv_test.cpp" "$B/kswv_stock.$v.o" "$B/kswv_new.$v.o" -o "$B/kswv_test.$v"
  $CXX $F -DKSWV_TEST_HOOKS $X -I"$B" "$T/kswv8_test.cpp" "$B/kswv_stock.$v.o" "$B/kswv_new.$v.o" -o "$B/kswv8_test.$v"
done
"$B/sort_exact_test"
"$B/rescue_util_test"
"$B/dedup_test"
"$B/kswv_test.plain"
ASAN_OPTIONS=detect_leaks=0 "$B/kswv_test.asan" > "$B/kswv_test.asan.log" 2>&1 || { cat "$B/kswv_test.asan.log"; echo "FAIL kswv_test (ASan)"; exit 1; }
grep -q "kswv_test OK" "$B/kswv_test.asan.log" && ! grep -q "Sanitizer" "$B/kswv_test.asan.log" || { cat "$B/kswv_test.asan.log"; exit 1; }
echo "kswv_test (ASan) OK"
"$B/kswv8_test.plain" ${KSWV8_ITERS:-12000}
ASAN_OPTIONS=detect_leaks=0 "$B/kswv8_test.asan" ${KSWV8_ASAN_ITERS:-2000} > "$B/kswv8_test.asan.log" 2>&1 || { cat "$B/kswv8_test.asan.log"; echo "FAIL kswv8_test (ASan)"; exit 1; }
grep -q "kswv8_test OK" "$B/kswv8_test.asan.log" && ! grep -q "Sanitizer" "$B/kswv8_test.asan.log" || { cat "$B/kswv8_test.asan.log"; exit 1; }
echo "kswv8_test (ASan) OK: $(tail -1 "$B/kswv8_test.asan.log")"
echo "ALL RESCUE TESTS PASSED"
