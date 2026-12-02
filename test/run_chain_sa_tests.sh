#!/usr/bin/env bash
# Run differential tests after a normal AVX512BW build of libbwa.a.
# Usage: test/run_chain_sa_tests.sh <small index prefix> <different index prefix> <build directory>
set -euo pipefail
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <small index prefix> <different index prefix> <build directory>" >&2
    exit 2
fi
root=$(cd "$(dirname "$0")/.." && pwd)
index=$1
other_index=$2
mkdir -p "$3"
out=$(cd "$3" && pwd)
CXX=${CXX:-g++-15}
[ -f "$root/libbwa.a" ] || { echo "Build libbwa.a with arch=avx512 first" >&2; exit 2; }
# The scalar oracle is deliberately frozen independently of the candidate walk.
python3 - "$root/src/FMI_search.cpp" <<'ORACLE'
import hashlib, sys
from pathlib import Path
source = Path(sys.argv[1]).read_text().replace('\r\n', '\n')
start = source.index('int64_t FMI_search::call_one_step(')
end = source.index('\n}', start) + 2
expected = '6068fae250f2dc83f0c8d55f4ad318fa35a7e00fcaa9394794d1a66aae55012f'
if hashlib.sha256(source[start:end].encode()).hexdigest() != expected:
    raise SystemExit('The frozen scalar SA oracle changed; review its semantics before running this test')
print('PASS: frozen scalar SA oracle SHA256 ' + expected)
ORACLE
flags=(-std=c++17 -O2 -g -mavx512bw -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1
       -I"$root/src" -I"$root/ext/safestringlib/include")
"$CXX" "${flags[@]}" -ffunction-sections -fdata-sections "$root/test/chain_flt_test.cpp" \
    -Wl,--gc-sections -lpthread -o "$out/chain_flt_test"
"$CXX" "${flags[@]}" -DSA_TEST_ALLOC_FAILURE -Wl,--wrap=posix_memalign \
    "$root/test/sa_lookup_test.cpp" -L"$root" -lbwa \
    -L"$root/ext/safestringlib" -lsafestring -lz -lpthread -lm -o "$out/sa_lookup_test"
"$out/chain_flt_test"
"$out/sa_lookup_test" "$index" "$other_index"
"$CXX" "${flags[@]}" -fsanitize=undefined -fno-sanitize-recover=undefined \
    -ffunction-sections -fdata-sections "$root/test/chain_flt_test.cpp" \
    -Wl,--gc-sections -lpthread -o "$out/chain_flt_test.ubsan"
"$out/chain_flt_test.ubsan"
