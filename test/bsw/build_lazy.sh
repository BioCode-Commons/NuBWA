#!/usr/bin/env bash
# Build test/bsw/lazy_test against an experimental (-DBWAOPT_EXPERIMENTAL)
# build of src/ (all objects except main.o).
# Usage: test/bsw/build_lazy.sh [outdir]   (default: test/bsw/build-lazy)
set -euo pipefail
# compiler temporaries stay in the workspace (not /tmp)
[ -d "$(dirname "$0")/../../../../tmp" ] && export TMPDIR=${TMPDIR:-$(cd "$(dirname "$0")/../../../../tmp" && pwd)}
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out=${1:-$here/build-lazy}
CXX=${CXX:-g++-15}
FLAGS="-std=c++17 -g -O3 -fpermissive -mavx512bw -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1 -DBWAOPT_EXPERIMENTAL"
INC="-I$root/src -I$root/ext/safestringlib/include"
mkdir -p "$out"
[ -f "$root/ext/safestringlib/libsafestring.a" ] || make -C "$root/ext/safestringlib" CC=${CC:-gcc-15} >/dev/null
objs=()
for f in fastmap bwtindex utils memcpy_bwamem kthread kstring ksw bntseq bwamem profiling bandedSWA \
         FMI_search read_index_ele bwamem_pair kswv bwa bwamem_extra kopen FMI_smem_batch pipeio; do
    $CXX -c $FLAGS $INC "$root/src/$f.cpp" -o "$out/$f.o" 2>/dev/null &
    objs+=("$out/$f.o")
    while [ $(jobs -r | wc -l) -ge ${JOBS:-2} ]; do sleep 0.2; done
done
wait
$CXX $FLAGS $INC "$here/lazy_test.cpp" "${objs[@]}" -L"$root/ext/safestringlib" -lsafestring -lz -lpthread -lm \
    -o "$out/lazy_test"
echo "built $out/lazy_test"
