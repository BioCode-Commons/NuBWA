#!/usr/bin/env bash
# The integrated sorter's arena budget under a memory cgroup limit, for cgroup v1 (as on many Slurm clusters)
# and cgroup v2: the job's clean page cache counts as free, so the arena is larger with it than without it.
# Usage: test/sort_budget_cgroup_test.sh EXECUTABLE
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
mapper=$(readlink -f -- "$1")
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
GiB=$((1 << 30))

cp "$root/example/ref.fa" "$work/ref.fa"
"$mapper" index "$work/ref.fa" > /dev/null 2>&1

# tree VERSION LIMIT USAGE CACHE: a job group with LIMIT and USAGE, CACHE bytes of it clean page cache.
tree() {
    rm -rf -- "$work/sys"
    local job
    if [[ $1 == v1 ]]; then
        job=$work/sys/memory/slurm/job_1
        mkdir -p "$job/step_0"
        echo "$2" > "$job/memory.limit_in_bytes"
        echo "$3" > "$job/memory.usage_in_bytes"
        printf 'total_rss %s\ntotal_cache %s\ntotal_active_file %s\ntotal_inactive_file 0\ntotal_mapped_file 0\ntotal_dirty 0\ntotal_writeback 0\n' \
            $(($3 - $4)) "$4" "$4" > "$job/memory.stat"
        echo 9223372036854771712 > "$job/step_0/memory.limit_in_bytes"
        echo "$3" > "$job/step_0/memory.usage_in_bytes"
        cp "$job/memory.stat" "$job/step_0/memory.stat"
        printf '5:cpu,cpuacct:/slurm/job_1/step_0\n4:memory:/slurm/job_1/step_0\n0::/user.slice\n' > "$work/cgroup"
    else
        job=$work/sys/job
        mkdir -p "$job/step"
        echo "$2" > "$job/memory.max"
        echo max > "$job/memory.high"
        echo "$3" > "$job/memory.current"
        printf 'anon %s\nfile %s\nactive_file %s\ninactive_file 0\nfile_mapped 0\nfile_dirty 0\nfile_writeback 0\n' \
            $(($3 - $4)) "$4" "$4" > "$job/memory.stat"
        echo "$3" > "$job/step/memory.current"
        cp "$job/memory.stat" "$job/step/memory.stat"
        echo '0::/job/step' > "$work/cgroup"
    fi
}

# budget VERSION: prints the arena budget of one run, and checks the run read the intended cgroup version.
budget() {
    local out=$work/run-$RANDOM
    mkdir "$out"
    NUBWA_TEST_CGROUP_ROOT=$work/sys NUBWA_TEST_PROC_CGROUP=$work/cgroup NUBWA_BIN=$mapper \
        "$root/tools/nubwa" run -t 2 -K 100000 --ref "$work/ref.fa" --fq "$root/example/R1.fq" "$root/example/R2.fq" \
        --sort coordinate -o "$out/out.bam" --tmp "$out" 2> "$out/err" || { cat "$out/err" >&2; exit 1; }
    local scope=cgroup
    [[ $1 == v2 ]] || scope=cgroup_v1
    grep -q "\[run\] sort arena $scope " "$out/err" || { echo "FAIL: no '$scope' line for $1" >&2; exit 1; }
    sed -n 's/.*\[run\] sort arena budget=\([0-9]*\).*/\1/p' "$out/err"
}

for version in v1 v2; do
    tree "$version" $((40 * GiB)) $((39 * GiB)) $((30 * GiB))
    with_cache=$(budget "$version")
    tree "$version" $((40 * GiB)) $((39 * GiB)) 0
    without_cache=$(budget "$version")
    if ! (( with_cache > without_cache )); then
        echo "FAIL: $version: budget with reclaimable cache $with_cache is not above $without_cache" >&2
        exit 1
    fi
    echo "ok: $version: arena budget $with_cache with 30 GiB clean page cache, $without_cache without"
done
echo "sort budget cgroup test passed"
