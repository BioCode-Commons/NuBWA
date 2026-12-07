#!/usr/bin/env bash
# The launcher's memory check under a cgroup v2 limit (as set by Slurm): reclaimable page cache counts as free,
# mapped, dirty and throttled memory does not. Uses a fake cgroup tree, sparse index files and a stand-in
# binary that prints the exact-read table the launcher chose.
set -euo pipefail

root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT

GiB=$((1 << 30))
truncate -s $((GiB / 2)) "$work/ref.bwt.2bit.64"
truncate -s $((GiB / 4)) "$work/ref.0123"
truncate -s $((GiB / 4)) "$work/ref.pac"
truncate -s $((2 * GiB)) "$work/ref.exact-150"
echo read_length=150 > "$work/ref.exact-150.meta"
printf '@r1\n%s\n+\n%s\n' "$(printf 'A%.0s' {1..150})" "$(printf 'I%.0s' {1..150})" > "$work/r1.fq"
cp "$work/r1.fq" "$work/r2.fq"
printf '#!/bin/sh\necho "table=${BWAOPT_EXACT_TABLE:-off}"\n' > "$work/fake-bwa-mem2"
chmod +x "$work/fake-bwa-mem2"
echo 'MemAvailable: 104857600 kB' > "$work/meminfo"

# cgroup JOB_MAX JOB_CURRENT ACTIVE_FILE INACTIVE_FILE FILE_MAPPED [JOB_HIGH]
cgroup() {
    rm -rf -- "$work/sys"
    mkdir -p "$work/sys/job/step"
    echo '0::/job/step' > "$work/cgroup"
    echo "$1" > "$work/sys/job/memory.max"
    echo "$2" > "$work/sys/job/memory.current"
    echo "${6:-max}" > "$work/sys/job/memory.high"
    printf 'anon %s\nfile %s\nactive_file %s\ninactive_file %s\nfile_mapped %s\nfile_dirty 0\nfile_writeback 0\n' \
        $(($2 - $3 - $4)) $(($3 + $4)) "$3" "$4" "$5" > "$work/sys/job/memory.stat"
}

# expect WANT DESCRIPTION
expect() {
    local got
    got=$(PATH="${PATH}" NUBWA_BIN="$work/fake-bwa-mem2" NUBWA_TEST_CGROUP_ROOT="$work/sys" NUBWA_TEST_MEMINFO="$work/meminfo" \
          NUBWA_TEST_PROC_CGROUP="$work/cgroup" NUBWA_FM_CORE=0 \
          "$root/tools/nubwa" mem -t 1 -K 1000000 "$work/ref" "$work/r1.fq" "$work/r2.fq" 2> /dev/null)
    if [[ $got != "table=$1" ]]; then
        echo "FAIL: $2: expected table=$1, got $got" >&2
        exit 1
    fi
    echo "ok: $2"
}

run_cases() {
# Footprint: 1 GiB of index, 256 MiB of worker scratch and 48 MB of batches, plus the 2 GiB table.
cgroup $((8 * GiB)) $((7 * GiB)) $((3 * GiB)) $((3 * GiB)) 0
expect "$work/ref.exact-150" "7 of 8 GiB charged, 6 GiB of it clean page cache: the table fits"
cgroup $((8 * GiB)) $((7 * GiB)) $((3 * GiB)) $((3 * GiB)) $((6 * GiB))
expect off "the same cache mapped by running processes is not reclaimable"
cgroup $((8 * GiB)) $((7 * GiB)) $((3 * GiB)) $((3 * GiB)) 0 $((2 * GiB))
expect off "memory.high of 2 GiB limits the group"
cgroup $((8 * GiB)) $((7 * GiB)) 0 0 0
expect off "7 of 8 GiB charged with no page cache: the table does not fit"
cgroup $((8 * GiB)) $((2 * GiB)) 0 0 0
expect "$work/ref.exact-150" "2 of 8 GiB charged: the table fits"
# cgroup v1 (memory controller, as on many Slurm clusters): the limit is on the job; the step below it reports
# "no limit" as a number near 2^63. memory.stat has hierarchical total_* counters.
# cgroup_v1 JOB_LIMIT JOB_USAGE ACTIVE_FILE INACTIVE_FILE MAPPED_FILE
cgroup_v1() {
    rm -rf -- "$work/sys"
    local job=$work/sys/memory/slurm/uid_1000/job_7
    mkdir -p "$job/step_0"
    echo 9223372036854771712 > "$work/sys/memory/slurm/memory.limit_in_bytes"
    echo $((100 * GiB)) > "$work/sys/memory/slurm/memory.usage_in_bytes"
    echo "$1" > "$job/memory.limit_in_bytes"
    echo "$2" > "$job/memory.usage_in_bytes"
    printf 'cache %s\ntotal_cache %s\ntotal_rss %s\ntotal_active_file %s\ntotal_inactive_file %s\ntotal_mapped_file %s\ntotal_dirty 0\ntotal_writeback 0\n' \
        $(($3 + $4)) $(($3 + $4)) $(($2 - $3 - $4)) "$3" "$4" "$5" > "$job/memory.stat"
    echo 9223372036854771712 > "$job/step_0/memory.limit_in_bytes"
    echo "$2" > "$job/step_0/memory.usage_in_bytes"
    printf '12:pids:/slurm/uid_1000/job_7/step_0\n4:memory:/slurm/uid_1000/job_7/step_0\n1:name=systemd:/user.slice\n' \
        > "$work/cgroup"
}

cgroup_v1 $((8 * GiB)) $((7 * GiB)) $((3 * GiB)) $((3 * GiB)) 0
expect "$work/ref.exact-150" "cgroup v1: 7 of 8 GiB used, 6 GiB of it clean page cache: the table fits"
cgroup_v1 $((8 * GiB)) $((7 * GiB)) 0 0 0
expect off "cgroup v1: 7 of 8 GiB used with no page cache: the table does not fit"
cgroup_v1 $((8 * GiB)) $((7 * GiB)) $((3 * GiB)) $((3 * GiB)) $((6 * GiB))
expect off "cgroup v1: mapped page cache is not reclaimable"
cgroup_v1 $((8 * GiB)) $((2 * GiB)) 0 0 0
expect "$work/ref.exact-150" "cgroup v1: 2 of 8 GiB used: the table fits"
}

# The launcher's awk programs must give the same results with each awk a system may have.
tested=0
for variant in gawk mawk "busybox awk"; do
    command -v "${variant%% *}" > /dev/null || continue
    [[ $variant != "busybox awk" ]] || busybox awk 'BEGIN {}' 2> /dev/null || continue
    mkdir -p "$work/shim"
    printf '#!/bin/sh\nexec %s "$@"\n' "$variant" > "$work/shim/awk"
    chmod +x "$work/shim/awk"
    echo "== awk: $variant"
    PATH="$work/shim:$PATH" run_cases
    tested=$((tested + 1))
done
if (( tested == 0 )); then
    echo "== awk: system default"
    run_cases
fi
echo "launcher memory test passed ($tested awk variants)"
