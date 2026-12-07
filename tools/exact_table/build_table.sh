#!/usr/bin/env bash
# Builds the exact-read table of one read length for a whole index. The index
# contigs are split into ranges and the ranges into jobs. Each job is one
# aligner run in builder mode (src/exact_table_builder.h): it loads the index
# once and generates, aligns and builds every read of its ranges on all of its
# threads. `exact_table certify-job` certifies each job's ranges after its run
# has exited, and `exact_table assemble` writes OUT_TABLE and OUT_TABLE.meta.
set -euo pipefail
# Bash 4.4: empty arrays under set -u.
if (( BASH_VERSINFO[0] * 100 + BASH_VERSINFO[1] < 404 )); then
    echo "build_table: Bash 4.4 or newer is needed" >&2
    exit 2
fi

usage() {
    cat >&2 <<'HELP'
Usage: tools/exact_table/build_table.sh [-t THREADS] [-j JOBS] [-r RANGE_BASES] [-g JOB_BASES] [-k]
           INDEX_PREFIX REFERENCE.fa LENGTH OUT_TABLE WORKDIR

  -t THREADS      aligner threads per job (default: the CPUs available)
  -j JOBS         jobs that run at the same time, each with its own index (default 1)
  -r RANGE_BASES  reference positions per range (default 10000000)
  -g JOB_BASES    reference positions per job (default 200000000)
  -k              keep the range files and job logs in WORKDIR

REFERENCE.fa is the FASTA that the index was built from. WORKDIR must be new,
or hold an earlier run with the same arguments: its finished jobs are kept.
NUBWA_SIDECARS and the other launcher settings apply as for `nubwa mem`, and
NUBWA_BIN selects the executable. Build the tool first with `make exact-table`
(EXACT_TABLE_TOOL selects another build of it).
HELP
}

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool=${EXACT_TABLE_TOOL:-$here/exact_table}
launcher=$here/../nubwa
threads=$(nproc) jobs=1 range_bases=10000000 job_bases=200000000 keep=0
while getopts t:j:r:g:k option; do
    case $option in
        t) threads=$OPTARG ;;
        j) jobs=$OPTARG ;;
        r) range_bases=$OPTARG ;;
        g) job_bases=$OPTARG ;;
        k) keep=1 ;;
        *) usage; exit 2 ;;
    esac
done
shift $((OPTIND - 1))
if (( $# != 5 )); then usage; exit 2; fi
index=$1 reference=$2 length=$3 out=$4 work=$5
for value in "$threads" "$jobs" "$range_bases" "$job_bases" "$length"; do
    [[ $value =~ ^[1-9][0-9]*$ ]] || { usage; exit 2; }
done
if [[ ! -x $tool ]]; then
    echo "build_table: $tool is missing; run 'make exact-table'" >&2
    exit 2
fi
if [[ ! -f $reference || ! -f $index.ann ]]; then
    echo "build_table: cannot find $reference or $index.ann" >&2
    exit 2
fi

mkdir -p -- "$work"
work=$(cd -- "$work" && pwd)
arguments="index=$(readlink -f -- "$index.ann") reference=$(readlink -f -- "$reference") length=$length"
arguments+=" range_bases=$range_bases job_bases=$job_bases"
if [[ -e $work/plan.args ]]; then
    if [[ $(< "$work/plan.args") != "$arguments" ]]; then
        echo "build_table: $work holds a run with other arguments" >&2
        exit 2
    fi
else
    printf '%s\n' "$arguments" > "$work/plan.args"
fi
planned=$("$tool" plan "$index" "$length" "$range_bases" "$job_bases" "$work")
mapfile -t job_files <<< "$planned"
[[ -n $planned ]] || { echo "build_table: no job planned" >&2; exit 1; }

# One job: the aligner run, then certification once it has exited. The job's
# manifest (JOB.certified) is removed first and written last.
run_job() {
    local job=$1 start=$SECONDS
    rm -f -- "$job.certified" "$job.cert" "$job.built"
    if ! BWAOPT_EXACT_TABLE_BUILD=$job BWAOPT_EXACT_TABLE_CERT_LOG=$job.cert NUBWA_EXACT_TABLE=0 \
            "$launcher" mem -t "$threads" "$index" "$reference" > /dev/null 2> "$job.log"; then
        echo "build_table: the aligner run of $job failed; see $job.log" >&2
        return 1
    fi
    "$tool" certify-job "$job.built" "$job.cert" "$job.certified" > "$job.certify.log"
    echo "build_table: $(basename -- "$job") done in $((SECONDS - start)) s" >&2
}

# A job is kept when its range files are those of its manifest.
finished() {
    [[ -e $1.certified ]] && "$tool" verify-job "$1.certified" > /dev/null 2>&1
}

# Waits for one of the running jobs (their process IDs in `running`). Polls instead of `wait -n -p`, which
# needs Bash 5.1 (RHEL and Rocky Linux 8 have 4.4); Bash keeps an exited child's status for `wait PID`.
wait_one() {
    local pid done_pid= rest=()
    while [[ -z $done_pid ]]; do
        for pid in "${running[@]}"; do
            if ! kill -0 "$pid" 2> /dev/null; then
                done_pid=$pid
                break
            fi
        done
        [[ -n $done_pid ]] || sleep 1
    done
    wait "$done_pid" || status=1
    for pid in "${running[@]}"; do [[ $pid == "$done_pid" ]] || rest+=("$pid"); done
    running=("${rest[@]}")
}

status=0 running=()
for job in "${job_files[@]}"; do
    finished "$job" && continue
    (( ${#running[@]} < jobs )) || wait_one
    (( status == 0 )) || break
    run_job "$job" &
    running+=($!)
done
while (( ${#running[@]} )); do wait_one; done
if (( status != 0 )); then
    echo "build_table: a job failed; rerun the same command to resume" >&2
    exit 1
fi

manifests=()
for job in "${job_files[@]}"; do manifests+=("$job.certified"); done
"$tool" assemble "$index" "$out" "${manifests[@]}"
if (( ! keep )); then
    # Each manifest goes before its range files, so a job is never kept without them.
    for job in "${job_files[@]}"; do
        prefixes=()
        while read -r kind _ _ _ _ _ _ _ prefix; do
            if [[ $kind == range ]]; then prefixes+=("$prefix"); fi
        done < "$job.certified"
        rm -f -- "$job.certified"
        for prefix in "${prefixes[@]}"; do rm -f -- "$prefix.raw" "$prefix.bin" "$prefix.bin.meta"; done
        rm -f -- "$job" "$job.cert" "$job.built" "$job.log" "$job.certify.log"
    done
    rm -f -- "$work/plan.args"
    rmdir -- "$work" 2> /dev/null || true
fi
