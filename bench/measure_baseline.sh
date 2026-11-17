#!/usr/bin/env bash
set -euo pipefail
export TMPDIR=/home/wxedward/bwa-opt/tmp
export TMP="$TMPDIR" TEMP="$TMPDIR" GIT_OPTIONAL_LOCKS=0
exec taskset -c 46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-163 python3 /home/wxedward/bwa-opt/bench/measure_baseline.py "$@"
