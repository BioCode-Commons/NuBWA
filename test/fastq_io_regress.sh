#!/bin/bash
# Differential tests for file, pipe and malformed FASTQ handling.
# Usage: test/fastq_io_regress.sh STOCK_BIN NEW_BIN REF.fa SRC_R1.fq SRC_R2.fq WORKDIR [CPULIST]
# ONLY=regex selects generated cases. QUICK=1 samples malformed cases.
set -u
if [[ $# -lt 6 || $# -gt 7 ]]; then
  echo "Usage: $0 STOCK_BIN NEW_BIN REF.fa SRC_R1.fq SRC_R2.fq WORKDIR [CPULIST]" >&2
  exit 2
fi
STOCK=$(realpath -e -- "$1") && NEW=$(realpath -e -- "$2") && REF=$(realpath -e -- "$3") &&
  S1=$(realpath -e -- "$4") && S2=$(realpath -e -- "$5") || exit 2
mkdir -p -- "$6" && W=$(realpath -e -- "$6") || exit 2
CPUS=${7:-$(python3 -c 'import os; print(",".join(map(str, sorted(os.sched_getaffinity(0))[:2])))')}
HERE=$(cd "$(dirname "$0")" && pwd)
CMP=${CMP:-$HERE/../bench/cmp_strict.sh}
TO=${TO:-900}
cd "$W" || exit 2
pass=0; failn=0; fails=()
rss_note=""

# run BIN TAG ARGS... : stdout -> TAG.sam (or -o file), stderr -> TAG.err, rc -> TAG.rc, max RSS KB -> TAG.rss
run() {
  local bin=$1 tag=$2; shift 2
  /usr/bin/time -f "%M" -o "$tag.rss" timeout "$TO" taskset -c "$CPUS" "$bin" mem "$@" > "$tag.sam" 2> "$tag.err"
  echo $? > "$tag.rc"
  tail -n1 "$tag.rss" > "$tag.rss1" 2>/dev/null; mv "$tag.rss1" "$tag.rss"
}
verdict() { # name
  local n=$1 rs rn msg
  rs=$(cat st.rc); rn=$(cat nw.rc)
  if [ "$rn" = 124 ]; then msg="TIMEOUT(new)"
  elif [ "$rs" = 124 ]; then msg="TIMEOUT(stock)"
  elif [ "$rs" != "$rn" ]; then msg="EXIT-STATUS stock=$rs new=$rn"
  elif [ "$rs" != 0 ]; then
    # Compare the actual fatal diagnostic, excluding ordinary progress/timers.
    # Both pipelines may terminate while earlier stdout is still being written.
    grep -E '^\[gzread\]|^\[[^]]+\] paired reads have different names:' st.err > st.fatal
    grep -E '^\[gzread\]|^\[[^]]+\] paired reads have different names:' nw.err > nw.fatal
    if [ -s st.fatal ] && cmp -s st.fatal nw.fatal; then
      pass=$((pass+1)); echo "PASS $n (rc=$rs, error diagnostic identical; partial stdout unspecified)"; return
    fi
    msg="ERROR-DIAGNOSTIC stock=$(cat st.fatal) new=$(cat nw.fatal)"
  else
    msg=$("$CMP" st.sam nw.sam 2>&1); local c=$?
    if [ $c -ne 0 ]; then
      # both may legitimately produce nothing (e.g. stock aborts before the header): then require both empty
      if [ ! -s st.sam ] && [ ! -s nw.sam ]; then msg=BOTH_EMPTY; c=0; fi
    fi
    [ $c -eq 0 ] && { pass=$((pass+1)); echo "PASS $n (rc=$rs, rss stock/new KB $(cat st.rss)/$(cat nw.rss))"; return; }
  fi
  failn=$((failn+1)); fails+=("$n"); echo "FAIL $n: $msg"
}
case_run() { # name  args...   (args: options then reference then inputs)
  local n=$1; shift
  run "$STOCK" st "$@"; run "$NEW" nw "$@"; verdict "$n"
}

# --- 1. generated cases
REFFA=$REF
if [ -z "${BIGC:-}" ]; then
  # SAM lines > 8 MiB cannot come from long reads (stock crashes in the kernels), so use -C with a huge
  # comment on a short unmapped read. Calibrate: line length = fixed + comment length.
  python3 - <<PY
import random
random.seed(1)
s="".join(random.choice("ACGT") for _ in range(100))
open("cal.fq","w").write("@bigread "+"x"*1000+"\n"+s+"\n+\n"+"F"*100+"\n")
PY
  taskset -c "$CPUS" timeout "$TO" "$STOCK" mem -C -t 2 "$REFFA" cal.fq 2>/dev/null | grep -v '^@' | head -1 > cal.line
  ll=$(wc -c < cal.line)   # includes newline
  if [ "$ll" -gt 1000 ]; then
    BIGC=$(( 1000 + (8*1024*1024) - ll )); export BIGC     # comment length giving a line of exactly 8 MiB (with newline)
    echo "calibrated BIGC=$BIGC (line $ll bytes for comment 1000)"
  else echo "WARN: big comment calibration failed (line $ll); skipping bigsam cases"; fi
fi
python3 "$HERE/fastq_io_gen.py" "$S1" "$S2" "$W" "$REFFA" || { echo "generator failed"; exit 2; }

n=0
while IFS='|' read -r name opts f1 f2; do
  n=$((n+1))
  if [ -n "${ONLY:-}" ] && ! [[ $name =~ $ONLY ]]; then continue; fi
  if [ -n "${QUICK:-}" ] && [[ $name == mal_* ]] && [ $((n % 4)) -ne 0 ]; then continue; fi
  # shellcheck disable=SC2086
  # Malformed records can shift many pair names; one worker makes the first
  # reported mismatch deterministic while testing the same parser behavior.
  ct=2; [[ $name == mal_* ]] && ct=1
  case_run "$name" -t "$ct" $opts "$REFFA" $f1 $f2
done < cases.tsv

# --- 2. thread counts with tiny and default K
for t in 1 8 16; do for K in "-K 100000000" "" "-K 3001"; do
  case_run "threads_t${t}_${K// /}" -t $t $K "$REFFA" ok_1.fq ok_2.fq
done; done

# --- 3. -o, interleaved with -o, stdin in either mate position, FIFO, process substitution
run "$STOCK" st -t 2 -o st_o.sam "$REFFA" ok_1.fq ok_2.fq; run "$NEW" nw -t 2 -o nw_o.sam "$REFFA" ok_1.fq ok_2.fq
cp st_o.sam st.sam; cp nw_o.sam nw.sam; verdict "opt_-o_file"; rm -f st_o.sam nw_o.sam
for pos in 1 2; do
  for b in st nw; do
    [ $b = st ] && bin=$STOCK || bin=$NEW
    if [ $pos = 1 ]; then cat ok_1.fq | /usr/bin/time -f "%M" -o $b.rss timeout "$TO" taskset -c "$CPUS" "$bin" mem -t 2 "$REFFA" - ok_2.fq > $b.sam 2> $b.err; echo $? > $b.rc
    else cat ok_2.fq | /usr/bin/time -f "%M" -o $b.rss timeout "$TO" taskset -c "$CPUS" "$bin" mem -t 2 "$REFFA" ok_1.fq - > $b.sam 2> $b.err; echo $? > $b.rc; fi
  done; verdict "stdin_mate$pos"
done
for b in st nw; do
  [ $b = st ] && bin=$STOCK || bin=$NEW
  rm -f f1.fifo f2.fifo; mkfifo f1.fifo f2.fifo
  cat ok_1.fq > f1.fifo & cat ok_2.fq > f2.fifo &
  /usr/bin/time -f "%M" -o $b.rss timeout "$TO" taskset -c "$CPUS" "$bin" mem -t 2 "$REFFA" f1.fifo f2.fifo > $b.sam 2> $b.err; echo $? > $b.rc
  wait; rm -f f1.fifo f2.fifo
done; verdict "fifo_PE"
for b in st nw; do
  [ $b = st ] && bin=$STOCK || bin=$NEW
  /usr/bin/time -f "%M" -o $b.rss timeout "$TO" taskset -c "$CPUS" "$bin" mem -t 2 "$REFFA" <(cat ok_1.fq) <(cat ok_2.fq) > $b.sam 2> $b.err; echo $? > $b.rc
done; verdict "procsubst_PE"
for b in st nw; do
  [ $b = st ] && bin=$STOCK || bin=$NEW
  cat ok_1.fq | /usr/bin/time -f "%M" -o $b.rss timeout "$TO" taskset -c "$CPUS" "$bin" mem -t 2 "$REFFA" /dev/stdin > $b.sam 2> $b.err; echo $? > $b.rc
done; verdict "dev_stdin_SE"
# stream fallback must be taken for pipes (the pipelined banner is printed only on the new path)
if grep -q "Pipelined I/O" nw.err; then echo "FAIL dev_stdin_uses_pipelined_path"; failn=$((failn+1)); fails+=(dev_stdin_path); fi
BWA_IO_STOCK=1 run "$NEW" nw -t 2 "$REFFA" ok_1.fq ok_2.fq; run "$STOCK" st -t 2 "$REFFA" ok_1.fq ok_2.fq; verdict "BWA_IO_STOCK_env"

for b in st nw; do
  [ $b = st ] && bin=$STOCK || bin=$NEW
  /usr/bin/time -f "%M" -o $b.rss timeout "$TO" taskset -c "$CPUS" "$bin" mem -t 2 "$REFFA" - ok_2.fq < ok_1.fq > $b.sam 2> $b.err; echo $? > $b.rc
done; verdict "stdin_redirected_file"
# --- 4. peak RSS for long reads: new must not exceed stock by more than 1.5 GiB
if [ -f long_1.fq ]; then
  run "$STOCK" st -t 2 -K 1000 "$REFFA" long_1.fq; run "$NEW" nw -t 2 -K 1000 "$REFFA" long_1.fq
  echo "long-read peak RSS KB: stock $(cat st.rss) new $(cat nw.rss)"
  if [ "$(cat nw.rss)" -gt $(( $(cat st.rss) + 1572864 )) ]; then echo "FAIL long_read_rss"; failn=$((failn+1)); fails+=(long_rss); fi
fi

echo "SUMMARY pass=$pass fail=$failn"
[ $failn -eq 0 ] && { echo ALL_PASS; exit 0; }
printf 'FAILED: %s\n' "${fails[@]}"; exit 1
