#!/bin/bash
# Error-run contract and pool modes: stock against NEW on a small reference.
# usage: test/pool/err_regress.sh STOCK NEW REF SRC_R1.fq SRC_R2.fq WORKDIR [CPULIST]
# Successful stock run -> NEW exits 0 and is strictly identical (bench/cmp_strict.sh).
# Failing stock run    -> same exit status, the fatal message of stock with one
#                         thread (the first mismatched pair in batch order; stock's
#                         own multi-thread message depends on the schedule), and
#                         NEW stdout is a prefix that ends at a batch boundary and
#                         holds every older batch (prefix_check.py).
# Env: QUICK=1 runs fewer position cases. WORKDIR must not be under /tmp.
set -u
if [[ $# -lt 6 || $# -gt 7 ]]; then
  echo "usage: $0 STOCK NEW REF SRC_R1.fq SRC_R2.fq WORKDIR [CPULIST]" >&2
  exit 2
fi
STOCK=$(realpath -e -- "$1") && NEW=$(realpath -e -- "$2") && REF=$(realpath -e -- "$3") &&
  S1=$(realpath -e -- "$4") && S2=$(realpath -e -- "$5") || exit 2
mkdir -p -- "$6" && W=$(realpath -e -- "$6") || exit 2
CPUS=${7:-$(python3 -c 'import os; print(",".join(map(str, sorted(os.sched_getaffinity(0))[:2])))')}
HERE=$(cd "$(dirname "$0")" && pwd)
CMP=${CMP:-$HERE/../../bench/cmp_strict.sh}
TO=${TO:-900}
cd "$W" || exit 2
X="timeout $TO taskset -c $CPUS nice -n 19"
pass=0; failn=0; fails=()
python3 "$HERE/gen.py" "$S1" "$S2" "$W/in" || { echo "generator failed"; exit 2; }
cat > throttle.py <<'PY'
import sys, time
o = open(sys.argv[1], 'wb'); i = sys.stdin.buffer
while True:
    b = i.read(65536)
    if not b: break
    o.write(b); time.sleep(0.004)
PY

# stock reference, cached per argument key
stock_ref() { # key args...
  local key=$1; shift
  if [ ! -f "ref_$key.rc" ]; then
    $X "$STOCK" mem "$@" > "ref_$key.sam" 2> "ref_$key.err"; echo $? > "ref_$key.rc"
  fi
}
# NEW in one mode; uses OPTS; writes nw.sam nw.err nw.rc
run_new() {
  local mode=$1; shift
  local f1=$1 f2=${2:-}
  rm -f nw.sam nw.err nw.rc
  case $mode in
    default)  $X "$NEW" mem "${OPTS[@]}" "$REF" "$@" > nw.sam 2> nw.err; echo $? > nw.rc;;
    pool0)    BWAOPT_POOL=0 $X "$NEW" mem "${OPTS[@]}" "$REF" "$@" > nw.sam 2> nw.err; echo $? > nw.rc;;
    overlap0) BWAOPT_POOL_OVERLAP=0 $X "$NEW" mem "${OPTS[@]}" "$REF" "$@" > nw.sam 2> nw.err; echo $? > nw.rc;;
    stream0)  BWAOPT_POOL_STREAM=0 $X "$NEW" mem "${OPTS[@]}" "$REF" "$@" > nw.sam 2> nw.err; echo $? > nw.rc;;
    iostock)  BWA_IO_STOCK=1 $X "$NEW" mem "${OPTS[@]}" "$REF" "$@" > nw.sam 2> nw.err; echo $? > nw.rc;;
    one)      $X "$NEW" mem -1 "${OPTS[@]}" "$REF" "$@" > nw.sam 2> nw.err; echo $? > nw.rc;;
    ofile)    $X "$NEW" mem -o nw.sam "${OPTS[@]}" "$REF" "$@" 2> nw.err; echo $? > nw.rc;;
    stdin)    if [ -n "$f2" ]; then cat "$f1" | $X "$NEW" mem "${OPTS[@]}" "$REF" - "$f2" > nw.sam 2> nw.err; echo ${PIPESTATUS[1]} > nw.rc
              else cat "$f1" | $X "$NEW" mem "${OPTS[@]}" "$REF" - > nw.sam 2> nw.err; echo ${PIPESTATUS[1]} > nw.rc; fi;;
    fifo)     rm -f q1.fifo q2.fifo; mkfifo q1.fifo
              if [ -n "$f2" ]; then mkfifo q2.fifo; (cat "$f1" > q1.fifo 2>/dev/null &); (cat "$f2" > q2.fifo 2>/dev/null &)
                 $X "$NEW" mem "${OPTS[@]}" "$REF" q1.fifo q2.fifo > nw.sam 2> nw.err; echo $? > nw.rc
              else (cat "$f1" > q1.fifo 2>/dev/null &); $X "$NEW" mem "${OPTS[@]}" "$REF" q1.fifo > nw.sam 2> nw.err; echo $? > nw.rc; fi
              # unblock writers left behind by an early exit
              (timeout 5 cat q1.fifo > /dev/null 2>&1 &); [ -p q2.fifo ] && (timeout 5 cat q2.fifo > /dev/null 2>&1 &)
              sleep 1; rm -f q1.fifo q2.fifo;;
    slowout)  $X "$NEW" mem "${OPTS[@]}" "$REF" "$@" 2> nw.err | python3 throttle.py nw.sam; echo ${PIPESTATUS[0]} > nw.rc;;
    *) echo "bad mode $mode"; exit 2;;
  esac
}
verdict() { # name key
  local n=$1 key=$2 rs rn msg c
  rs=$(cat "ref_$key.rc"); rn=$(cat nw.rc)
  if [ "$rn" = 124 ]; then msg="TIMEOUT(new)"; c=1
  elif [ "$rs" != "$rn" ]; then msg="EXIT-STATUS stock=$rs new=$rn"; c=1
  elif [ "$rs" = 0 ]; then
    if [ ! -s "ref_$key.sam" ] && [ ! -s nw.sam ]; then msg=BOTH_EMPTY; c=0
    else msg=$($CMP "ref_$key.sam" nw.sam 2>&1); c=$?; fi
  else
    msg=$(python3 "$HERE/prefix_check.py" "ref_$key.sam" nw.sam "ref_$key.err" nw.err 2>&1); c=$?
  fi
  if [ $c -eq 0 ]; then pass=$((pass+1)); echo "PASS $n (rc=$rs) $msg"
  else failn=$((failn+1)); fails+=("$n"); echo "FAIL $n: $msg"; cp nw.err "fail_$n.err" 2>/dev/null; fi
}
case_run() { # name mode threads K opts files...
  local n=$1 mode=$2 t=$3 K=$4 opts=$5; shift 5
  local key; key=$(echo "$t $K $opts $*" | md5sum | cut -c1-12)
  OPTS=(-t "$t" -K "$K"); [ -n "$opts" ] && OPTS+=($opts)
  stock_ref "$key" "${OPTS[@]}" "$REF" "$@"
  if [ "$(cat "ref_$key.rc")" != 0 ] && [ "$t" != 1 ]; then
    # Error run: the reference is stock with one thread at the same -K (so the
    # same batches), whose message names the first mismatched pair in batch order.
    key=$(echo "1 $K $opts $*" | md5sum | cut -c1-12)
    OPTS=(-t 1 -K "$K"); [ -n "$opts" ] && OPTS+=($opts)
    stock_ref "$key" "${OPTS[@]}" "$REF" "$@"
    OPTS=(-t "$t" -K "$K"); [ -n "$opts" ] && OPTS+=($opts)
  fi
  run_new "$mode" "$@"
  verdict "$n:$mode:t$t" "$key"
}

# 1. every generated position case, default mode, t=4 (also t=1 and 16 for some)
while IFS='|' read -r name expect K opts files; do
  if [ -n "${QUICK:-}" ] && ! [[ $name =~ blk256|Klast|two|se_|p_mixed ]]; then continue; fi
  # shellcheck disable=SC2086
  case_run "$name" default 4 "$K" "$opts" $files
  if [[ $name =~ blk256_m1_qshort|Klast_m1_qmiss|two ]]; then
    # shellcheck disable=SC2086
    case_run "$name" default 1 "$K" "$opts" $files
    # shellcheck disable=SC2086
    case_run "$name" default 16 "$K" "$opts" $files
  fi
done < in/cases.tsv

# 2. pool and pipeline modes x {error, malformed but successful, clean, -p mixed, SE}
I=in
sel=("mal_K1500000_blk256_m1_qshort|1500000||$I/mal_K1500000_blk256_m1_qshort_1.fq $I/mal_K1500000_blk256_m1_qshort_2.fq"
     "mal_K3000000_Klast_m1_qmiss|3000000||$I/mal_K3000000_Klast_m1_qmiss_1.fq $I/mal_K3000000_Klast_m1_qmiss_2.fq"
     "mal_K1500000_blk512_m2_qshort|1500000||$I/mal_K1500000_blk512_m2_qshort_1.fq $I/mal_K1500000_blk512_m2_qshort_2.fq"
     "clean_PE|1500000||$I/ok_1.fq $I/ok_2.fq"
     "p_mixed_mal|300001|-p|$I/il_mixed_mal.fq"
     "se_mal|1500000||$I/se_mal.fq")
for m in pool0 overlap0 stream0 iostock one stdin fifo slowout ofile; do
  for s in "${sel[@]}"; do
    IFS='|' read -r name K opts files <<< "$s"
    # shellcheck disable=SC2086
    case_run "$name" $m 4 "$K" "$opts" $files
  done
done
# slow stdout with more threads and the default chunk size
case_run clean_PE_defK slowout 8 10000000 "" $I/ok_1.fq $I/ok_2.fq

# 3. many short runs (empty, 1 pair, around 512 reads), t = 1..40
head -n 4 $I/ok_1.fq > tiny1_1.fq; head -n 4 $I/ok_2.fq > tiny1_2.fq; : > empty.fq
for np in 255 256 257; do head -n $((np*4)) $I/ok_1.fq > tiny${np}_1.fq; head -n $((np*4)) $I/ok_2.fq > tiny${np}_2.fq; done
for t in 1 2 3 5 8 13 21 40; do
  for f in tiny1 tiny255 tiny256 tiny257; do
    case_run "cycle_$f" default $t 100000000 "" ${f}_1.fq ${f}_2.fq
  done
  case_run cycle_empty default $t 100000000 "" empty.fq
done

echo "SUMMARY pass=$pass fail=$failn"
[ $failn -eq 0 ] && { echo ALL_PASS; exit 0; }
printf 'FAILED: %s\n' "${fails[@]}"; exit 1
