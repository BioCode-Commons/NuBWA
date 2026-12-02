#!/usr/bin/env bash
# Coverage for the chain-head extension schedule against the reference REF (stock bwa-mem2 with F[ncol] zeroed and
# canonical padding lanes, see docs/05_Output_and_identity.md, "The reference build: stock with two fixes"). Equality is byte equality of the SAM after
# removing @PG lines.
# Each case also asserts the path the run took, from the "[BSW] schedule:" counters printed at exit.
# Fixture: two contigs with a duplicated segment; exact 150 bp pairs (exact-read table hits), pairs with
# mismatches and with indels (extension work, several seeds per chain, mixed diagonals), repeat pairs, reads
# with N, and a read across the contig boundary.
# NuBWA runs in a clean environment (env -i) with its built-in defaults, BWAOPT_BSW_PATH_REPORT=1, and the case's
# variables; $H names the chain-head schedule (the default) and $S the stock schedule (BWAOPT_BSW_CHAIN_HEAD=0).
# Assertions read the "[BSW] schedule:" and "[BSW] hooks:" lines: schedules are counted at the dispatch branch
# taken (attempted) and at blocks that needed no rerun (completed); every injected failure or omission must
# actually have fired.
# Usage: chain_head_coverage.sh REF_BIN NUBWA_BIN EXACT_TABLE_TOOL WORKDIR
set -euo pipefail
ref_bin=$1 nubwa=$2 tool=$3 work=$4
rm -rf "$work"; mkdir -p "$work" && cd "$work"
python3 -I - <<'PY'
import random
rng = random.Random(29)
B = 'ACGT'
rnd = lambda n: ''.join(rng.choice(B) for _ in range(n))
a = list(rnd(60000)); b = list(rnd(50000))
dup = rnd(600); a[20000:20600] = dup; b[30000:30600] = dup
a = ''.join(a); b = ''.join(b)
with open('ref.fa', 'w', encoding='utf-8') as f:
    for name, s in (('chrA', a), ('chrB', b)):
        f.write(f'>{name}\n' + '\n'.join(s[i:i+70] for i in range(0, len(s), 70)) + '\n')
comp = str.maketrans('ACGTN', 'TGCAN')
rc = lambda s: s.translate(comp)[::-1]
def mutate(s, n):
    s = list(s)
    for _ in range(n):
        i = rng.randrange(len(s)); s[i] = rng.choice([c for c in B if c != s[i]])
    return ''.join(s)
def indel(seq, p, ins):
    # 150 bases from p with a 2-5 base insertion or deletion in the middle
    k = rng.randint(2, 5); m = 60 + rng.randrange(30)
    if ins: return (seq[p:p+m] + rnd(k) + seq[p+m:p+150])[:150]
    return seq[p:p+m] + seq[p+m+k:p+150+k]
pairs = []
def add(name, s1, s2, flip=False):
    pairs.append((name, s2 if flip else s1, s1 if flip else s2))
for i in range(30):   # exact pairs: table hits
    s = a if i % 2 else b; p = 1500 + 1500 * i; ins = 400 + (i * 11) % 60
    add(f'ex{i:03d}', s[p:p+150], rc(s[p+ins-150:p+ins]), i % 3 == 0)
for i in range(120):  # mismatch pairs
    s = a if i % 2 else b; p = 700 + 390 * i; ins = 380 + (i * 13) % 90
    add(f'mm{i:03d}', mutate(s[p:p+150], 1 + i % 4), rc(mutate(s[p+ins-150:p+ins], i % 3)), i % 4 == 1)
for i in range(80):   # indel pairs
    s = a if i % 2 else b; p = 900 + 560 * i; ins = 420 + (i * 7) % 50
    add(f'id{i:03d}', indel(s, p, i % 2 == 0), rc(mutate(s[p+ins-150:p+ins], i % 2)), i % 5 == 2)
for i in range(16):   # repeat pairs inside the duplicated segment
    p = 20000 + 25 * i
    add(f'rp{i:03d}', mutate(a[p:p+150], i % 2), rc(a[p+300:p+450]) if p + 450 <= 20600 else rc(a[p+400:p+550]))
r1 = list(a[40000:40150]); r1[75] = 'N'
add('withN', ''.join(r1), rc(a[40300:40450]))
add('span', a[-100:] + b[:50], rc(b[200:350]))
q = 'I' * 150
with open('R1.fq', 'w', encoding='utf-8') as f1, open('R2.fq', 'w', encoding='utf-8') as f2, \
     open('inter.fq', 'w', encoding='utf-8') as fi:
    for name, s1, s2 in pairs:
        f1.write(f'@{name}\n{s1}\n+\n{q[:len(s1)]}\n'); f2.write(f'@{name}\n{s2}\n+\n{q[:len(s2)]}\n')
        fi.write(f'@{name}/1\n{s1}\n+\n{q[:len(s1)]}\n@{name}/2\n{s2}\n+\n{q[:len(s2)]}\n')
PY
# Retry fixture (tail.fa, tail.fq): 65 contigs each ending in a unique 147-base segment and AAAA, and 65
# single-end 150 bp reads = that segment + NAA. Each read gives one right extension task (h0 147, reference AAAA,
# query NAA), a word task; at -w 1 every such lane is extended again at band 2 (the retry threshold
# (w >> 1) + (w >> 2) is 0 there), so both band tries see 65 lanes, 64 removable by word compaction and a partial
# last group.
python3 -I - <<'PY2'
import random
rng = random.Random(31)
rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
with open('tail.fa', 'w', encoding='utf-8') as fa, open('tail.fq', 'w', encoding='utf-8') as fq:
    for i in range(65):
        seg = rnd(147)
        contig = rnd(300) + seg + 'AAAA'
        fa.write(f'>t{i:02d}\n' + '\n'.join(contig[k:k+70] for k in range(0, len(contig), 70)) + '\n')
        fq.write(f'@r{i:02d}\n{seg}NAA\n+\n{"I" * 150}\n')
PY2
"$ref_bin" index tail.fa > /dev/null 2>&1
"$ref_bin" index ref.fa > /dev/null 2>&1
samtools faidx ref.fa
# exact-read table for the fixture (stock schedule: builder runs ignore the scheduling variables)
: > table.bin; first=1
while read -r name len _; do
    samtools faidx ref.fa "$name" > "$name.fa"; rm -f "$name.cert"
    "$tool" generate "$name.fa" 150 0 "$len" |
        BWAOPT_EXACT_TABLE_CERT_LOG="$PWD/$name.cert" "$nubwa" mem -t 2 -K 20000000 ref.fa - 2> /dev/null |
        "$tool" build "$name.fa" 150 0 "$len" "$name.raw" > /dev/null
    "$tool" certify "$name.raw" 0 "$len" "$name.cert" "$name.bin" > /dev/null
    cat "$name.bin" >> table.bin
    if (( first )); then grep -E '^(options|pac_hash)=' "$name.bin.meta" > meta.head; first=0; fi
done < ref.fa.fai
{ echo read_length=150; cat meta.head; echo alt=0; awk '{print "contig=" $1 " " $2}' ref.fa.fai; } > table.bin.meta
status=0
BASE=(BWAOPT_BSW_PATH_REPORT=1)
echo "NuBWA environment: ${BASE[*]}"
sched() { { grep -o 'schedule: .*' "$1"; grep -o 'hooks: .*' "$1"; } | tr '\n' ' '; }
num() { grep -o "$2 [0-9]*" <<< "$1" | grep -o '[0-9]*$' | head -1 || true; }
# case NAME EXPECT ENV... -- ARGS...: EXPECT is a comma list of counter conditions (head, stock, headdone,
# stockdone, cert, skip, skipcert, tablefree, kept, injcert, injlive, injrerun, poison, omit, r1, compact,
# partial, each with >, = or < and a number), or builder (the builder message was printed).
case_() {
    local name=$1 expect=$2; shift 2
    local envs=(); while [[ $1 != -- ]]; do envs+=("$1"); shift; done; shift
    local inputs=(R1.fq R2.fq)
    [[ " $* " == *" -p "* ]] && inputs=(inter.fq)
    local fa=ref.fa
    if [[ " $* " == *" SE "* || " $* " == *" TAIL "* ]]; then
        [[ " $* " == *" SE "* ]] && inputs=(R1.fq)
        [[ " $* " == *" TAIL "* ]] && { inputs=(tail.fq); fa=tail.fa; }
        local a kept_args=(); for a in "$@"; do [[ $a == SE || $a == TAIL ]] || kept_args+=("$a"); done
        set -- "${kept_args[@]}"
    fi
    env -i PATH="$PATH" HOME="$HOME" TMPDIR="${TMPDIR:-$PWD}" "$ref_bin" mem "$@" $fa "${inputs[@]}" 2> /dev/null |
        grep -v '^@PG' > "$name.ref.sam"
    env -i PATH="$PATH" HOME="$HOME" TMPDIR="${TMPDIR:-$PWD}" "${BASE[@]}" "${envs[@]}" "$nubwa" mem "$@" $fa \
        "${inputs[@]}" 2> "$name.err" | grep -v '^@PG' > "$name.sam"
    local res=identical; cmp -s "$name.ref.sam" "$name.sam" || { res=DIFFERENT; status=1; }
    local s; s=$(sched "$name.err")
    local kept; kept=$(grep -o 'pairs kept [0-9]*' "$name.err" | grep -o '[0-9]*$' || echo 0)
    local c; for c in ${expect//,/ }; do
        # rec:ROUND:SIDE:WIDTH:TRY / recrr:...: an injection record with these fields ("any" matches all) and
        # live tasks > 0 (certificate injection, or the one inside a skipped-kept rerun)
        if [[ $c == rec:* || $c == recrr:* ]]; then
            local kind r sd wd tr what pat
            IFS=: read -r kind r sd wd tr <<< "$c"
            what=certificate; [[ $kind == recrr ]] && what='inside skipped-kept rerun'
            [[ $r == any ]] && r='[-0-9]*'; [[ $sd == any ]] && sd='[a-z]*'; [[ $wd == any ]] && wd='[0-9]*'; [[ $tr == any ]] && tr='[0-9]'
            pat="injection $what: call [0-9]*, round $r, side $sd, width $wd, band try $tr, live tasks [1-9]"
            grep -q "$pat" "$name.err" || { res="$res, no injection record $c"; status=1; }
            continue
        fi
        local key op want got=
        key=${c%%[<>=]*}; op=${c:${#key}:1}; want=${c:$((${#key}+1))}
        case $key in
            head) got=$(num "$s" 'chain-head blocks') ;;
            stock) got=$(num "$s" 'stock-schedule blocks') ;; cert) got=$(num "$s" 'certificate reruns') ;;
            skip) got=$(num "$s" 'skipped-kept reruns') ;; skipcert) got=$(num "$s" 'certificate failure inside') ;;
            tablefree) got=$(num "$s" 'table-free retries') ;; kept) got=$kept ;;
            headdone) got=$(grep -o 'rerun: chain-head [0-9]*' <<< "$s" | grep -o '[0-9]*$' || true) ;; stockdone) got=$(grep -o 'rerun: chain-head [0-9]*, stock [0-9]*' <<< "$s" | grep -o '[0-9]*$' || true) ;;
            injcert) got=$(num "$s" 'injected certificate failures') ;; injlive) got=$(num "$s" 'with live tasks') ;;
            injrerun) got=$(num "$s" 'inside a skipped-kept rerun') ;; poison) got=$(num "$s" 'poisoned extension calls') ;;
            omit) got=$(num "$s" 'seeds left out') ;; r1) got=$(num "$s" 'round-1 calls with tasks') ;;
            compact) got=$(num "$s" 'word-compacted calls') ;; partial) got=$(num "$s" 'with a partial last group') ;;
            partial0) got=$(grep -o 'by band try: try0 [0-9]*' "$name.err" | grep -o '[0-9]*$' || true) ;;
            partial1) got=$(grep -o 'try1 [0-9]*' "$name.err" | grep -o '[0-9]*$' || true) ;;
            # injection records with live tasks > 0 (any route; round R; inside the skipped-kept rerun)
            injrec) got=$(grep -c 'injection certificate: .*live tasks [1-9]' "$name.err" || true) ;;
            injrec0) got=$(grep -c 'injection certificate: .*round 0,.*live tasks [1-9]' "$name.err" || true) ;;
            injrec1) got=$(grep -c 'injection certificate: .*round 1,.*live tasks [1-9]' "$name.err" || true) ;;
            injrecrr) got=$(grep -c 'injection inside skipped-kept rerun: .*live tasks [1-9]' "$name.err" || true) ;;
            builder) grep -q 'table builder run' "$name.err" || { res="$res, no builder message"; status=1; }; continue ;;

        esac
        got=${got:-0}
        case $op in '>') (( got > want )) ;; '=') (( got == want )) ;; '<') (( got < want )) ;; esac ||
            { res="$res, $key=$got (want $op$want)"; status=1; }
    done
    echo "$name: $res [$s; table pairs kept $kept] $(grep -h '^\[BSW\] injection\|by band try' "$name.err" | tr '\n' ' ')"
}
T=BWAOPT_EXACT_TABLE=$PWD/table.bin H=BWAOPT_BSW_CHAIN_HEAD=1 S=BWAOPT_BSW_CHAIN_HEAD=0
for t in 1 4; do
  for K in 20000 1000000; do
    case_ stock-clean-t$t-K$K head=0,stock\>0,stockdone\>0,compact\>0 $S -- -t $t -K $K
    case_ poison-stock-clean-t$t-K$K head=0,stock\>0,poison\>0,compact\>0 BWAOPT_BSW_POISON_TEST=1 $S -- -t $t -K $K
    case_ stock-table-t$t-K$K head=0,stock\>0,kept\>0 $T $S -- -t $t -K $K
    case_ ch-t$t-K$K head\>0,headdone\>0,kept\>0 $T $H -- -t $t -K $K
    case_ ch-skip-rerun-cert-t$t-K$K omit\>0,skip\>0,injrerun\>0,recrr:-2:any:any:0,skipcert\>0,tablefree\>0 $T $H BWAOPT_BSW_LAZY_SKIP_TEST=1 BWAOPT_BSW_RERUN_CERT_FAIL_TEST=1 -- -t $t -K $K
    for rp in 0 1; do
      case_ ch-late-rp$rp-t$t-K$K omit\>0,skip\>0,kept\>0 $T $H BWAOPT_BSW_LAZY_SKIP_TEST=2 BWAOPT_RETAINED_PURGE=$rp -- -t $t -K $K
      case_ ch-first-rp$rp-t$t-K$K omit\>0,skip\>0 $H BWAOPT_BSW_LAZY_SKIP_TEST=1 BWAOPT_RETAINED_PURGE=$rp -- -t $t -K $K
    done
    case_ poison-stock-t$t-K$K head=0,stock\>0,poison\>0,kept\>0 BWAOPT_BSW_POISON_TEST=1 $T $S -- -t $t -K $K
    case_ poison-ch-t$t-K$K head\>0,headdone\>0,poison\>0 BWAOPT_BSW_POISON_TEST=1 $T $H -- -t $t -K $K
    case_ poison-ch-skip-t$t-K$K omit\>0,skip\>0,poison\>0 BWAOPT_BSW_POISON_TEST=1 $H BWAOPT_BSW_LAZY_SKIP_TEST=2 -- -t $t -K $K
  done
done
# Injected certificate failures, each required to be recorded with the expected round, side, width and band try
# and live tasks > 0. Try 0 is exercised on both sides and widths in rounds 0 and 1 without the table, and in
# round 0 with the table; try 1 once (the retry fixture); certification and rollback on try 1 are otherwise
# source-proved.
# (BWAOPT_BSW_REGROUP_RERUN_LIVE_TEST=N: the N-th checked call with live tasks, optionally in one round)
tuple=(x left:16 left:8 right:16 right:8)
for n in 1 2 3 4; do
    case_ ch-cert$n head\>0,rec:0:${tuple[$n]}:0,cert\>0 $H BWAOPT_BSW_REGROUP_RERUN_LIVE_TEST=$n BWAOPT_BSW_REGROUP_RERUN_LIVE_ROUND=0 -- -t 1 -K 1000000
    case_ ch-r1cert$n head\>0,r1\>0,rec:1:${tuple[$n]}:0,cert\>0 $H BWAOPT_BSW_LAZY_SKIP_TEST=3 BWAOPT_BSW_REGROUP_RERUN_LIVE_TEST=$n BWAOPT_BSW_REGROUP_RERUN_LIVE_ROUND=1 -- -t 1 -K 1000000
    case_ ch-cert$n-table head\>0,rec:0:${tuple[$n]}:0,tablefree\>0 $T $H BWAOPT_BSW_REGROUP_RERUN_LIVE_TEST=$n -- -t 1 -K 1000000
done
# the original call-count hook (empty calls count too) still works; here its call 1 has live tasks
case_ ch-cert1-anycall head\>0,rec:0:left:16:0,cert\>0 $H BWAOPT_BSW_REGROUP_RERUN_TEST=1 -- -t 1 -K 1000000
# a live try-1 injection: second live call of the retry fixture = right side, word width, band try 1
case_ ch-cert-try1 head\>0,rec:0:right:16:1,cert\>0 $H BWAOPT_BSW_REGROUP_RERUN_LIVE_TEST=2 -- -t 1 -K 1000000 -w 1 TAIL
# option families, scoring and bands (table refused for changed options; the schedule gate decides the rest)
for o in "-d 50" "-r 2.0" "-c 100" "-D 0.3" "-y 10" "-k 25" "-T 20" "-h 10" "-a" "-M" "-P" "-S" "-U 9"; do
    case_ "opt${o// /}" head\>0 $T $H -- -t 2 $o
done
for o in "-A 2" "-B 3" "-O 5" "-E 2" "-O 6,7" "-E 1,2" "-L 3" "-L 5,6"; do case_ "score${o// /}" head=0,stock\>0 $H -- -t 2 $o; done
case_ band-w0 head=0,stock\>0 $H -- -t 2 -w 0
case_ band-w1 head\>0 $H -- -t 2 -w 1
case_ band-w2 head\>0 $H -- -t 2 -w 2
case_ band-w16383 head\>0 $H -- -t 2 -w 16383
case_ band-w16384 head=0,stock\>0 $H -- -t 2 -w 16384
case_ single-end head\>0,headdone\>0 $T $H -- -t 2 SE
case_ interleaved head\>0,headdone\>0 $T $H -- -t 2 -p   # -p sets more than MEM_F_PE: table refused
# ALT contig (no table: the table refuses ALT indexes)
cp ref.fa.fai ref.fa.fai.keep
printf 'chrB\t0\tchrA\t1\t60\t50000M\t*\t0\t0\t*\t*\n' > ref.fa.alt
case_ alt head\>0 $H -- -t 2
rm -f ref.fa.alt
# builder runs ignore the scheduling variable
case_ builder builder,head=0,stock\>0 BWAOPT_EXACT_TABLE_CERT_LOG=$PWD/builder.cert $H -- -t 2
# Word compaction with a partial last SIMD group (the original tail is canonicalized). On the main fixture only band
# try 0 has one (an observation for this fixture). The retry fixture at -w 1 has one on both band tries under the
# chain-head schedule (65 right tasks per call). Under the stock schedule each of its reads also stages a second,
# contained seed whose right task joins the same word call (130 lanes) and does not compact; that run is checked for
# identity only.
case_ compact-partial-try0 stock\>0,partial0\>0 $S -- -t 1 -K 1000000
case_ compact-partial-try0-ch head\>0,partial0\>0 $H -- -t 1 -K 1000000
case_ compact-partial-try1-stock stock\>0 $S -- -t 1 -K 1000000 -w 1 TAIL
case_ compact-partial-try1-ch head\>0,partial0\>0,partial1\>0 $H -- -t 1 -K 1000000 -w 1 TAIL
exit $status
