"""Audit P1d acceptance evidence and generate the merge report."""
import hashlib
import json
from datetime import datetime
from statistics import median
from policy import ROOT
from p1d_run import BASE, CPUS16, CPUS32
W=ROOT/'wt/p1-merge'
PROCESS='PROCESS() (Total compute time + (read + SAM) IO time)'
FIELDS=('Wall','PROCESS','Load','Sys','SMEM','SAL','BSW','SAM','RSS')

def load(name):
    d=BASE/name
    m=json.loads((d/'metrics.json').read_text())
    gate=json.loads((d/'identity.json').read_text())
    assert gate['exit_code']==0 and gate['identical']=='yes',name
    assert m['exit_code']==0 and m['memory_cap']=='40G',name
    assert m['mem_available_start_gib']>=30,name
    assert m['cpulist']=={8:'46,47,48,53,54,55,60,61',16:CPUS16,32:CPUS32}[m['threads']],name
    assert m['experiment_env']['BWAOPT_CAP']=='rlimit',name
    assert m['experiment_env']['BWAOPT_THP']=='0',name
    assert hashlib.md5(__import__('pathlib').Path(m['binary']).read_bytes()).hexdigest()==m['binary_md5'],name
    assert m['source']['arch']=='avx512',name
    assert not (d/'out.sam').exists(),name
    if 'defaultK' in name: assert '-K' not in m['command']
    else: assert m['command'][m['command'].index('-K')+1]=='100000000'
    p=m['profile_values']
    vals=(m['wall_seconds'],p[PROCESS],m['index_load_seconds'],m['sys_seconds'],p['SMEM compute avg'],p['SAL compute avg'],p['BSW time, avg'],p['--WORKER_SAM avg'],m['max_rss_gib'])
    return dict(name=name,metrics=m,values=vals)

def fmt(x): return f'{median(x):.2f} ({min(x):.2f}–{max(x):.2f})'
def table(data,fields):
    rows=['| Arm | '+' | '.join(FIELDS[i] for i in fields)+' |','|---|'+'---:|'*len(fields)]
    for arm,runs in data.items():
        rows.append('| '+arm+' | '+' | '.join(fmt([r['values'][i] for r in runs]) for i in fields)+' |')
    return '\n'.join(rows)+'\n'

def main():
    tests=(BASE/'harness-tests.log').read_text()
    assert 'Ran 22 tests' in tests and tests.rstrip().endswith('OK')
    source_tests=(BASE/'source-tests.log').read_text()
    assert source_tests.count('PASS:')>=5
    p5=(BASE/'p5-tests.log').read_text()
    for text in ('sort_exact_test OK','rescue_util_test OK','dedup_test OK','kswv_test OK'): assert text in p5,text
    assert len(json.loads((BASE/'multi.json').read_text()))==6
    build=(BASE/'build.log').read_text()
    assert '-ffp-contract' not in build and '-march=znver4' not in build and '-flto' not in build
    names=['identity-L-t16-K1e8','identity-L-t32-K1e8','identity-L-t16-defaultK','identity-L-t8-defaultK','identity-S-t16-K1e8','identity-M-t16-K1e8']
    names += [f'{a}-L-t16-r{r}' for r in (1,2,3) for a in ('A','B')]
    runs=[load(n) for n in names]
    for a,b in zip(runs,runs[1:]):
        assert datetime.fromisoformat(a['metrics']['alignment_finished_utc'])<=datetime.fromisoformat(b['metrics']['alignment_started_utc'])
    data={a:[r for r in runs if r['name'].startswith(a+'-')] for a in ('A','B')}
    audit=json.loads((BASE/'source-audit.json').read_text())
    assert all(r['metrics']['source']['git_describe']==audit['base'] for r in data['A'])
    assert all(r['metrics']['source']['git_describe']==audit['merge'] for r in data['B'])
    assert all(r['metrics']['source']['git_describe']==audit['merge'] for r in runs[:6])
    admissions=[json.loads(s) for s in (BASE/'admission.jsonl').read_text().splitlines()]
    assert all(a['mem_available_gib']>=30 for a in admissions)
    assert (ROOT/'bench/cmp_strict.sh').read_bytes()==(W/'bench/cmp_strict.sh').read_bytes()
    assert hashlib.sha256((ROOT/'bench/cmp_strict.sh').read_bytes()).hexdigest()==audit['strict_gate_sha256']
    evidence=dict(status='passed',runs=len(runs),order=names,minimum_admission_mem_gib=min([r['metrics']['mem_available_start_gib'] for r in runs]+[a['mem_available_gib'] for a in admissions]),maximum_rss_gib=max(r['values'][-1] for r in runs),total_alignment_lock_wait_seconds=sum(r['metrics']['heavy_lock_wait_seconds'] for r in runs),strict_gate_sha256=audit['strict_gate_sha256'])
    deltas={}
    for i,field in enumerate(FIELDS):
        av=[r['values'][i] for r in data['A']];bv=[r['values'][i] for r in data['B']]
        paired=[100*(b/a-1) for a,b in zip(av,bv)]
        deltas[field]=dict(median_percent=100*(median(bv)/median(av)-1),paired_min_percent=min(paired),paired_max_percent=max(paired))
    evidence['deltas']=deltas
    (BASE/'final-verification.json').write_text(json.dumps(evidence,indent=2)+'\n')
    lines=['# P1d merge onto m2','',f"Branch `p1-merge`, worktree `wt/p1-merge`, merges `p1-on-m1` ({audit['p1_parent'][:7]}) into m2 ({audit['base'][:7]}). Source merge commit: `{audit['merge'][:7]}`. `opt` was not edited or merged into by this task.",'','## Merge scope','','Retained B2 parallel pread/first-touch loading, THP disabled by default (`BWAOPT_THP=1` opts in), nonfatal advice, B3 SAL prefetch precedence fixes, checked persistent SA coordinates and seed-sort scratch, padded profiling rows for MAX_THREADS=256, the thread cap, generated header dependencies, the harness fixes and unit tests. The znver4/LTO/FP flag changes remain reverted.','','Dropped P1 persistent BSW objects and SoA buffers: `bandedSWA.cpp` and `bandedSWA.h` are byte-identical to m2, and `mem_chain2aln_across_reads_V2` still constructs its local BSW objects. P1 mate-SW ownership was dropped; m2 p5-sam retains its exact thread-local kswv creation, sizing and lifetime code. Only worker-index profiling plumbing changes in `bwamem_pair.cpp`. P1 reuse tests now exercise retained scratch buffers only; P5 supplies the mate-SW regression coverage. P5 common test globals use the padded tprof_row layout.','','PLAN FNCOL0 adoption was read and respected. This integration does not change BSW semantics or take over p5-bsw work. Tests and comparisons below use the existing specified goldens, reproduced by the adopted stock-z reference.','','## Build and tests','','Clean AVX-512 build and `make multi CC=gcc-15 CXX=g++-15` passed. All five ISA binaries and dispatcher were produced. Builds use nice -n 19, make -j4 on CPUs 158–161, GCC/G++ 15, stock FP flags. A header-touch dry run confirmed `macro.h` rebuilds `pipeio.o`.','','All 22 harness tests passed. P1 loader tests passed with THP disabled, enabled and unset, including unsupported/failed advice and short reads. Checked multi-doubling growth, seed preservation, small-final-block reuse, independent worker scratch, overflow rejection, thread cap and debug profiling assertions passed. All four quick plain P5 tests passed: sort equivalence, rescue utilities, deduplication and kswv equivalence. ASan was omitted because its virtual-address reservation conflicts with the mandatory 40 GiB RLIMIT_AS cap.','','## Strict identity','','Gate: unchanged `bench/cmp_strict.sh`, ordered byte comparison excluding only @PG. All six identity checks and every A/B run passed. All 12 non-golden SAMs were deleted after acceptance.','','| Check | Result | Wall (s) | RSS (GiB) |','|---|---|---:|---:|']
    for r in runs[:6]:lines.append(f"| {r['name']} | PASS | {r['values'][0]:.2f} | {r['values'][-1]:.2f} |")
    lines += ['','The L/8T default-K identity run also supplies the requested one-run RSS check.','','## Interleaved A/B','','L, 16T, `-K 100000000`, THP disabled, order A,B,A,B,A,B. A is a saved copy of the requested `build/opt-m2/bwa-mem2.avx512bw`; B is the clean P1 merge AVX-512 binary. Both use CPUS16 (`'+CPUS16+'`). 32T uses CPUS32 (`'+CPUS32+'`), including SMT siblings; no SMT gain is counted as an optimization.','','Entries are median (min–max), seconds except RSS in GiB. PROCESS includes compute and read/SAM I/O. SMEM, SAL and BSW are native per-worker average timers; SAL includes MEM_SA and SAM is WORKER_SAM. Timers overlap pipeline work and do not sum to wall. Load sums FMI and reference I/O timers. Wall excludes lock wait and strict comparison.','',table(data,[0,1,2,3,8]),'',table(data,[4,5,6,7]),'','| Metric | B median change vs A | Paired min–max change |','|---|---:|---:|']
    for field in FIELDS:
        d=deltas[field];lines.append(f"| {field} | {d['median_percent']:+.2f}% | {d['paired_min_percent']:+.2f}% to {d['paired_max_percent']:+.2f}% |")
    lines += ['',f"Median wall changes {deltas['Wall']['median_percent']:+.2f}%, while loading changes {deltas['Load']['median_percent']:+.2f}%. All three paired wall changes favor B and the observed wall ranges do not overlap. PROCESS changes {deltas['PROCESS']['median_percent']:+.2f}% at the median; paired changes span both signs. These runs show a consistent loading reduction and a bundle wall-time gain, without establishing a consistent compute improvement. B's wide wall range (97.45–120.50 s) limits precision about the size of the gain."]
    lines += ['','Negative timing changes mean faster; negative RSS means less memory. These measurements assess the retained bundle and do not isolate B2/B3/scratch/profiling contributions or establish formal G1 approval.','','## Resource and evidence audit','',f"All 12 recorded alignment intervals are sequential. Minimum recorded admission MemAvailable across builds/tests/alignments was {evidence['minimum_admission_mem_gib']:.2f} GiB (required ≥30); maximum alignment RSS was {evidence['maximum_rss_gib']:.2f} GiB. Every heavy build, unit test and alignment used the shared blocking `tmp/heavy.lock`, harness resource controls and BWAOPT_CAP=rlimit with a 40 GiB per-process address-space cap. Alignment lock waits total {evidence['total_alignment_lock_wait_seconds']:.2f} s; build/test waits are additional and are excluded from timings. Other agents' lock ownership was respected. All writes and temporary files stayed under `/home/wxedward/bwa-opt`; no /tmp use.",'','Resource exception: the initial read-only task/plan/report cat and pwd/AGENTS discovery were unpinned. This was disclosed before heavy work; all subsequent shell commands were pinned to permitted CPUs. Full resource compliance is not claimed.','','RLIMIT_AS is a per-process cap. MemAvailable admission screening is not a memory reservation. The workload inherits the held lock fd through nested capped children.','','Evidence: `bench/results/p1d/` contains source-audit.json, source.patch, the A/B binaries and source manifests, build/test/multi/dependency logs, admission.jsonl, per-run stderr/time/metrics/identity/preflight logs, and final-verification.json. Driver: `bench/p1d_run.py`; audit/report generator: `bench/p1d_report.py`; execution log: `bench/p1d-execution.log`. Commits use the configured wxEdward identity and contain no AI trailers.']
    text='\n'.join(lines)+'\n'
    (ROOT/'bench/P1D_REPORT.md').write_text(text)
    (W/'bench/P1D_REPORT.md').write_text(text)
    print(table(data,[0,1,2,8]))
    print('All six identity checks and six A/B runs passed. See bench/P1D_REPORT.md.')

if __name__=='__main__': main()
