"""Verify P1b evidence and generate measured tables without filling missing data."""
import hashlib
import json
import re
from statistics import median
from datetime import datetime
from pathlib import Path
from policy import ROOT
from p1b_run import BASE, ARMS, C
PROCESS='PROCESS() (Total compute time + (read + SAM) IO time)'
FIELDS=['Wall','PROCESS','Load','Sys','SMEM','SAL','BSW','SAM','RSS']

def load(name):
    d=BASE/name
    m=json.loads((d/'metrics.json').read_text())
    identity=json.loads((d/'identity.json').read_text())
    assert identity['exit_code']==0 and identity['identical']=='yes',name
    assert identity['method'].startswith('cmp_strict.sh'),name
    assert m['exit_code']==0 and m['memory_cap']=='40G',name
    assert hashlib.md5(Path(m['binary']).read_bytes()).hexdigest()==m['binary_md5'],name
    assert m['source']['git_describe'].startswith(ARMS[name[0]][0]),name
    assert m['source']['arch']==ARMS[name[0]][1] and not m['source']['lto'],name
    assert m['mem_available_start_gib']>=30,name
    assert m['cpulist']==C[m['threads']],name
    assert m['experiment_env']['BWAOPT_CAP']=='rlimit',name
    assert ('BWAOPT_THP' not in m['experiment_env']) if name.endswith('-thp') else m['experiment_env']['BWAOPT_THP']=='0',name
    assert m['command'][m['command'].index('-K')+1]=='100000000',name
    assert not (d/'out.sam').exists(),name
    p=m['profile_values']
    v=[m['wall_seconds'],p[PROCESS],m['index_load_seconds'],m['sys_seconds'],p['SMEM compute avg'],p['SAL compute avg'],p['BSW time, avg'],p['--WORKER_SAM avg'],m['max_rss_gib']]
    samples=json.loads((d/'smaps.json').read_text())
    assert samples,name
    assert len({s['pid'] for s in samples})==1,name
    peak=max(int(re.search(r'AnonHugePages:\s*(\d+)',s['smaps_rollup'])[1]) for s in samples)/1024**2
    return dict(name=name,metrics=m,values=v,anon_huge_peak_gib=peak,samples=len(samples))

def fmt(values):
    return f'{median(values):.2f} ({min(values):.2f}–{max(values):.2f})'

def table(data,fields):
    lines=['| Arm / threads | '+' | '.join(FIELDS[i] for i in fields)+' |','|---|'+'---:|'*len(fields)]
    for label,runs in data.items():
        lines.append('| '+label+' | '+' | '.join(fmt([r['values'][i] for r in runs]) for i in fields)+' |')
    return '\n'.join(lines)+'\n'

def delta_table(data,baseline):
    lines=['| Arm | Wall Δ median | Paired wall Δ min–max | PROCESS Δ median | Paired PROCESS Δ min–max |','|---|---:|---:|---:|---:|']
    for label,runs in data.items():
        vals=[]
        for i in (0,1):
            d=(median(r['values'][i] for r in runs)/median(r['values'][i] for r in baseline)-1)*100
            paired=[(r['values'][i]/a['values'][i]-1)*100 for r,a in zip(runs,baseline)]
            vals.extend([f'{d:+.2f}%',f'{min(paired):+.2f}%–{max(paired):+.2f}%'])
        lines.append('| '+label+' | '+' | '.join(vals)+' |')
    return '\n'.join(lines)+'\n'

def detail_deltas(data,baseline,fields):
    lines=['| Arm | '+' | '.join(FIELDS[i]+' Δ %' for i in fields)+' |',
           '|---|'+'---:|'*len(fields)]
    for label,runs in data.items():
        cells=[]
        for i in fields:
            d=(median(r['values'][i] for r in runs)/median(r['values'][i] for r in baseline)-1)*100
            pairs=[(r['values'][i]/a['values'][i]-1)*100 for r,a in zip(runs,baseline)]
            cells.append(f'{d:+.2f} ({min(pairs):+.2f}–{max(pairs):+.2f})')
        lines.append('| '+label+' | '+' | '.join(cells)+' |')
    return '\n'.join(lines)+'\n'


def main():
    assert 'Ran 21 tests' in (BASE/'harness-tests-final.log').read_text()
    assert (BASE/'harness-tests-final.log').read_text().rstrip().endswith('OK')
    for arm,(_,arch) in ARMS.items():
        log=(BASE/(arm+'-build.log')).read_text()
        assert '-flto' not in log,arm
        assert ('-march=znver4' in log)==(arch=='znver4'),arm
    best=json.loads((BASE/'selection.json').read_text())['best']
    data16={a:[load(f'{a}-L-t16-r{rep}') for rep in range(1,4)] for a in ARMS}
    data32={a:[load(f'{a}-L-t32-r{rep}') for rep in range(1,3)] for a in ('A',best)}
    thp=load(f'{best}-L-t16-r1-thp')
    order=[data16[a][rep] for rep in range(3) for a in ARMS]+[data32[a][rep] for rep in range(2) for a in ('A',best)]+[thp]
    for left,right in zip(order,order[1:]):
        assert datetime.fromisoformat(left['metrics']['alignment_finished_utc'])<=datetime.fromisoformat(right['metrics']['alignment_started_utc'])
    evidence=dict(status='passed',runs=len(order),order=[r['name'] for r in order],best=best,
                  minimum_admission_mem_gib=min(r['metrics']['mem_available_start_gib'] for r in order),
                  maximum_rss_gib=max(r['values'][8] for r in order),
                  thp_off_peak_gib=max(r['anon_huge_peak_gib'] for r in order[:-1]),
                  thp_allowed_peak_gib=thp['anon_huge_peak_gib'],
                  total_lock_wait_seconds=sum(r['metrics']['heavy_lock_wait_seconds'] for r in order))
    (BASE/'final-verification.json').write_text(json.dumps(evidence,indent=2)+'\n')
    lines=['# P1b controlled A/B', '',
      'All times are seconds; RSS and AnonHugePages use GiB. Entries are median (min–max). SMEM, SAL and BSW are the native per-worker average timers; SAL includes MEM_SA. SAM is the native WORKER_SAM pool timer. PROCESS includes compute and read/SAM I/O; the stage timers overlap pipeline activity and do not sum to wall time. Wall excludes waiting for heavy.lock and the subsequent strict comparison.', '',
      'Arms: A = immutable opt ce340d9; B = A + B2 parallel index load + B3 SAL prefetch; C = B + B11 znver4 without LTO; D = C + B4 persistent scratch and padded profiling. B/C/D also contain the separate BWAOPT_THP switch. A/B use arch=avx512; C/D use arch=znver4.', '',
      'The primary matrix ran L, 16T, CPUS16, -K 100000000 in A,B,C,D order three times. BWAOPT_THP=0 was set for every arm, including A (which has no THP advice code). Builds used gcc/g++ 15, nice -n 19, make -j4 and CPUs 158–161. All workloads used the harness with BWAOPT_CAP=rlimit, a 40 GiB RLIMIT_AS and the shared blocking heavy.lock; a fresh MemAvailable ≥30 GiB was required.', '',
      '## 16 threads', '',table(data16,[0,1,2,3,8]),'',table(data16,[4,5,6,7]),'',
      'Deltas compare arm medians to A; negative means lower (faster for timings). The spread is the min–max percentage delta of matching repetition numbers, not a confidence interval.', '',delta_table(data16,data16['A']), '',
      'Other metrics: median-relative percentage delta versus A (paired min–max in parentheses).', '',
      detail_deltas({a:v for a,v in data16.items() if a!='A'},data16['A'],[2,3,8]), '',
      detail_deltas({a:v for a,v in data16.items() if a!='A'},data16['A'],[4,5,6,7]), '',
      'Incremental comparisons use the same paired repetitions:', '',
      delta_table({'C vs B':data16['C']},data16['B']), '',
      delta_table({'D vs C':data16['D']},data16['C']), '',
      '## 32 threads', '',f'{best} had the lowest 16T median wall among B/C/D and was selected before the 32T trials. Order: A,{best},A,{best}, on CPUS32; THP remained disabled.', '',table(data32,[0,1,2,3,8]),'',table(data32,[4,5,6,7]),'',delta_table(data32,data32['A']),'',
      detail_deltas({a:v for a,v in data32.items() if a!='A'},data32['A'],[2,3,8]), '',
      detail_deltas({a:v for a,v in data32.items() if a!='A'},data32['A'],[4,5,6,7]), '',
      '## THP information run', '',f'One additional L/16T run of {best}, with BWAOPT_THP unset, passed strict identity. Wall {thp["values"][0]:.2f}; PROCESS {thp["values"][1]:.2f}; load {thp["values"][2]:.2f}; sys {thp["values"][3]:.2f}; RSS {thp["values"][8]:.2f} GiB. Peak sampled AnonHugePages {thp["anon_huge_peak_gib"]:.3f} GiB ({thp["samples"]} one-second smaps_rollup samples). This is informational, with no replication; sampling can miss short peaks.', '',
      '## Identity and resource audit', '',f'All {len(order)} runs passed bench/cmp_strict.sh against bench/golden/K1e8/L.sam, preserving record order and removing only @PG lines. Non-golden SAMs were deleted only after successful acceptance. Maximum RSS {evidence["maximum_rss_gib"]:.2f} GiB; minimum admission MemAvailable {evidence["minimum_admission_mem_gib"]:.2f} GiB; THP-disabled peak sampled AnonHugePages {evidence["thp_off_peak_gib"]:.3f} GiB. Alignment intervals do not overlap. Total recorded alignment lock wait {evidence["total_lock_wait_seconds"]:.2f} s.', '',
      'Harness validation passed 21 tests, including reordered-output rejection, failure-SAM preservation and an actual launcher-kill test that verifies the orphan child retains the lock until exit. Index boundary/short-read tests passed with THP disabled and enabled; scratch reuse tests passed. The final harness check also passed all 21 tests after report-schema refinements. See harness-tests.log, harness-tests-final.log and source-tests.log.', '',
      'Resource exception: the initial read-only cat of codex-requests/P1b-merge-ab.md was unpinned, before its rules were known. All subsequent shell commands were pinned. Builds and heavy tests/runs used the harness, shared lock and 40 GiB cap; all writes and temporary files stayed inside the workspace. The initial exception is recorded; full resource compliance is not claimed.', '',
      'Evidence: bench/results/p1b/<arm>-L-t<threads>-r<rep>/ contains metrics.json, identity.json, runtime stderr, GNU time, scope preflight and smaps.json. Builds and provenance are under bench/results/p1b. final-verification.json records the numerical audit. Host meminfo, buddyinfo and THP mode were saved during the first run. RLIMIT_AS caps each process; MemAvailable is admission screening, not a reservation.', '',
      '## Branch and merge scope', '',
      'Worktree wt/p1-on-m1 holds branch p1-on-m1; opt was not merged or edited by this task. The original four commits remain separate: B2 fca5018, B3 c5404bf, B11 4ca7cb9, B4 eaf8f13. The independent THP switch is 1ea57dc; harness fixes are 5914b15, 297e14b and 0535fd0. The B4 conflict resolution retained kstring.h, pthread.h and mech_scratch.h together; the P3/P4 implementations were retained. All commits use the repo-configured wxEdward identity and no AI trailers.', '',
      'These are task-level measurements. Formal PLAN G1 approval and its separate phase review are not claimed here.', '',
      '## Recommendation', '',(BASE/'recommendation.md').read_text()]
    report='\n'.join(lines).rstrip()+'\n'
    (ROOT/'bench/P1B_REPORT.md').write_text(report)
    (ROOT/'wt/p1-on-m1/bench/P1B_REPORT.md').write_text(report)
    print(table(data16,[0,1,2,3,8]))
    print(table(data32,[0,1,2,3,8]))
    print(json.dumps(evidence,indent=2))

if __name__=='__main__':main()
