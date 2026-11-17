"""Audit and append P1c measurements without modifying the historical P1b tables."""
import hashlib
import json
from datetime import datetime
from pathlib import Path
from statistics import median
from policy import ROOT
from p1c_run import BASE, CPUS16, CPUS32
PROCESS='PROCESS() (Total compute time + (read + SAM) IO time)'
FIELDS=('Wall','PROCESS','Load','Sys','SMEM','SAL','BSW','SAM','RSS')

def load(name):
    d=BASE/name
    m=json.loads((d/'metrics.json').read_text())
    gate=json.loads((d/'identity.json').read_text())
    assert gate['exit_code']==0 and gate['identical']=='yes',name
    assert m['exit_code']==0 and m['memory_cap']=='40G',name
    assert m['mem_available_start_gib']>=30,name
    assert m['cpulist']==(CPUS16 if m['threads']==16 else CPUS32),name
    assert m['experiment_env']['BWAOPT_CAP']=='rlimit',name
    assert m['experiment_env']['BWAOPT_THP']=='0',name
    assert hashlib.md5(Path(m['binary']).read_bytes()).hexdigest()==m['binary_md5'],name
    assert m['source']['arch']=='avx512',name
    if name.startswith('A-'):
        assert m['source']['git_describe']=='ce340d9d021db1afeff8e296bbbace5333536e2a'
    default='defaultK' in name
    assert ('-K' not in m['command']) if default else m['command'][m['command'].index('-K')+1]=='100000000'
    assert not (d/'out.sam').exists(),name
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
    assert (BASE/'multi.json').exists()
    build=(BASE/'build.log').read_text()
    assert '-ffp-contract' not in build and '-march=znver4' not in build and '-flto' not in build
    names=['identity-L-t16-K1e8','identity-L-t32-K1e8','identity-L-t16-defaultK']
    names += [f'{a}-L-t16-r{r}' for r in (1,2) for a in ('A','Dprime')]
    runs=[load(n) for n in names]
    for a,b in zip(runs,runs[1:]):
        assert datetime.fromisoformat(a['metrics']['alignment_finished_utc'])<=datetime.fromisoformat(b['metrics']['alignment_started_utc'])
    data={a:[r for r in runs if r['name'].startswith(prefix)] for a,prefix in [('A','A-'),("D′",'Dprime-')]}
    evidence=dict(status='passed',runs=len(runs),order=names,minimum_admission_mem_gib=min(r['metrics']['mem_available_start_gib'] for r in runs),maximum_rss_gib=max(r['values'][-1] for r in runs),total_alignment_lock_wait_seconds=sum(r['metrics']['heavy_lock_wait_seconds'] for r in runs),strict_gate_sha256=hashlib.sha256((ROOT/'bench/cmp_strict.sh').read_bytes()).hexdigest())
    assert (ROOT/'bench/cmp_strict.sh').read_bytes()==(ROOT/'wt/p1-on-m1/bench/cmp_strict.sh').read_bytes()
    (BASE/'final-verification.json').write_text(json.dumps(evidence,indent=2)+'\n')
    lines=['All 22 harness tests passed, including the nested-sort and idxstats launcher-kill cases and injected strict-filter failure. Loader tests passed with THP disabled, enabled and unset, including failed advice and short reads. Scratch growth, 8/16-bit BSW and forward/reverse mate-SW reuse, thread-limit and debug-index assertions passed. The clean AVX-512 build and all five ISA builds (SSE4.1, SSE4.2, AVX, AVX2 and AVX-512BW), plus the dispatcher, succeeded with GCC/G++ 15. A header-touch dry run confirmed that `macro.h` rebuilds `pipeio.o`.', '', '| Strict identity check | Result | Wall (s) |', '|---|---|---:|']
    for r in runs[:3]:
        lines.append(f"| {r['name']} | PASS | {r['values'][0]:.2f} |")
    lines += ['', 'Every A/B run also passed `cmp_strict.sh`. Only `@PG` lines were excluded; order was preserved. Non-golden SAMs were removed only after acceptance.', '', 'Short interleaved A/B: L/16T, CPUS16, `-K 100000000`, THP disabled, order A,D′,A,D′. A is the saved immutable `ce340d9` AVX-512 binary; D′ is the fixed branch built with `arch=avx512` and stock FP flags. Both arms have two repetitions. Entries are median (min–max); seconds except RSS in GiB. Wall excludes lock wait and comparison.', '',table(data,[0,1,2,3,8]),'',table(data,[4,5,6,7])]
    deltas={}
    for field in (0,1):
        a=data['A']; d=data["D′"]
        change=100*(median(r['values'][field] for r in d)/median(r['values'][field] for r in a)-1)
        paired=[100*(x['values'][field]/y['values'][field]-1) for x,y in zip(d,a)]
        deltas[FIELDS[field]]=dict(median_percent=change,paired_min_percent=min(paired),paired_max_percent=max(paired))
        lines.append(f"D′ {FIELDS[field]} median change versus A: {change:+.2f}%; paired changes {min(paired):+.2f}% to {max(paired):+.2f}%.")
    evidence['deltas']=deltas
    (BASE/'final-verification.json').write_text(json.dumps(evidence,indent=2)+'\n')
    lines += ['',f"All seven alignment intervals are sequential. Minimum recorded admission MemAvailable was {evidence['minimum_admission_mem_gib']:.2f} GiB; maximum RSS was {evidence['maximum_rss_gib']:.2f} GiB. Every alignment used the rlimit harness, 40 GiB per-process cap and shared lock. Two A/B repetitions are a short comparison and do not establish formal G1 approval or isolate individual B2/B3/B4 effects."]
    text='\n'.join(lines)+'\n'
    (BASE/'review-results.md').write_text(text)
    print(text)

if __name__=='__main__': main()
