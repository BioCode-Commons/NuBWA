import json
from pathlib import Path
import subprocess
import sys
from policy import *

CONFIGS = [('S',1,'46','avx512bw'), ('S',8,'46,47,48,53,54,55,60,61','avx512bw'),
           ('M',8,'46,47,48,53,54,55,60,61','avx512bw'),
           ('M',16,'46-48,53-55,60-62,67-69,74-77','avx512bw'),
           ('M',32,'46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-159','avx512bw'),
           ('L',16,'46-48,53-55,60-62,67-69,74-77','avx512bw'),
           ('M',16,'46-48,53-55,60-62,67-69,74-77','avx2')]

def compare(a,b,name):
    return strict_gate(a, b, ROOT/f'bench/results/{name}.json')

def run(dataset, threads, cpus, arch):
    out = ROOT/f'bench/results/{dataset}-{arch}-t{threads}'
    subprocess.run([str(ROOT/'bench/run_bwa.sh'),str(ROOT/f'build/stock/bwa-mem2.{arch}'),
                    dataset,str(threads),cpus,str(out)], check=True)
    return out

def write_report(problem=None):
    def fmt(x):
        return f'{x:.2f}' if isinstance(x,(int,float)) else '—'
    lines = ['# Stock BWA-MEM2 baseline', '',
             '| Set | ISA | Threads | Wall s | Index load s | Compute wall s | Max RSS GB | Reads/s | Status |',
             '|---|---|---:|---:|---:|---:|---:|---:|---|']
    measurements = {}
    for dataset,threads,_,arch in CONFIGS:
        path = ROOT/f'bench/results/{dataset}-{arch}-t{threads}/metrics.json'
        m = json.loads(path.read_text()) if path.exists() else {}
        measurements[dataset,threads,arch] = m
        values = [m.get(k) for k in ('wall_seconds','index_load_seconds','compute_wall_seconds','max_rss_gb','reads_per_second')]
        status = 'complete' if m.get('exit_code') == 0 else 'blocked / not run'
        lines.append(f'| {dataset} | {arch} | {threads} | ' + ' | '.join(fmt(x) for x in values) + f' | {status} |')
    lines += ['', 'Times are seconds. RSS GB uses decimal GB; metrics.json also has GiB. Reads/s = 2 × actual paired read count / total wall. Compute wall = total wall − FMI index and reference sequence IO timing (upstream TSC-derived timing lines). Compute includes FASTQ/SAM IO. No chunk-size override is applied; default BWA batch size may depend on thread count.', '']
    for name,label in [('S-thread-invariance','S at 1 vs 8 threads'),('tiny-architecture','10k-pair index/architecture sanity'),('M-architecture','M at 16 threads: AVX2 vs AVX-512BW')]:
        path = ROOT/f'bench/results/{name}.json'
        if path.exists():
            result = json.loads(path.read_text())
            lines.append(f'{label}: identical ignoring @PG = {result["identical"]}; differing records = {result["number_differing_records"]}. See results/{name}.json for classification.')
        else:
            lines.append(f'{label}: not measured.')
        lines.append('')
    a,b = measurements['M',16,'avx2'], measurements['M',16,'avx512bw']
    if a.get('wall_seconds') and b.get('wall_seconds'):
        lines += [f'AVX2 / AVX-512BW total-wall ratio at M/16: {a["wall_seconds"]/b["wall_seconds"]:.3f}.', '']
    lines += ['Golden SAM paths (created only after successful measurements): S.t1.sam, S.t8.sam, M.t8.sam, M.t16.sam, M.t32.sam, L.t16.sam. Canonical S.sam and M.sam are hard links to the 8- and 16-thread outputs, respectively; L.sam links to L.t16.sam. All are under bench/golden. Non-golden SAMs are deleted after metrics/comparisons are saved.', '']
    if problem:
        lines += ['Execution problem: '+problem, '', 'No measurement values are inferred or fabricated.', '']
    (ROOT/'bench/BASELINE.md').write_text('\n'.join(lines))

def main():
    (ROOT/'bench/results').mkdir(exist_ok=True)
    (ROOT/'bench/golden').mkdir(exist_ok=True)
    problem = None
    try:
        with heavy_lock():
            scope_probe(ROOT/'logs/baseline-scope-preflight.log')
        sanity = [run('tiny',8,'46,47,48,53,54,55,60,61',arch) for arch in ('avx512bw','avx2')]
        compare(*(out/'out.sam' for out in sanity), 'tiny-architecture')
        for out in sanity:
            (out/'out.sam').unlink()
        for dataset,threads,cpus,arch in CONFIGS:
            out = run(dataset,threads,cpus,arch)
            if arch == 'avx512bw':
                dest = ROOT/f'bench/golden/{dataset}.t{threads}.sam'
                (out/'out.sam').rename(dest)
                if (dataset,threads) in [('S',8),('M',16),('L',16)]:
                    os.link(dest, ROOT/f'bench/golden/{dataset}.sam')
                metrics = json.loads((out/'metrics.json').read_text())
                metrics['sam_output'] = str(dest)
                (out/'metrics.json').write_text(json.dumps(metrics,indent=2)+'\n')
            else:
                compare(ROOT/'bench/golden/M.sam',out/'out.sam','M-architecture')
                (out/'out.sam').unlink()
        compare(ROOT/'bench/golden/S.t1.sam',ROOT/'bench/golden/S.t8.sam','S-thread-invariance')
    except (RuntimeError,ValueError,subprocess.CalledProcessError) as e:
        problem = str(e)
        raise
    finally:
        write_report(problem)

if __name__ == '__main__':
    try:
        main()
    except (RuntimeError,ValueError,subprocess.CalledProcessError) as e:
        sys.exit(str(e))
