import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from policy import *

def md5(path):
    h = hashlib.md5()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8*1024*1024), b''):
            h.update(block)
    return h.hexdigest()

def elapsed(value):
    parts = [float(x) for x in value.split(':')]
    result = 0.
    for part in parts:
        result = result * 60 + part
    return result

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('binary')
    parser.add_argument('set', choices=['S', 'M', 'L', 'tiny'])
    parser.add_argument('threads', type=int)
    parser.add_argument('cpulist')
    parser.add_argument('outdir')
    parser.add_argument('extra', nargs=argparse.REMAINDER)
    a = parser.parse_args()
    chosen = cpu_set(a.cpulist)
    if not chosen <= ALLOWED or not 0 < a.threads <= len(chosen):
        parser.error('Threads must be positive and <=CPU count; CPUs must be permitted')
    os.sched_setaffinity(0, chosen)
    binary = Path(a.binary).resolve()
    if not binary.is_file() or not os.access(binary, os.X_OK):
        parser.error('Binary must be an executable file')
    for x in a.extra:
        if x in ('-t', '-o', '-p') or x.startswith(('-t', '-o')):
            parser.error('Extra arguments must not override threads, output, or paired input mode')
    data = ([ROOT / 'tmp' / f'{a.set}_R{i}.fq' for i in (1, 2)] if os.environ.get('BWAOPT_UNCOMPRESSED') == '1' else [ROOT / 'data' / f'{a.set}_R{i}.fq.gz' for i in (1, 2)])
    if not all(p.is_file() for p in data):
        parser.error('Paired FASTQ inputs are missing')
    out = inside(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    if any((out / x).exists() for x in ('metrics.json', 'out.sam')):
        parser.error('Refusing to overwrite existing metrics or SAM')
    command = [str(binary), 'mem', '-t', str(a.threads), *a.extra,
               str(ROOT / 'ref/GRCh38_no_alt.fa'), *map(str, data)]
    provenance = binary.with_name(binary.name + '.source.json')
    source = json.loads(provenance.read_text()) if provenance.exists() else {}
    manifest_path = ROOT / 'data/manifest.json'
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    pairs = manifest.get('sets', {}).get(a.set, {}).get('pairs')
    metrics = dict(binary=str(binary), binary_md5=md5(binary), source=source,
                   git_describe=source.get('git_describe'), set=a.set, pairs=pairs,
                   threads=a.threads, cpulist=a.cpulist, command=command,
                   memory_cap=cap(), started_utc=datetime.now(timezone.utc).isoformat())
    lock_requested = time.monotonic()
    with heavy_lock():
        metrics['heavy_lock_wait_seconds'] = time.monotonic() - lock_requested
        disk_check(12*GIB if a.set == 'L' else 4*GIB)
        scope_probe(out / 'scope-preflight.log')
        metrics['mem_available_start_bytes'] = check_memory()
        metrics['mem_available_start_gib'] = metrics['mem_available_start_bytes']/GIB
        timed = ['/usr/bin/time', '-v', '-o', str(out / 'time.txt'), *command]
        with (Path('/dev/null') if os.environ.get('BWAOPT_SINK_NULL') == '1' else out / 'out.sam').open('wb') as sam, (out / 'bwa.stderr.log').open('wb') as err:
            metrics['alignment_started_utc'] = datetime.now(timezone.utc).isoformat()
            rc = run_capped(timed, a.cpulist, stdout=sam, stderr=err).returncode
            metrics['alignment_finished_utc'] = datetime.now(timezone.utc).isoformat()
        metrics['exit_code'] = rc
        metrics['experiment_env'] = {k: os.environ[k] for k in ('BWAOPT_COUNTERS','BWAOPT_SINK_NULL','BWAOPT_UNCOMPRESSED','GLIBC_TUNABLES','LD_PRELOAD','BWAOPT_CAP','BWAOPT_THP') if k in os.environ}
        timing = (out / 'time.txt').read_text() if (out / 'time.txt').exists() else ''
        def number(label):
            m = re.search(re.escape(label) + r':\s*([0-9.]+)', timing)
            return float(m[1]) if m else None
        wall = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*(\S+)', timing)
        metrics['wall_seconds'] = elapsed(wall[1]) if wall else None
        metrics['user_seconds'] = number('User time (seconds)')
        metrics['sys_seconds'] = number('System time (seconds)')
        rss = number('Maximum resident set size (kbytes)')
        metrics['max_rss_gb'] = rss*1024/1e9 if rss is not None else None
        metrics['max_rss_gib'] = rss/1024**2 if rss is not None else None
        log = (out / 'bwa.stderr.log').read_text(errors='replace')
        # Upstream profiles FMI and reference sequence loading separately, using TSC.
        def profile(label):
            m = re.search(re.escape(label) + r':\s*([0-9.]+)', log)
            return float(m[1]) if m else None
        fmi = profile('Index read time avg')
        ref = profile('Reading IO time (Reference Genome) avg')
        metrics['fmi_index_load_seconds'] = fmi
        metrics['reference_load_seconds'] = ref
        metrics['index_load_seconds'] = fmi + ref if fmi is not None and ref is not None else None
        metrics['runtime_profile'] = log[log.find('Runtime profile'):log.find('Important parameter settings')] if 'Runtime profile' in log else None
        metrics['profile_values'] = {m[1].strip(): float(m[2]) for m in re.finditer(r'^\s*([^\n:]+):\s*([0-9.]+)', metrics['runtime_profile'] or '', re.M)}
        metrics['index_load_method'] = 'Sum of upstream FMI + reference IO timing lines (TSC-derived)'
        total, load = metrics['wall_seconds'], metrics['index_load_seconds']
        metrics['compute_wall_seconds'] = max(0., total-load) if total is not None and load is not None else None
        metrics['reads_per_second'] = pairs*2/total if pairs is not None and total else None
        metrics['compute_reads_per_second'] = pairs*2/metrics['compute_wall_seconds'] if pairs is not None and metrics['compute_wall_seconds'] else None
        (out / 'metrics.json').write_text(json.dumps(metrics, indent=2) + '\n')
        golden = os.environ.get('BWAOPT_GOLDEN')
        if not golden and a.set != 'tiny' and os.environ.get('BWAOPT_SINK_NULL') != '1':
            fixed = any(a.extra[i:i+2] == ['-K', '100000000'] for i in range(len(a.extra)))
            candidate = ROOT/'bench/golden'/(f'K1e8/{a.set}.sam' if fixed else f'defK/{a.set}.t{a.threads}.sam')
            custom_chunk = any(x.startswith('-K') for x in a.extra) and not fixed
            if not custom_chunk and candidate.exists(): golden = str(candidate)
        if golden:
            strict_gate(golden, out/'out.sam', out/'identity.json')
        disk_check()
    print(json.dumps(metrics, indent=2))
    return rc

if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, RuntimeError) as e:
        sys.exit(str(e))
