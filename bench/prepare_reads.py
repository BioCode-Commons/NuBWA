import contextlib
from decimal import Decimal, getcontext
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import sys
from policy import *

BAM = Path('/home/wxedward/eh-bench/data/HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.bam')
SEED = 42

def sampling_info():
    rows = [line.split('\t') for line in (ROOT/'data/source.idxstats.tsv').read_text().splitlines()]
    total = sum(int(r[2])+int(r[3]) for r in rows)
    getcontext().prec = 30
    nominal_pairs = Decimal(total)/2
    fraction = Decimal(4000000)/nominal_pairs
    return dict(source_bam=str(BAM), idxstats_records=total,
                idxstats_nominal_pairs=str(nominal_pairs), target_pairs=4000000,
                fraction=format(fraction, '.18f'), seed=SEED,
                denominator_note='idxstats mapped+unmapped alignment records / 2; supplementary/secondary records are excluded after sampling',
                ordering='samtools collate default hash/bucket order, no extra shuffle; S/M/tiny are exact prefixes of L')

def fastq_record(f):
    name = f.readline()
    if not name:
        return None
    rest = [f.readline() for _ in range(3)]
    if not name.startswith(b'@') or not rest[1].startswith(b'+') or not rest[2]:
        raise ValueError('Invalid/truncated FASTQ')
    if len(rest[0].rstrip()) != len(rest[2].rstrip()):
        raise ValueError('FASTQ sequence/quality length mismatch')
    return [name, *rest]

def qname(record):
    name = record[0].split()[0][1:]
    return name[:-2] if name.endswith((b'/1', b'/2')) else name

def subsets_and_manifest(info):
    limits = {'S':100000, 'M':1000000, 'tiny':10000}
    with contextlib.ExitStack() as stack:
        inputs = [stack.enter_context(gzip.open(ROOT/f'data/L_R{i}.partial.fq.gz', 'rb')) for i in (1,2)]
        outputs = {}
        for name in limits:
            for mate in (1,2):
                raw = stack.enter_context((ROOT/f'data/{name}_R{mate}.partial.fq.gz').open('wb'))
                outputs[name,mate] = stack.enter_context(gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0, compresslevel=6))
        count = 0
        while True:
            a,b = [fastq_record(f) for f in inputs]
            if a is None and b is None:
                break
            if a is None or b is None or qname(a) != qname(b):
                raise ValueError(f'Incomplete or mismatched pair at {count+1}')
            count += 1
            for name, limit in limits.items():
                if count <= limit:
                    outputs[name,1].writelines(a)
                    outputs[name,2].writelines(b)
            if count % 100000 == 0:
                disk_check(2*GIB)
        if count < 1000000:
            raise RuntimeError(f'Only {count} complete pairs; M requires 1000000')
    sets = {}
    for name,n in {'L':count, **limits}.items():
        files = {}
        for mate in (1,2):
            partial = ROOT/f'data/{name}_R{mate}.partial.fq.gz'
            final = ROOT/f'data/{name}_R{mate}.fq.gz'
            h = hashlib.md5()
            with partial.open('rb') as f:
                for block in iter(lambda: f.read(8*1024*1024), b''):
                    h.update(block)
            partial.rename(final)
            files[f'R{mate}'] = dict(path=str(final.relative_to(ROOT)), md5=h.hexdigest(), bytes=final.stat().st_size, reads=n)
        sets[name] = dict(pairs=n, files=files)
    info['sets'] = sets
    (ROOT/'data/manifest.json').write_text(json.dumps(info, indent=2)+'\n')
    lines = ['# Benchmark reads', '', f'Source: `{BAM}`.', '',
             f'idxstats total: {info["idxstats_records"]:,} alignment records; nominal pairs = total / 2 = {info["idxstats_nominal_pairs"]}.',
             f'Sampling fraction: {info["fraction"]}; seed: {SEED}; target: 4,000,000 pairs.', '',
             info['denominator_note']+'.', '', info['ordering']+'.', '',
             'Only primary records (-F 0x900); samtools fastq default strand restoration; no aux-tag export. Singletons and category-0 reads go to /dev/null. Every output pair name, sequence length and quality length was checked.', '',
             '| Set | Pairs | R1 MD5 | R2 MD5 |', '|---|---:|---|---|']
    for name in ('S','M','L','tiny'):
        s=sets[name]
        lines.append(f'| {name} | {s["pairs"]:,} | {s["files"]["R1"]["md5"]} | {s["files"]["R2"]["md5"]} |')
    lines += ['', 'tiny is the first 10,000 pairs of S, used only for index-load sanity checks.', '',
              'Source index warning: samtools reported the existing BAI older than the BAM. The index was read as supplied; no source/index files were changed.', '']
    (ROOT/'data/README.md').write_text('\n'.join(lines))

def write_idxstats(data):
    with (data/'source.idxstats.tsv').open('w') as f, (ROOT/'logs/idxstats.stderr.log').open('w') as err:
        run_capped(['nice','-n','19','ionice','-c3','samtools','idxstats',str(BAM)], stdout=f, stderr=err, check=True)

def main():
    data = ROOT/'data'
    if (data/'manifest.json').exists() or any(data.glob('*_R*.fq.gz')):
        raise RuntimeError('Refusing to overwrite existing FASTQs/manifest (including partial files)')
    with heavy_lock():
        scope_probe(ROOT/'logs/reads-scope-preflight.log')
        disk_check(16*GIB)
        if not (data/'source.idxstats.tsv').exists():
            check_memory()
            write_idxstats(data)
        info = sampling_info()
        (data/'sampling.json').write_text(json.dumps(info, indent=2)+'\n')
        commands = [
            ['samtools','view','-@','4','-u','--subsample-seed',str(SEED),'--subsample',info['fraction'],'-F','0x900',str(BAM)],
            ['samtools','collate','-@','4','-Ou','-T',str(ROOT/'tmp/collate'),'-'],
            ['samtools','fastq','-@','4','-1',str(data/'L_R1.partial.fq.gz'),'-2',str(data/'L_R2.partial.fq.gz'),'-0','/dev/null','-s','/dev/null','-n','-']]
        pipeline = 'set -euo pipefail; ' + ' | '.join(shlex.join(c) for c in commands)
        check_memory()
        with (ROOT/'logs/reads.stderr.log').open('w') as err:
            run_capped(['nice','-n','19','ionice','-c3','bash','-c',pipeline], stderr=err, check=True)
        # Bounded streaming transformation: <100 MiB, no heavy run required.
        subsets_and_manifest(info)
        disk_check()

if __name__ == '__main__':
    try:
        main()
    except (ValueError, RuntimeError, subprocess.CalledProcessError) as e:
        sys.exit(str(e))
