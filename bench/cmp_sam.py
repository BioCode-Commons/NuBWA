"""Diagnostics only: ignores record order on fallback.
Use cmp_strict.sh for acceptance. Bounded to a single QNAME group in memory.
"""
import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from policy import *

class OrderChanged(Exception):
    pass

def headers(path):
    result = []
    with open(path, 'rb') as f:
        for line in f:
            if not line.startswith(b'@'):
                break
            if not line.startswith(b'@PG\t'):
                result.append(line.rstrip(b'\r\n'))
    return result

def records(path):
    with open(path, 'rb', buffering=1024*1024) as f:
        for line in f:
            if line.startswith(b'@'):
                continue
            row = line.rstrip(b'\r\n')
            if not row:
                continue
            key = row.split(b'\t', 2)
            if len(key) < 3:
                raise ValueError(f'Malformed SAM: {path}')
            yield key[0], key[1], row

def groups(path):
    for qname, rows in itertools.groupby(records(path), lambda x: x[0]):
        yield qname, [(flag, row) for _, flag, row in rows]

def fields(rows):
    result = {}
    for _, row in rows:
        f = row.split(b'\t')
        if len(f) < 11:
            raise ValueError('SAM alignment has fewer than 11 columns')
        flag = int(f[1])
        mate = 1 if flag & 64 else 2 if flag & 128 else 0
        result.setdefault(mate, []).append((flag, f))
    return result

def stats():
    return dict(number_differing_records=0, differing_reads=0,
                primary_position_reads=0, mapq_reads=0, cigar_reads=0,
                flags_reads=0, tags_only_reads=0, missing_or_extra_reads=0,
                other_alignment_fields_reads=0, tags=Counter())

def add_difference(a, b, result):
    # Cancel exact matching records before pairing residual alignments.
    ca, cb = Counter(row for _, row in a), Counter(row for _, row in b)
    result['number_differing_records'] += max(sum((ca-cb).values()), sum((cb-ca).values()))
    fa, fb = fields(a), fields(b)
    for mate in fa.keys() | fb.keys():
        aa, bb = fa.get(mate, []), fb.get(mate, [])
        if Counter(tuple(f) for _, f in aa) == Counter(tuple(f) for _, f in bb):
            continue
        result['differing_reads'] += 1
        if not aa or not bb:
            result['missing_or_extra_reads'] += 1
        pa = [f for flag, f in aa if not flag & 0x900]
        pb = [f for flag, f in bb if not flag & 0x900]
        if sorted((f[2], f[3]) for f in pa) != sorted((f[2], f[3]) for f in pb):
            result['primary_position_reads'] += 1
        if [f[4] for _, f in aa] != [f[4] for _, f in bb]:
            result['mapq_reads'] += 1
        if [f[5] for _, f in aa] != [f[5] for _, f in bb]:
            result['cigar_reads'] += 1
        if sorted(flag for flag, _ in aa) != sorted(flag for flag, _ in bb):
            result['flags_reads'] += 1
        core_a = sorted(tuple(f[:11]) for _, f in aa)
        core_b = sorted(tuple(f[:11]) for _, f in bb)
        if core_a == core_b:
            result['tags_only_reads'] += 1
        if sorted(tuple(f[i] for i in (6,7,8,9,10)) for _, f in aa) != sorted(tuple(f[i] for i in (6,7,8,9,10)) for _, f in bb):
            result['other_alignment_fields_reads'] += 1
        tags_a, tags_b = {}, {}
        for rows, tags in ((aa, tags_a), (bb, tags_b)):
            for _, f in rows:
                for tag in f[11:]:
                    key = tag.split(b':', 1)[0].decode('ascii', 'replace')
                    tags.setdefault(key, []).append(tag)
        for tag in tags_a.keys() | tags_b.keys():
            if tags_a.get(tag, []) != tags_b.get(tag, []):
                result['tags'][tag] += 1

def compare(a, b, ordered):
    result = stats()
    ga, gb = iter(groups(a)), iter(groups(b))
    if ordered:
        for left, right in itertools.zip_longest(ga, gb):
            if left is None or right is None or left[0] != right[0]:
                raise OrderChanged
            aa, bb = left[1], right[1]
            if [f for f, _ in aa] != [f for f, _ in bb]:
                raise OrderChanged
            if aa != bb:
                add_difference(aa, bb, result)
    else:
        left, right = next(ga, None), next(gb, None)
        while left is not None or right is not None:
            if right is None or (left is not None and left[0] < right[0]):
                add_difference(left[1], [], result)
                left = next(ga, None)
            elif left is None or right[0] < left[0]:
                add_difference([], right[1], result)
                right = next(gb, None)
            else:
                if left[1] != right[1]:
                    add_difference(left[1], right[1], result)
                left, right = next(ga, None), next(gb, None)
    return result

def sorted_copy(source, output, temp):
    # Two sorts are sequential; each uses <=512 MiB plus bounded process overhead.
    command = ['taskset', '-c', CPUS, 'sort', '-S', '512M', '--parallel=4',
               '-T', str(temp), '-t', '\t', '-k1,1', '-k2,2n', '-o', str(output)]
    p = popen_capped(command, stdin=subprocess.PIPE)
    try:
        with source.open('rb', buffering=1024*1024) as f:
            for line in f:
                if not line.startswith(b'@'):
                    p.stdin.write(line)
        p.stdin.close()
        if p.wait():
            raise RuntimeError('External SAM sort failed')
    finally:
        if p.poll() is None:
            p.kill()
            p.wait()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('a')
    parser.add_argument('b')
    args = parser.parse_args()
    a, b = inside(args.a), inside(args.b)
    same_header = headers(a) == headers(b)
    method = 'streaming; identical QNAME+flag record order'
    try:
        result = compare(a, b, ordered=True)
    except OrderChanged:
        disk_check(a.stat().st_size + b.stat().st_size + GIB)
        (ROOT / 'tmp').mkdir(exist_ok=True)
        with heavy_lock():
            check_memory()
            with tempfile.TemporaryDirectory(prefix='cmp-', dir=ROOT / 'tmp') as name:
                temp = Path(name)
                sa, sb = temp/'a.sam', temp/'b.sam'
                sorted_copy(a, sa, temp)
                sorted_copy(b, sb, temp)
                result = compare(sa, sb, ordered=False)
        method = 'external sort by QNAME+numeric flag (512 MiB, 4 sort threads)'
    result['differing_tag_counts'] = dict(sorted(result.pop('tags').items()))
    result['identical'] = 'yes' if same_header and result['number_differing_records'] == 0 else 'no'
    result['headers_identical_ignoring_PG'] = same_header
    result['method'] = method
    result['counting_unit'] = 'read = QNAME + mate (R1/R2); categories may overlap'
    result['record_count_method'] = 'per QNAME, cancel matching records; max unmatched count from either file'
    print(json.dumps(result, indent=2))
    return 0 if result['identical'] == 'yes' else 1

if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, RuntimeError, OSError) as e:
        print(str(e), file=sys.stderr)
        sys.exit(2)
