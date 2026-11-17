#!/usr/bin/env python3
"""Compare two BWAOPT_SMEM_DUMP files exactly.

Dump records (see smem_dump() in src/bwamem.cpp):
  R <block> <pass> <ordinal> <read> <mate> <name> <m> <n> <k> <l> <s>
  C <block> <pass> <read> <mate> <name> <count>

Blocks are written in thread-dependent order, but within one (block, pass)
the records are deterministic. Both files are put into canonical order with
GNU sort (block, pass, record type, ordinal/read), which keeps every record
in full, and then compared line by line. Sorting on the ordinal keeps the
exact SMEM order within each (block, pass), so this checks content and order.
The script also checks that the C counts agree with the R records.

usage: smem_dump_cmp.py A B [tmpdir]
Exit 0 if identical, 1 if not, 2 on error.
"""
import itertools
import os
import subprocess
import sys


def canon(path, tmpdir):
    out = os.path.join(tmpdir, os.path.basename(path) + '.%d.sorted' % os.getpid())
    env = dict(os.environ, LC_ALL='C')
    subprocess.run(['sort', '-t', '\t', '-S', '512M', '-T', tmpdir,
                    '-k2,2n', '-k3,3n', '-k1,1', '-k4,4n', '-o', out, path],
                   check=True, env=env)
    return out


def groups(path, stats):
    """Yield ((block, pass), [lines]) and validate counts per group."""
    with open(path, 'rb') as f:
        for key, it in itertools.groupby(f, key=lambda l: tuple(int(x) for x in l.split(b'\t', 3)[1:3])):
            lines = list(it)
            rcount, ccount = {}, {}
            for l in lines:
                fl = l.rstrip(b'\n').split(b'\t')
                if fl[0] == b'R':
                    rcount[fl[4]] = rcount.get(fl[4], 0) + 1
                    stats['R%d' % key[1]] = stats.get('R%d' % key[1], 0) + 1
                elif fl[0] == b'C':
                    ccount[fl[3]] = int(fl[6])
                    stats['C'] = stats.get('C', 0) + 1
                else:
                    raise SystemExit('bad record in %s: %r' % (path, l[:100]))
            for r, c in rcount.items():
                if ccount.get(r) != c:
                    stats['count_inconsistent'] = stats.get('count_inconsistent', 0) + 1
            if sum(ccount.values()) != sum(rcount.values()):
                stats['count_inconsistent'] = stats.get('count_inconsistent', 0) + 1
            stats['groups'] = stats.get('groups', 0) + 1
            yield key, lines


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    a, b = sys.argv[1], sys.argv[2]
    tmpdir = sys.argv[3] if len(sys.argv) > 3 else os.path.dirname(os.path.abspath(a))
    sa, sb = canon(a, tmpdir), canon(b, tmpdir)
    try:
        st_a, st_b = {}, {}
        ga, gb = groups(sa, st_a), groups(sb, st_b)
        bad_groups, missing, examples = 0, 0, []
        ka, la = next(ga, (None, None))
        kb, lb = next(gb, (None, None))
        while ka is not None or kb is not None:
            if kb is None or (ka is not None and ka < kb):
                missing += 1
                examples.append('only in A: block/pass %s' % (ka,))
                ka, la = next(ga, (None, None))
                continue
            if ka is None or kb < ka:
                missing += 1
                examples.append('only in B: block/pass %s' % (kb,))
                kb, lb = next(gb, (None, None))
                continue
            if la != lb:
                bad_groups += 1
                for x, y in zip(la + [b''] * len(lb), lb + [b''] * len(la)):
                    if x != y:
                        examples.append('block/pass %s:\n    A: %s\n    B: %s' % (
                            ka, x.decode().rstrip(), y.decode().rstrip()))
                        break
            ka, la = next(ga, (None, None))
            kb, lb = next(gb, (None, None))
        print('A: %s' % dict(sorted(st_a.items())))
        print('B: %s' % dict(sorted(st_b.items())))
        print('(block,pass) groups differing: %d, present in only one file: %d' % (bad_groups, missing))
        for e in examples[:10]:
            print('  ' + e)
        ok = (bad_groups == 0 and missing == 0 and not st_a.get('count_inconsistent')
              and not st_b.get('count_inconsistent'))
        same_bytes = subprocess.run(['cmp', '-s', sa, sb]).returncode == 0
        print('canonical dumps byte-identical: %s' % ('yes' if same_bytes else 'no'))
        print('RESULT: %s' % ('IDENTICAL' if ok and same_bytes else 'DIFFERENT'))
        sys.exit(0 if ok and same_bytes else 1)
    finally:
        os.unlink(sa)
        os.unlink(sb)


if __name__ == '__main__':
    main()
