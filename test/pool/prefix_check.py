#!/usr/bin/env python3
"""Error-run contract check. usage: prefix_check.py STOCK.sam NEW.sam STOCK.err NEW.err
- the fatal message line is the same in both stderr logs;
- NEW stdout (without @PG) and STOCK stdout (without @PG) agree byte for byte up to
  the shorter one (both are prefixes of the same output);
- NEW stdout ends at a batch boundary and contains every batch older than the failing
  one: its primary-record count equals the reads of batches 0..k-1, where k is the
  batch whose compute step was running when stock failed (stock's compute steps run
  one batch at a time and log "Calling mem_process_seqs.., task: k" first) and the
  batch sizes come from stock's "read_chunk ... nseq: N" lines (in read order);
- NEW stdout ends with a newline.
Prints OK or a reason; exit 0/1."""
import re, sys

def body(fn):
    with open(fn, 'rb') as f:
        return b''.join(l for l in f if not l.startswith(b'@PG'))

def fatal(fn):
    with open(fn, errors='replace') as f:
        return [l.rstrip('\n') for l in f if re.match(r'^\[[A-Za-z_0-9]+\] .*(different names|Abort)', l)]

st, nw, se, ne = sys.argv[1:5]
a, b = body(st), body(nw)
fs, fn = fatal(se), fatal(ne)
if not fs or fs[:1] != fn[:1]:
    print('FATAL-MESSAGE stock=%r new=%r' % (fs[:1], fn[:1])); sys.exit(1)
m = min(len(a), len(b))
if a[:m] != b[:m]:
    i = next(i for i in range(m) if a[i] != b[i])
    print('NOT-A-COMMON-PREFIX at byte %d' % i); sys.exit(1)
if b and not b.endswith(b'\n'):
    print('NEW-NOT-NEWLINE-TERMINATED'); sys.exit(1)
nseq, task = [], -1
with open(se, errors='replace') as f:
    for l in f:
        mm = re.search(r'read_chunk: \d+, work_chunk_size: \d+, nseq: (\d+)', l)
        if mm and int(mm.group(1)) > 0: nseq.append(int(mm.group(1)))
        mm = re.search(r'Calling mem_process_seqs\.\., task: (\d+)', l)
        if mm: task = int(mm.group(1))
        if fs[0] in l: break
if task < 0:
    print('NO-TASK-LINE-IN-STOCK-LOG'); sys.exit(1)
expect = sum(nseq[:task])
prim = 0
for l in b.split(b'\n'):
    if not l or l.startswith(b'@'): continue
    if int(l.split(b'\t', 2)[1]) & 0x900 == 0: prim += 1
if prim != expect:
    print('BATCH-BOUNDARY new primary=%d expected=%d (failing batch %d, sizes %s)' % (prim, expect, task, nseq[:task + 1])); sys.exit(1)
sa = sum(1 for l in a.split(b'\n') if l and not l.startswith(b'@') and int(l.split(b'\t', 2)[1]) & 0x900 == 0)
print('OK failing_batch=%d new_reads=%d stock_reads=%d' % (task, prim, sa))
