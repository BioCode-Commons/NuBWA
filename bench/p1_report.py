"""Generate P1 tables from measured evidence; no estimates for missing runs."""
import json
import re
from pathlib import Path
from statistics import median
import sys
sys.path.insert(0, '/home/wxedward/bwa-opt/bench')
from policy import ROOT
B=ROOT/'bench/results/p1'
PROCESS='PROCESS() (Total compute time + (read + SAM) IO time)'
def row(name):
 m=json.loads((B/name/'metrics.json').read_text());p=m['profile_values']
 return [m['wall_seconds'],p[PROCESS],p['SMEM compute avg'],p['SAL compute avg'],p['BSW time, avg'],p['--WORKER_SAM avg'],m['index_load_seconds'],m['sys_seconds'],m['max_rss_gib']]
def thp(name):
 a=json.loads((B/name/'smaps.json').read_text())
 return max(int(re.search(r'AnonHugePages:\s*(\d+)',x['smaps_rollup'])[1]) for x in a)/1024**2
def identical(name): return json.loads((B/name/'identity.json').read_text())['identical']
items=[('B2 initial parallel reads','b2-L-t16'),('B2 + parallel first touch','b2-touch-L-t16'),('B3 SAL prefetch','b3-L-t16'),('B11 znver4','b11-znver4-L-t16'),('B11 znver4 + LTO','b11-lto-L-t16'),('B4 before fault guard','b4-L-t16'),('B4 final + THP fault guard','b4-adaptive-L-t16')]
text='''# P1 mechanical optimization measurements

Times are seconds; RSS is GiB. SMEM, SAL, and BSW are per-worker averages; SAM is elapsed pool time. SAL includes MEM_SA. All measurements use L, the documented CPUS sets, and `-K 100000000`, except the explicitly labelled default-K check. Identity ignores only @PG and uses `cmp_sam.sh` against the supplied golden.

| Item | Identical? | Wall | PROCESS | SMEM | SAL | BSW | SAM | Load | Sys | RSS | Wall Δ vs stock median | PROCESS Δ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
'''
base=[169.69,155.73,56.27,11.13,29.14,47.03,11.08,24.06,18.65]
text+='| Stock 16T median | yes | '+' | '.join(f'{x:.2f}' for x in base)+' | — | — |\n'
for item,name in items:
 if not (B/name/'identity.json').exists():continue
 v=row(name);text+=f'| {item} | {identical(name)} | '+' | '.join(f'{x:.2f}' for x in v)+f' | {(v[0]/base[0]-1)*100:+.2f}% | {(v[1]/base[1]-1)*100:+.2f}% |\n'
text+='\nMEM_SA measurements: '
text+=', '.join(f"{name}: {json.loads((B/name/'metrics.json').read_text())['profile_values']['MEM_SA avg']:.2f}" for _,name in items if (B/name/'identity.json').exists())+'.\n'
text+='''
## Final scaling

| Threads | Reps | Identical? | Median wall | Wall range | Median PROCESS | PROCESS range | Stock wall / PROCESS | Wall speedup | PROCESS speedup | Median RSS | Median load | Median peak AnonHugePages |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
'''
for t,stock in [(8,(307.32,293.39)),(16,(169.69,155.73)),(32,(107.97,93.78))]:
 names=[f'final-L-t{t}-r{r}' for r in range(1,4)]
 if not all((B/n/'identity.json').exists() for n in names):continue
 v=[row(n) for n in names];w=median(x[0] for x in v);p=median(x[1] for x in v)
 text+=f'| {t} | 3 | {"yes" if all(identical(n)=="yes" for n in names) else "NO"} | {w:.2f} | {min(x[0] for x in v):.2f}–{max(x[0] for x in v):.2f} | {p:.2f} | {min(x[1] for x in v):.2f}–{max(x[1] for x in v):.2f} | {stock[0]:.2f} / {stock[1]:.2f} | {stock[0]/w:.3f}× | {stock[1]/p:.3f}× | {median(x[8] for x in v):.2f} | {median(x[6] for x in v):.2f} | {median(thp(n) for n in names):.2f} |\n'
name='final-default-L-t16'
if (B/name/'identity.json').exists():
 text+=f'\nDefault-K L/16T identity vs `bench/golden/defK/L.t16.sam`: **{identical(name)}**; wall {row(name)[0]:.2f} s.\n'
notes=B/'report-notes.md'
if notes.exists():text+='\n'+notes.read_text()
lines=text.splitlines()
for i,line in enumerate(lines):
 if line.startswith('|---') and i and lines[i-1].startswith('|'):
  lines[i]='|'+'---|'*(len(lines[i-1].split('|'))-2)
text='\n'.join(lines)+'\n'
(ROOT/'bench/P1_REPORT.md').write_text(text)
w=ROOT/'wt/p1-mech/bench';w.mkdir(exist_ok=True);(w/'P1_REPORT.md').write_text(text)
print(text)
