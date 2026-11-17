import json,hashlib,re,subprocess
from pathlib import Path
import sys
sys.path.insert(0,'/home/wxedward/bwa-opt/bench')
from policy import *
B=ROOT/'bench/results/p1';W=ROOT/'wt/p1-mech'
C={8:'46,47,48,53,54,55,60,61',16:'46-48,53-55,60-62,67-69,74-77',32:'46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-159'}
expected=[f'final-L-t{t}-r{r}' for r in range(1,4) for t in (8,16,32)]+['final-default-L-t16']
assert all((B/n/'identity.json').exists() for n in expected),'Final matrix incomplete'
rows=[]
for p in sorted(B.glob('*/metrics.json')):
 m=json.loads(p.read_text());d=p.parent;i=json.loads((d/'identity.json').read_text())
 assert m['exit_code']==0 and i['identical']=='yes' and i['headers_identical_ignoring_PG']
 assert m['memory_cap']=='40G' and m['experiment_env']['BWAOPT_CAP']=='rlimit'
 assert m['mem_available_start_gib']>=30 and m['cpulist']==C[m['threads']]
 assert m['max_rss_gib']<40 and not (d/'out.sam').exists()
 assert not any(k in m['experiment_env'] for k in ['GLIBC_TUNABLES','LD_PRELOAD'])
 if d.name in expected:
  assert m['binary_md5']==hashlib.md5((B/'b4-adaptive.avx512bw').read_bytes()).hexdigest()
  cmd=m['command'];assert ('-K' not in cmd) if 'default' in d.name else cmd[cmd.index('-K')+1]=='100000000'
 rows.append(dict(name=d.name,wall=m['wall_seconds'],load=m['index_load_seconds'],mem_available_gib=m['mem_available_start_gib']))
assert 'limit 0.000 ms' in (B/'index-test.log').read_text()
assert 'PASS: scratch growth' in (B/'reuse-test.log').read_text()
# Replace C++ comments/strings with equal-length spaces for brace matching.
token=re.compile(r'"(?:\\.|[^"\\])*"|\x27(?:\\.|[^\x27\\])*\x27|//[^\n]*|/\*.*?\*/',re.S)
def bodies(s,pattern):
 clean=token.sub(lambda m:' '*len(m[0]),s);out={}
 for m in re.finditer(pattern,clean,re.M):
  start=clean.index('{',m.end());level=1;end=start+1
  while level:
   level+=(clean[end]=='{')-(clean[end]=='}');end+=1
  name=m[1];out[name]=hashlib.sha256(s[start:end].encode()).hexdigest()
 return out
protected={}
for file,pattern in [('src/FMI_search.cpp',r'^[^\n;{}]*FMI_search::(getSMEMs\w*|backwardExt|forwardExt)\s*\('),('src/bwamem.cpp',r'^SMEM\s*\*\s*(mem_collect_smem)\s*\(')]:
 old=subprocess.check_output(['git','-C',str(W),'show','bb12b68:'+file],text=True)
 a=bodies(old,pattern);z=bodies((W/file).read_text(),pattern)
 assert a and a==z,(file,a,z);protected[file]=a
result=dict(passed=True,runs=rows,min_mem_available_gib=min(x['mem_available_gib'] for x in rows),protected_function_sha256=protected,initial_discovery_resource_violation='Unpinned/uncapped read-only pwd, rg, cat; documented in report')
(B/'final-verification.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS',len(rows),'identical capped runs; final matrix/default-K complete; SAM cleanup and protected functions verified')
