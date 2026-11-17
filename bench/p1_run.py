"""P1 bounded builds, sequential harness runs, identity checks and THP evidence."""
import argparse
import json
import re
import subprocess
import time
from pathlib import Path
import sys
sys.path.insert(0, '/home/wxedward/bwa-opt/bench')
from policy import *
W = ROOT/'wt/p1-mech'
BASE = ROOT/'bench/results/p1'
BASE.mkdir(exist_ok=True, parents=True)
C = {8:'46,47,48,53,54,55,60,61',16:'46-48,53-55,60-62,67-69,74-77',32:'46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-159'}

def build(name, arch, lto):
    print('Waiting for heavy.lock: build', name, flush=True)
    with heavy_lock():
        scope_probe(BASE/(name+'-build-preflight.log'))
        check_memory()
        flags = ['arch='+arch,'CC=gcc-15','CXX=g++-15','EXE=bwa-mem2.avx512bw']
        if lto: flags += ['lto=1']
        with (BASE/(name+'-build.log')).open('w') as f:
            for args in (['clean'],['-j4',*flags]):
                p = subprocess.run(scope_command(['nice','-n','19','make',*args], '158-161'), cwd=W, stdout=f, stderr=subprocess.STDOUT)
                if p.returncode: raise RuntimeError('Build failed: '+str(name))
        import shutil
        dst=BASE/(name+'.avx512bw')
        shutil.copy2(W/'bwa-mem2.avx512bw',dst)
        patch=subprocess.check_output(['git','-C',str(W),'diff','HEAD'],text=True)
        (BASE/(name+'-source.patch')).write_text(patch)
        source=subprocess.check_output(['git','-C',str(W),'rev-parse','HEAD'],text=True).strip()
        (dst.with_name(dst.name+'.source.json')).write_text(json.dumps(dict(git_describe=source,arch=arch,lto=lto)))
        print('BUILT', name, flush=True)

def run(name,binary,t,fixed):
    out=BASE/name
    if (out/'metrics.json').exists():
        raise RuntimeError('Refusing saved run '+name)
    print('Waiting for harness heavy.lock:',name,flush=True)
    out.mkdir(exist_ok=True)
    with (out/'harness.log').open('w') as log:
        p=subprocess.Popen([str(ROOT/'bench/run_bwa.sh'),str(binary),'L',str(t),C[t],str(out),*(['-K','100000000'] if fixed else [])],stdout=log,stderr=subprocess.STDOUT)
        samples=[]
        while p.poll() is None:
            for proc in Path('/proc').glob('[0-9]*'):
                try:
                    cmd=(proc/'cmdline').read_bytes().split(b'\0')
                    if cmd and cmd[0] == str(binary).encode():
                        sample=(proc/'smaps_rollup').read_text()
                        if sample:
                            samples.append(dict(pid=int(proc.name),time=time.time(),smaps_rollup=sample))
                            (out/'smaps.json').write_text(json.dumps(samples,indent=2))
                except (OSError,ProcessLookupError): pass
            time.sleep(1)
        if p.returncode: raise RuntimeError('Harness failed '+name)
    print('Comparing',name,flush=True)
    with heavy_lock():
        check_memory()
        golden=ROOT/('bench/golden/K1e8/L.sam' if fixed else 'bench/golden/defK/L.t16.sam')
        with (out/'identity.json').open('w') as f:
            rc=subprocess.run([str(ROOT/'bench/cmp_sam.sh'),str(golden),str(out/'out.sam')],stdout=f).returncode
        if rc not in (0,1): raise RuntimeError('Comparison failed '+name)
        (out/'out.sam').unlink()
        if rc: raise RuntimeError('SAM DIFFERENT '+name)
    m=json.loads((out/'metrics.json').read_text())
    print('PASS',name,'wall',m['wall_seconds'],'PROCESS',m['profile_values'].get('PROCESS() (Total compute time + (read + SAM) IO time)'),'load',m['index_load_seconds'],'sys',m['sys_seconds'],flush=True)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('mode',choices=['build','run']);a.add_argument('name');a.add_argument('--arch',default='avx512');a.add_argument('--lto',action='store_true');a.add_argument('--binary');a.add_argument('--threads',type=int,default=16);a.add_argument('--default-k',action='store_true')
    x=a.parse_args()
    if x.mode=='build': build(x.name,x.arch,x.lto)
    else: run(x.name,Path(x.binary).resolve(),x.threads,not x.default_k)
