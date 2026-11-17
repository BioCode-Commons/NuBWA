"""P1b builds and strictly gated measurements; resource policy is mandatory."""
import argparse
import json
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import time
from policy import *
BASE=ROOT/'bench/results/p1b'
BASE.mkdir(parents=True,exist_ok=True)
W=ROOT/'wt/p1b-build'
ARMS={'A':('ce340d9','avx512'),'B':('c5404bf','avx512'),
      'C':('4ca7cb9','znver4'),'D':('eaf8f13','znver4')}
C={16:'46-48,53-55,60-62,67-69,74-77',32:'46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-159'}

def build_all():
    for arm,(commit,arch) in ARMS.items():
        binary=BASE/(arm+'.avx512bw')
        if binary.exists():
            raise RuntimeError('Refusing existing binary '+str(binary))
        print('Waiting for heavy.lock: build',arm,flush=True)
        with heavy_lock():
            scope_probe(BASE/(arm+'-build-preflight.log'))
            subprocess.run(['git','-C',str(W),'checkout','--detach',commit],check=True)
            with (BASE/(arm+'-build.log')).open('w') as log:
                for args in (['clean'],['-j4','arch='+arch,'CC=gcc-15','CXX=g++-15','EXE=bwa-mem2.avx512bw']):
                    check_memory()
                    run_capped(['nice','-n','19','make',*args],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
            shutil.copy2(W/'bwa-mem2.avx512bw',binary)
            full=subprocess.check_output(['git','-C',str(W),'rev-parse','HEAD'],text=True).strip()
            binary.with_name(binary.name+'.source.json').write_text(json.dumps(dict(git_describe=full,arch=arch,lto=False,make_jobs=4)))
        print('BUILT',arm,full,flush=True)

def tests():
    print('Waiting for heavy.lock: tests',flush=True)
    with heavy_lock():
        scope_probe(BASE/'tests-preflight.log')
        import unittest
        import test_harness
        with (BASE/'harness-tests.log').open('w') as log:
            result=unittest.TextTestRunner(stream=log,verbosity=2).run(unittest.defaultTestLoader.loadTestsFromModule(test_harness))
            if not result.wasSuccessful(): raise RuntimeError('Harness tests failed')
        mk=ROOT/'tmp/p1b-tests.mk'
        mk.write_text('all:\n\tg++-15 -O3 -mavx512bw -ffp-contract=off -Isrc test/p1/index_memory.cpp -lpthread -o /home/wxedward/bwa-opt/tmp/p1b-index-test\n\tg++-15 -O3 -march=znver4 -mavx512bw -ffp-contract=off -Isrc test/p1/reuse.cpp libbwa.a -Lext/safestringlib -lsafestring -lpthread -lm -lz -o /home/wxedward/bwa-opt/tmp/p1b-reuse-test\n')
        with (BASE/'source-tests.log').open('w') as log:
            run_capped(['nice','-n','19','make','-j4','-f',mk],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
            for value in ('0','1'):
                run_capped([ROOT/'tmp/p1b-index-test',ROOT/'tmp/p1b-index.data'],'158-161',env={**os.environ,'BWAOPT_THP':value},stdout=log,stderr=subprocess.STDOUT,check=True)
            run_capped([ROOT/'tmp/p1b-reuse-test'],'158-161',stdout=log,stderr=subprocess.STDOUT,check=True)
    print('PASS harness and source tests',flush=True)

def check_harness():
    import unittest
    import test_harness
    print('Waiting for heavy.lock: final harness check',flush=True)
    with heavy_lock():
        scope_probe(BASE/'harness-final-preflight.log')
        with (BASE/'harness-tests-final.log').open('w') as log:
            result=unittest.TextTestRunner(stream=log,verbosity=2).run(unittest.defaultTestLoader.loadTestsFromModule(test_harness))
            if not result.wasSuccessful(): raise RuntimeError('Final harness tests failed')
    print('PASS final harness check',flush=True)


def run(arm,t,rep,thp=False):
    name=f'{arm}-L-t{t}-r{rep}'+('-thp' if thp else '')
    out=BASE/name
    if out.exists():
        raise RuntimeError('Refusing existing run '+name)
    out.mkdir()
    binary=BASE/(arm+'.avx512bw')
    env={**os.environ,'BWAOPT_CAP':'rlimit','BWAOPT_GOLDEN':str(ROOT/'bench/golden/K1e8/L.sam')}
    if thp: env.pop('BWAOPT_THP',None)
    else: env['BWAOPT_THP']='0'
    print('Waiting for harness heavy.lock:',name,flush=True)
    with (out/'harness.log').open('w') as log:
        p=subprocess.Popen([str(ROOT/'bench/run_bwa.sh'),str(binary),'L',str(t),C[t],str(out),'-K','100000000'],env=env,stdout=log,stderr=subprocess.STDOUT)
        samples=[]
        while p.poll() is None:
            for proc in Path('/proc').glob('[0-9]*'):
                try:
                    cmd=(proc/'cmdline').read_bytes().split(b'\0')
                    if cmd and cmd[0]==str(binary).encode():
                        samples.append(dict(pid=int(proc.name),time=time.time(),smaps_rollup=(proc/'smaps_rollup').read_text()))
                except OSError: pass
            time.sleep(1)
        (out/'smaps.json').write_text(json.dumps(samples,indent=2)+'\n')
        if p.returncode:
            raise RuntimeError('Harness or identity failed '+name+'; inspect '+str(out))
    identity=json.loads((out/'identity.json').read_text())
    if identity['exit_code']!=0: raise RuntimeError('Missing strict acceptance')
    (out/'out.sam').unlink()
    m=json.loads((out/'metrics.json').read_text())
    print('PASS',name,'wall',m['wall_seconds'],'PROCESS',m['profile_values'].get('PROCESS() (Total compute time + (read + SAM) IO time)'),flush=True)

def queue():
    for rep in range(1,4):
        for arm in ARMS: run(arm,16,rep)
    med={arm:statistics.median(json.loads((BASE/f'{arm}-L-t16-r{rep}/metrics.json').read_text())['wall_seconds'] for rep in range(1,4)) for arm in ARMS if arm!='A'}
    best=min(med,key=med.get)
    (BASE/'selection.json').write_text(json.dumps(dict(best=best,median_wall=med,criterion='Lowest 16T median wall among B/C/D'),indent=2)+'\n')
    for rep in range(1,3):
        for arm in ('A',best): run(arm,32,rep)
    run(best,16,1,True)
    (BASE/'complete.txt').write_text('All 17 runs strictly identical.\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['build','tests','queue','check-harness']);a=p.parse_args()
    {'build':build_all,'tests':tests,'queue':queue,'check-harness':check_harness}[a.mode]()
