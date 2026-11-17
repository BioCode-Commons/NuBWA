"""P1c review-fix verification with the mandatory shared resource policy."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import unittest
from policy import *
BASE=ROOT/'bench/results/p1c'
BASE.mkdir(parents=True,exist_ok=True)
W=ROOT/'wt/p1-on-m1'
CPUS16='46-48,53-55,60-62,67-69,74-77'
CPUS32='46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-159'

def build():
    print('Waiting for heavy.lock: clean AVX-512 build',flush=True)
    with heavy_lock():
        scope_probe(BASE/'build-preflight.log')
        with (BASE/'build.log').open('w') as log:
            for args in (['clean'],['-j4','arch=avx512','CC=gcc-15','CXX=g++-15','EXE=bwa-mem2.avx512bw']):
                check_memory()
                run_capped(['nice','-n','19','make',*args],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
        binary=BASE/'Dprime.avx512bw'
        shutil.copy2(W/'bwa-mem2.avx512bw',binary)
        commit=subprocess.check_output(['git','-C',str(W),'rev-parse','HEAD'],text=True).strip()
        binary.with_name(binary.name+'.source.json').write_text(json.dumps(dict(git_describe=commit,arch='avx512',make_jobs=4,thp_default=False)))
        # Prove a header used transitively by pipeio is tracked by compiler .d.
        deps=(W/'src/pipeio.d').read_text()
        assert 'src/macro.h' in deps
        (W/'src/macro.h').touch()
        with (BASE/'dependency-rebuild.log').open('w') as log:
            run_capped(['nice','-n','19','make','-j4','-n','arch=avx512','CC=gcc-15','CXX=g++-15','EXE=bwa-mem2.avx512bw'],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
        assert '-c ' in (BASE/'dependency-rebuild.log').read_text()
        assert 'src/pipeio.cpp -o src/pipeio.o' in (BASE/'dependency-rebuild.log').read_text()
    print('PASS clean build and pipeio header dependency',flush=True)

def tests():
    print('Waiting for heavy.lock: unit tests',flush=True)
    with heavy_lock():
        scope_probe(BASE/'tests-preflight.log')
        import test_harness
        with (BASE/'harness-tests.log').open('w') as log:
            result=unittest.TextTestRunner(stream=log,verbosity=2).run(unittest.defaultTestLoader.loadTestsFromModule(test_harness))
            if not result.wasSuccessful(): raise RuntimeError('Harness tests failed')
        mk=ROOT/'tmp/p1c-tests.mk'
        recipes=[]
        for name in ('index_memory','growth','reuse'):
            link='libbwa.a -Lext/safestringlib -lsafestring -lpthread -lm -lz' if name=='reuse' else '-lpthread'
            recipes.append(f'\tg++-15 -g -O3 -mavx512bw -Isrc test/p1/{name}.cpp {link} -o {ROOT}/tmp/p1c-{name}')
        mk.write_text('all:\n'+'\n'.join(recipes)+'\n')
        with (BASE/'source-tests.log').open('w') as log:
            run_capped(['nice','-n','19','make','-j4','-f',mk],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
            for value in ('0','1',None):
                env={**os.environ}
                if value is None: env.pop('BWAOPT_THP',None)
                else: env['BWAOPT_THP']=value
                run_capped([ROOT/'tmp/p1c-index_memory',ROOT/'tmp/p1c-index.data'],'158-161',env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
            for name in ('growth','reuse'):
                run_capped([ROOT/f'tmp/p1c-{name}'],'158-161',stdout=log,stderr=subprocess.STDOUT,check=True)
            p=run_capped([BASE/'Dprime.avx512bw','mem','-t','257'],'158-161',stdout=log,stderr=subprocess.PIPE,text=True)
            assert p.returncode==1 and 'Error: number of threads must not exceed 256' in p.stderr
            for n in ('128','129','256'):
                p=run_capped([BASE/'Dprime.avx512bw','mem','-t',n],'158-161',stdout=log,stderr=subprocess.PIPE,text=True)
                assert p.returncode==1 and 'number of threads must not exceed' not in p.stderr
            # Debug bounds and highest valid slot, without starting 256 workers.
            probe=ROOT/'tmp/p1c-prof.cpp'
            probe.write_text('#include "macro.h"\n#include <sys/wait.h>\n#include <unistd.h>\n#include <signal.h>\nint main(){tprof_row r={}; r[255]=17; if(r[255]!=17)return 1; pid_t p=fork(); if(!p){r[256]=1;_exit(0);} int s; waitpid(p,&s,0); return !(WIFSIGNALED(s) && WTERMSIG(s)==SIGABRT); }\n')
            run_capped(['nice','-n','19','g++-15','-O0','-Isrc',probe,'-o',ROOT/'tmp/p1c-prof'],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
            # Avoid a core dump for the intentional assertion.
            run_capped(['prlimit','--core=0','--',ROOT/'tmp/p1c-prof'],'158-161',stdout=log,stderr=subprocess.STDOUT,check=True)
    print('PASS harness, loader, scratch, kernel reuse and profiling tests',flush=True)

def multi():
    print('Waiting for heavy.lock: all ISA builds',flush=True)
    with heavy_lock():
        scope_probe(BASE/'multi-preflight.log')
        with (BASE/'multi.log').open('w') as log:
            run_capped(['nice','-n','19','make','-j4','multi','CC=gcc-15','CXX=g++-15'],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
        sizes={name:(W/name).stat().st_size for name in ('bwa-mem2','bwa-mem2.sse41','bwa-mem2.sse42','bwa-mem2.avx','bwa-mem2.avx2','bwa-mem2.avx512bw')}
        (BASE/'multi.json').write_text(json.dumps(sizes,indent=2)+'\n')
    print('PASS all ISA builds',flush=True)

def run(name,binary,t,default=False):
    out=BASE/name
    if out.exists(): raise RuntimeError('Refusing existing run '+name)
    out.mkdir()
    golden=ROOT/('bench/golden/defK/L.t16.sam' if default else 'bench/golden/K1e8/L.sam')
    env={**os.environ,'BWAOPT_CAP':'rlimit','BWAOPT_GOLDEN':str(golden),'BWAOPT_THP':'0'}
    args=[] if default else ['-K','100000000']
    print('Waiting for harness heavy.lock:',name,flush=True)
    with (out/'harness.log').open('w') as log:
        subprocess.run([str(ROOT/'bench/run_bwa.sh'),str(binary),'L',str(t),CPUS16 if t==16 else CPUS32,str(out),*args],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    identity=json.loads((out/'identity.json').read_text())
    assert identity['exit_code']==0
    (out/'out.sam').unlink()
    m=json.loads((out/'metrics.json').read_text())
    print('PASS',name,'strict identity; wall',m['wall_seconds'],flush=True)

def queue():
    fixed=BASE/'Dprime.avx512bw'
    run('identity-L-t16-K1e8',fixed,16)
    run('identity-L-t32-K1e8',fixed,32)
    run('identity-L-t16-defaultK',fixed,16,True)
    original=ROOT/'bench/results/p1b/A.avx512bw'
    provenance=json.loads(original.with_name(original.name+'.source.json').read_text())
    assert provenance['git_describe']=='ce340d9d021db1afeff8e296bbbace5333536e2a'
    shutil.copy2(original,BASE/'A.avx512bw')
    shutil.copy2(original.with_name(original.name+'.source.json'),BASE/'A.avx512bw.source.json')
    for rep in (1,2):
        for arm in ('A','Dprime'):
            run(f'{arm}-L-t16-r{rep}',BASE/(arm+'.avx512bw'),16)
    (BASE/'complete.txt').write_text('All three identity checks and four A/B runs passed strict identity.\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=('build','tests','multi','queue'));a=p.parse_args()
    globals()[a.mode]()
