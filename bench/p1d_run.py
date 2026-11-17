"""P1d merge verification with the mandatory shared resource policy."""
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
import time
import policy

def run_capped(command, cpus=CPUS, **kwargs):
    available = check_memory()
    with (ROOT/"bench/results/p1d/admission.jsonl").open("a") as audit:
        audit.write(json.dumps(dict(command=list(map(str,command)), cpus=cpus, mem_available_gib=available/GIB, utc=__import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()))+"\n")
    return policy.run_capped(command, cpus, **kwargs)
BASE=ROOT/'bench/results/p1d'
BASE.mkdir(parents=True,exist_ok=True)
W=ROOT/'wt/p1-merge'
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
        binary=BASE/'B.avx512bw'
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
        mk=ROOT/'tmp/p1d-tests.mk'
        recipes=[]
        for name in ('index_memory','growth','reuse'):
            link='-lpthread'
            recipes.append(f'\tg++-15 -g -O3 -mavx512bw -Isrc test/p1/{name}.cpp {link} -o {ROOT}/tmp/p1d-{name}')
        mk.write_text('all:\n'+'\n'.join(recipes)+'\n')
        with (BASE/'source-tests.log').open('w') as log:
            run_capped(['nice','-n','19','make','-j4','-f',mk],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
            for value in ('0','1',None):
                env={**os.environ}
                if value is None: env.pop('BWAOPT_THP',None)
                else: env['BWAOPT_THP']=value
                run_capped([ROOT/'tmp/p1d-index_memory',ROOT/'tmp/p1d-index.data'],'158-161',env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
            for name in ('growth','reuse'):
                run_capped([ROOT/f'tmp/p1d-{name}'],'158-161',stdout=log,stderr=subprocess.STDOUT,check=True)
            p=run_capped([BASE/'B.avx512bw','mem','-t','257'],'158-161',stdout=log,stderr=subprocess.PIPE,text=True)
            assert p.returncode==1 and 'Error: number of threads must not exceed 256' in p.stderr
            for n in ('128','129','256'):
                p=run_capped([BASE/'B.avx512bw','mem','-t',n],'158-161',stdout=log,stderr=subprocess.PIPE,text=True)
                assert p.returncode==1 and 'number of threads must not exceed' not in p.stderr
            # Debug bounds and highest valid slot, without starting 256 workers.
            probe=ROOT/'tmp/p1d-prof.cpp'
            probe.write_text('#include "macro.h"\n#include <sys/wait.h>\n#include <unistd.h>\n#include <signal.h>\nint main(){tprof_row r={}; r[255]=17; if(r[255]!=17)return 1; pid_t p=fork(); if(!p){r[256]=1;_exit(0);} int s; waitpid(p,&s,0); return !(WIFSIGNALED(s) && WTERMSIG(s)==SIGABRT); }\n')
            run_capped(['nice','-n','19','g++-15','-O0','-Isrc',probe,'-o',ROOT/'tmp/p1d-prof'],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
            # Avoid a core dump for the intentional assertion.
            run_capped(['prlimit','--core=0','--',ROOT/'tmp/p1d-prof'],'158-161',stdout=log,stderr=subprocess.STDOUT,check=True)
    print('PASS harness, loader, scratch and profiling tests',flush=True)

def multi():
    print('Waiting for heavy.lock: all ISA builds',flush=True)
    with heavy_lock():
        scope_probe(BASE/'multi-preflight.log')
        with (BASE/'multi.log').open('w') as log:
            run_capped(['nice','-n','19','make','-j4','multi','CC=gcc-15','CXX=g++-15'],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
        sizes={name:(W/name).stat().st_size for name in ('bwa-mem2','bwa-mem2.sse41','bwa-mem2.sse42','bwa-mem2.avx','bwa-mem2.avx2','bwa-mem2.avx512bw')}
        (BASE/'multi.json').write_text(json.dumps(sizes,indent=2)+'\n')
    print('PASS all ISA builds',flush=True)

def p5tests():
    print('Waiting for heavy.lock: quick P5 tests (plain builds)',flush=True)
    with heavy_lock():
        scope_probe(BASE/'p5-preflight.log')
        b=BASE/'p5'; b.mkdir(exist_ok=True)
        with (BASE/'p5-tests.log').open('w') as log:
            run_capped(['bash','test/p5/build_kswv_stock.sh',b],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
            flags=f'-O2 -g -fpermissive -mavx512bw -DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1 -I{W}/src -I{W}/ext/safestringlib/include -I{W}/test/p5'
            libs=f'-L{W} -lbwa -L{W}/ext/safestringlib -lsafestring -lz -lpthread -lm'
            mk=ROOT/'tmp/p1d-p5.mk'
            mk.write_text(f"""all: {b}/sort_exact_test {b}/rescue_util_test {b}/dedup_test {b}/kswv_test
{b}/sort_exact_test:
	g++-15 {flags} {W}/test/p5/sort_exact_test.cpp -o $@
{b}/rescue_util_test:
	g++-15 {flags} {W}/test/p5/rescue_util_test.cpp {libs} -o $@
{b}/dedup_test:
	g++-15 {flags} {W}/test/p5/dedup_test.cpp {libs} -o $@
{b}/kswv_stock.o:
	g++-15 {flags} -I{b} -Dkswv=kswv_stock -c {b}/kswv_stock.cpp -o $@
{b}/kswv_p5.o:
	g++-15 {flags} -c {W}/src/kswv.cpp -o $@
{b}/kswv_test: {b}/kswv_stock.o {b}/kswv_p5.o
	g++-15 {flags} -I{b} {W}/test/p5/kswv_test.cpp $^ -o $@
""")
            run_capped(['nice','-n','19','make','-j4','-f',mk],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
            for test in ('sort_exact_test','rescue_util_test','dedup_test','kswv_test'):
                run_capped([b/test],'158-161',cwd=W,stdout=log,stderr=subprocess.STDOUT,check=True)
    print('PASS all four plain P5 tests; ASan omitted under mandatory RLIMIT_AS',flush=True)

def run(name,binary,t,dataset='L',default=False):
    out=BASE/name
    if out.exists(): raise RuntimeError('Refusing existing run '+name)
    out.mkdir()
    golden=ROOT/(f'bench/golden/defK/{dataset}.t{t}.sam' if default else f'bench/golden/K1e8/{dataset}.sam')
    env={**os.environ,'BWAOPT_CAP':'rlimit','BWAOPT_GOLDEN':str(golden),'BWAOPT_THP':'0'}
    args=[] if default else ['-K','100000000']
    cpus={8:'46,47,48,53,54,55,60,61',16:CPUS16,32:CPUS32}[t]
    print('Waiting for harness heavy.lock:',name,flush=True)
    with (out/'harness.log').open('w') as log:
        subprocess.run([str(ROOT/'bench/run_bwa.sh'),str(binary),dataset,str(t),cpus,str(out),*args],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    identity=json.loads((out/'identity.json').read_text())
    assert identity['exit_code']==0
    (out/'out.sam').unlink()
    m=json.loads((out/'metrics.json').read_text())
    print('PASS',name,'strict identity; wall',m['wall_seconds'],flush=True)

def queue():
    fixed=BASE/'B.avx512bw'
    run('identity-L-t16-K1e8',fixed,16)
    run('identity-L-t32-K1e8',fixed,32)
    run('identity-L-t16-defaultK',fixed,16,default=True)
    run('identity-L-t8-defaultK',fixed,8,default=True)
    for dataset in ('S','M'):
        run(f'identity-{dataset}-t16-K1e8',fixed,16,dataset=dataset)
    original=ROOT/'build/opt-m2/bwa-mem2.avx512bw'
    shutil.copy2(original,BASE/'A.avx512bw')
    (BASE/'A.avx512bw.source.json').write_text(json.dumps(dict(git_describe='4dd1d79fd1208fae5281a81a8afa7c0f8587f495',binary_origin=str(original),arch='avx512',sha256=hashlib.sha256(original.read_bytes()).hexdigest())))
    for rep in (1,2,3):
        for arm in ('A','B'):
            run(f'{arm}-L-t16-r{rep}',BASE/(arm+'.avx512bw'),16)
    # The strict L/8T default-K run above also supplies the requested RSS check.
    (BASE/'complete.txt').write_text('All six identity checks and six A/B runs passed strict identity.\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=('build','tests','p5tests','multi','queue','all'));a=p.parse_args()
    if a.mode=='all':
        for f in (build,tests,p5tests,multi,queue): f()
    else: globals()[a.mode]()
