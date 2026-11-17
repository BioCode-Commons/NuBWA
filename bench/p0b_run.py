"""Sequential, resumable P0b measurements. No concurrent index loads."""
import gzip
import json
import os
from pathlib import Path
import subprocess
from policy import *
BASE = ROOT/'bench/results/p0b'
BASE.mkdir(parents=True,exist_ok=True)
C = {1:'46',4:'46-48,53',8:'46,47,48,53,54,55,60,61',16:'46-48,53-55,60-62,67-69,74-77',18:'46-48,53-55,60-62,67-69,74-79',32:'46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-159'}
STOCK = ROOT/'build/stock/bwa-mem2.avx512bw'

def compare(a,b,name):
    dest=BASE/(name+'.json')
    return strict_gate(a, b, dest)

def diagnose(a,b,name):
    # Different default-K thread counts intentionally have different batching.
    # This comparison describes differences; it is never an acceptance decision.
    with heavy_lock():
        check_memory()
        p=run_capped([ROOT/'bench/cmp_sam.sh',a,b],capture_output=True,text=True)
        if p.returncode not in (0,1): raise RuntimeError(p.stderr)
        (BASE/(name+'.json')).write_text(p.stdout)


def run(name,ds,t,fixed=True,golden=None,env=None,binary=STOCK,check=None):
    out=BASE/name
    if (out/'identity.json').exists() and json.loads((out/'identity.json').read_text()).get('exit_code', 0):
        raise RuntimeError('Saved strict identity failure '+name)
    if (out/'metrics.json').exists():
        m=json.loads((out/'metrics.json').read_text())
        print(name, 'saved', m['exit_code'], flush=True)
        if m['exit_code']: return None
    else:
        print(name,'START',flush=True)
        rc=subprocess.run([str(ROOT/'bench/run_bwa.sh'),str(binary),ds,str(t),C[t],str(out),*(['-K','100000000'] if fixed else [])],env={**os.environ,**(env or {})},stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        (out/'harness.log').write_text(rc.stdout+rc.stderr)
        if rc.returncode:
            if (out/'identity.json').exists() and json.loads((out/'identity.json').read_text()).get('exit_code', 0):
                raise RuntimeError('Strict identity failed '+name)
            print(name,'SKIPPED/FAILED',rc.stderr,flush=True)
            return None
        m=json.loads((out/'metrics.json').read_text())
        print(name,'DONE',m['wall_seconds'],m['max_rss_gib'],flush=True)
    sam=out/'out.sam'
    if golden:
        golden=ROOT/'bench/golden'/golden
        golden.parent.mkdir(parents=True,exist_ok=True)
        if sam.exists():
            if golden.exists(): raise RuntimeError('Golden already exists '+str(golden))
            sam.rename(golden)
        m['sam_output']=str(golden)
        (out/'metrics.json').write_text(json.dumps(m,indent=2)+'\n')
    elif sam.exists():
        if not check:
            check=ROOT/'bench/golden'/(f'K1e8/{ds}.sam' if fixed else f'defK/{ds}.t{t}.sam')
        compare(check,sam,name+'-identity')
        sam.unlink()
    return m

def main():
    run('gold-K-S-t1','S',1,golden='K1e8/S.t1.sam')
    run('gold-K-S-t8','S',8,golden='K1e8/S.sam')
    compare(ROOT/'bench/golden/K1e8/S.t1.sam',ROOT/'bench/golden/K1e8/S.sam','S-fixed-thread-invariance')
    run('gold-K-M-t8','M',8,golden='K1e8/M.sam')
    run('gold-K-L-t8','L',8,golden='K1e8/L.sam')
    for ds in ('M','L'):
        for t in (8,16,32): run(f'gold-def-{ds}-t{t}',ds,t,False,golden=f'defK/{ds}.t{t}.sam')
        for a,b in ((8,16),(8,32),(16,32)):
            diagnose(ROOT/f'bench/golden/defK/{ds}.t{a}.sam',ROOT/f'bench/golden/defK/{ds}.t{b}.sam',f'{ds}-default-t{a}-t{b}')
    for rep in range(1,4):
        for t in (8,16,32): run(f'baseline-L-t{t}-r{rep}','L',t)
    for t in (1,4): run(f'scaling-M-t{t}','M',t)
    run('scaling-L-t18','L',18)
    run('avx2-L-t16','L',16,binary=ROOT/'build/stock/bwa-mem2.avx2')
    for t in (8,16,32): run(f'rss-default-L-t{t}','L',t,False)
    (BASE/'thp.txt').write_text(Path('/sys/kernel/mm/transparent_hugepage/enabled').read_text())
    run('whatif-thp','L',16,env={'GLIBC_TUNABLES':'glibc.malloc.hugetlb=1'},check=ROOT/'bench/golden/K1e8/L.sam')
    ld=subprocess.run(['ldconfig','-p'],capture_output=True,text=True)
    (BASE/'ldconfig.txt').write_text(ld.stdout+ld.stderr)
    for allocator in ('jemalloc','tcmalloc','mimalloc'):
        libs=[l.split('=>')[-1].strip() for l in ld.stdout.splitlines() if 'lib'+allocator+'.so' in l]
        if libs: run('whatif-'+allocator,'L',16,env={'LD_PRELOAD':libs[0]},check=ROOT/'bench/golden/K1e8/L.sam')
        else: (BASE/('skip-'+allocator+'.txt')).write_text('Not installed according to ldconfig -p.\n')
    run('whatif-null','L',16,env={'BWAOPT_SINK_NULL':'1'})
    try:
        with heavy_lock():
            check_memory(); disk_check(8*GIB)
            for i in (1,2):
                p=ROOT/f'tmp/L_R{i}.fq'
                with gzip.open(ROOT/f'data/L_R{i}.fq.gz','rb') as src,p.open('wb') as dst:
                    import shutil
                    shutil.copyfileobj(src,dst,8*1024*1024)
        run('whatif-uncompressed','L',16,env={'BWAOPT_UNCOMPRESSED':'1'})
    finally:
        for i in (1,2): (ROOT/f'tmp/L_R{i}.fq').unlink(missing_ok=True)
    (BASE/'measurements-complete.txt').write_text('Completed measurement queue; inspect individual exit codes.\n')

if __name__=='__main__': main()
