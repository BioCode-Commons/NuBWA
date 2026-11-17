import json,sys,subprocess
sys.path.insert(0,'/home/wxedward/bwa-opt/bench')
from p1_run import run,BASE,ROOT
for rep in range(1,4):
    for t in (8,16,32):
        name=f'final-L-t{t}-r{rep}'
        check=BASE/name/'identity.json'
        if check.exists():
            if json.loads(check.read_text())['identical']!='yes':raise RuntimeError('Saved identity failed: '+name)
            print('SAVED PASS',name,flush=True)
            continue
        run(name,BASE/'b4-adaptive.avx512bw',t,True)
run('final-default-L-t16',BASE/'b4-adaptive.avx512bw',16,False)
print('REQUESTED P1 FINAL MATRIX COMPLETE',flush=True)
