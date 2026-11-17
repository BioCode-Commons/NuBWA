import json
import sys
sys.path.insert(0,'/home/wxedward/bwa-opt/bench')
from policy import *
W=ROOT/'wt/p1-mech'
with heavy_lock():
    check_memory()
    scope_probe(ROOT/'bench/results/p1/reuse-test-preflight.log')
    selected=json.loads((ROOT/'bench/results/p1/selection.json').read_text())
    flags='-g -O3 -fpermissive -mavx512bw -ffp-contract=off'
    if selected['arch']=='znver4':flags+=' -march=znver4'
    if selected['lto']:flags+=' -flto=auto'
    mk=ROOT/'tmp/p1-reuse-test.mk'
    mk.write_text('all:\n\t+g++-15 '+flags+' -Isrc test/p1/reuse.cpp libbwa.a -Lext/safestringlib -lsafestring -lpthread -lm -lz -o /home/wxedward/bwa-opt/tmp/p1-reuse-test\n')
    with (ROOT/'bench/results/p1/reuse-test.log').open('w') as f:
        p=subprocess.run(scope_command(['nice','-n','19','make','-j4','-f',str(mk)],'158-161'),cwd=W,stdout=f,stderr=subprocess.STDOUT)
        if p.returncode: raise RuntimeError('Reuse test compile failed')
        p=subprocess.run(scope_command([ROOT/'tmp/p1-reuse-test'],'158-161'),stdout=f,stderr=subprocess.STDOUT)
        if p.returncode: raise RuntimeError('Reuse test failed: '+str(p.returncode))
    print('PASS reused/fresh SW and scratch growth',flush=True)
