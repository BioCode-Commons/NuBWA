import sys
sys.path.insert(0,'/home/wxedward/bwa-opt/bench')
from policy import *
with heavy_lock():
    check_memory()
    scope_probe(ROOT/'bench/results/p1/index-test-preflight.log')
    mk=ROOT/'tmp/p1-index-test.mk'
    mk.write_text('all:\n\tg++-15 -O3 -mavx512bw -ffp-contract=off -Isrc test/p1/index_memory.cpp -lpthread -o /home/wxedward/bwa-opt/tmp/p1-index-test\n')
    with (ROOT/'bench/results/p1/index-test.log').open('w') as f:
        p=subprocess.run(scope_command(['nice','-n','19','make','-j4','-f',str(mk)],'158-161'),cwd=ROOT/'wt/p1-mech',stdout=f,stderr=subprocess.STDOUT)
        if p.returncode: raise RuntimeError('Index test compile failed')
        p=subprocess.run(scope_command([ROOT/'tmp/p1-index-test',ROOT/'tmp/p1-index-test.data'],'158-161'),stdout=f,stderr=subprocess.STDOUT)
        if p.returncode: raise RuntimeError('Index test failed')
    if 'limit 0.000 ms' not in (ROOT/'bench/results/p1/index-test.log').read_text():
        raise RuntimeError('Forced THP fallback was not exercised')
    print('PASS index helper boundaries and errors',flush=True)
