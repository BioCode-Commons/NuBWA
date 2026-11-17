"""Small, bounded validation; never invokes an aligner or a BAM scan."""
import json
import fcntl
import time
import sys
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch
import policy
from policy import ROOT, GIB
from run_bwa import elapsed

HEADER = '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n'
ROW = ['q1','99','chr1','10','60','4M','=','20','14','ACGT','IIII','NM:i:0','AS:i:4']

def row(**changes):
    cols = ROW.copy()
    for k,v in changes.items():
        cols[int(k)] = str(v)
    return '\t'.join(cols)+'\n'

class CompareTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=ROOT/'tmp', prefix='test-')
        self.path = Path(self.temp.name)
    def tearDown(self):
        self.temp.cleanup()
    def compare(self,a,b,ha=HEADER,hb=HEADER):
        if policy._HEAVY_FD is None:
            with policy.heavy_lock():
                policy.check_memory()
                return self.compare(a,b,ha,hb)
        (self.path/'a.sam').write_text(ha+a)
        (self.path/'b.sam').write_text(hb+b)
        p = policy.run_capped([str(ROOT/'bench/cmp_sam.sh'),str(self.path/'a.sam'),str(self.path/'b.sam')],capture_output=True,text=True)
        self.assertIn(p.returncode,(0,1),p.stderr)
        result = json.loads(p.stdout)
        self.assertEqual(p.returncode,0 if result['identical']=='yes' else 1)
        return result
    def test_identical_and_PG_ignored(self):
        r=self.compare(row(),row(),ha=HEADER+'@PG\tID:a\n',hb=HEADER+'@PG\tID:b\n')
        self.assertEqual(r['identical'],'yes')
        self.assertEqual(r['number_differing_records'],0)
        self.assertTrue(r['method'].startswith('streaming'))
    def test_strict_PG_and_failure_preservation(self):
        a, b = self.path/'a.sam', self.path/'b.sam'
        a.write_text(HEADER+'@PG\tID:a\n'+row())
        b.write_text(HEADER+'@PG\tID:b\n'+row())
        result=policy.strict_gate(a,b,self.path/'pass.json')
        self.assertEqual(result['number_differing_records'],0)
        self.assertEqual(result['differing_reads'],0)
        self.assertEqual(result['differing_tag_counts'],{})
        b.write_text(HEADER+row(**{'4':'20'}))
        with self.assertRaises(RuntimeError):
            policy.strict_gate(a,b,self.path/'fail.json')
        evidence=json.loads((self.path/'fail.json').read_text())
        preserved=Path(evidence['preserved_sam'])
        self.assertFalse(b.exists())
        self.assertTrue(preserved.exists())
        preserved.unlink()

    def test_strict_filter_failure_is_error(self):
        a, b = self.path/'a.sam', self.path/'b.sam'
        a.write_text(HEADER+row()); b.write_text(HEADER+row())
        fake = self.path/'grep'
        fake.write_text('#!/bin/sh\nexit 2\n')
        fake.chmod(0o755)
        with patch.dict(os.environ, {'PATH':str(self.path)+os.pathsep+os.environ['PATH']}):
            result=policy.strict_compare(a,b)
        self.assertEqual(result.returncode,2)
        self.assertIn('filter failed',result.stdout)

    def test_classification(self):
        for column,category,value in [(3,'primary_position_reads',11),(4,'mapq_reads',20),(5,'cigar_reads','2M1I1M'),(1,'flags_reads',97)]:
            with self.subTest(column=column):
                r=self.compare(row(),row(**{str(column):value}))
                self.assertEqual(r['identical'],'no')
                self.assertEqual(r['number_differing_records'],1)
                self.assertEqual(r[category],1)
                self.assertEqual(r['tags_only_reads'],0)
    def test_tags_only(self):
        r=self.compare(row(),row(**{'11':'NM:i:1','12':'AS:i:3'}))
        self.assertEqual(r['tags_only_reads'],1)
        self.assertEqual(r['differing_tag_counts'],{'AS':1,'NM':1})
    def test_reordered_records(self):
        a,b=row(),row(**{'0':'q2'})
        r=self.compare(a+b,b+a)
        # Diagnostics may sort, but the acceptance gate must reject reordering.
        gate = policy.strict_compare(self.path/'a.sam', self.path/'b.sam')
        self.assertEqual(gate.returncode,1)
    def test_missing_extra_reads(self):
        r=self.compare(row()+row(**{'0':'q2'}),row())
        self.assertEqual(r['number_differing_records'],1)
        self.assertEqual(r['missing_or_extra_reads'],1)
    def test_pair_counts(self):
        a=row()+row(**{'1':'147'})
        b=row(**{'11':'NM:i:1'})+row(**{'1':'147','4':'20'})
        r=self.compare(a,b)
        self.assertEqual(r['differing_reads'],2)
        self.assertEqual(r['tags_only_reads'],1)
        self.assertEqual(r['mapq_reads'],1)
    def test_secondary_position_is_not_primary(self):
        r=self.compare(row(**{'1':'355'}),row(**{'1':'355','3':'11'}))
        self.assertEqual(r['primary_position_reads'],0)
        self.assertEqual(r['number_differing_records'],1)
    def test_primary_supplementary_field_swap(self):
        a=row()+row(**{'1':'2147','4':'20','5':'2M2S','11':'NM:i:1'})
        b=row(**{'4':'20','5':'2M2S','11':'NM:i:1'})+row(**{'1':'2147'})
        r=self.compare(a,b)
        self.assertEqual(r['mapq_reads'],1)
        self.assertEqual(r['cigar_reads'],1)
        self.assertEqual(r['differing_tag_counts']['NM'],1)
    def test_non_PG_header_difference(self):
        r=self.compare(row(),row(),hb=HEADER.replace('LN:1000','LN:2000'))
        self.assertEqual(r['identical'],'no')
        self.assertEqual(r['number_differing_records'],0)
    def test_empty(self):
        self.assertEqual(self.compare('','')['identical'],'yes')
    def test_missing_file_is_error(self):
        p=subprocess.run([str(ROOT/'bench/cmp_sam.sh'),str(self.path/'missing'),str(self.path/'absent')],capture_output=True)
        self.assertEqual(p.returncode,2)

class PolicyTests(unittest.TestCase):
    def test_cpuset_cardinality(self):
        p=subprocess.check_output(['bash','-c','source /home/wxedward/bwa-opt/bench/cpuset.sh; printf "%s\n" "$CPUS8" "$CPUS16" "$CPUS18P" "$CPUS32" "$CPUS36"'],text=True)
        for spec,n in zip(p.splitlines(),[8,16,18,32,36]):
            self.assertEqual(len(policy.cpu_set(spec)),n)
            self.assertLessEqual(policy.cpu_set(spec),policy.ALLOWED)
    def test_invalid_cpus(self):
        for cpus in ('0','46,164','48-46','46;false'):
            with self.subTest(cpus=cpus), self.assertRaises(ValueError):
                policy.scope_command(['/usr/bin/true'],cpus)
    def test_caps(self):
        for value in ('41G','0','infinity','-1','400000000000','40G;false'):
            with self.subTest(value=value), patch.dict(os.environ,{'MEMCAP':value}), self.assertRaises(ValueError):
                policy.cap()
        with patch.dict(os.environ,{'MEMCAP':'39G'}):
            self.assertEqual(policy.cap(),'39G')
    def test_low_memory_refusal(self):
        with patch.object(policy,'mem_available',return_value=30*GIB-1), self.assertRaises(RuntimeError):
            policy.check_memory()
    def test_workspace_boundary(self):
        for path in ('/tmp/out','/home/wxedward/eh-bench/out',str(ROOT/'ref/GRCh38_no_alt.fa'),str(ROOT/'upstream/a')):
            with self.subTest(path=path), self.assertRaises(ValueError):
                policy.inside(path)
    def test_elapsed(self):
        self.assertEqual(elapsed('1:02:03.45'),3723.45)
        self.assertEqual(elapsed('2:03.50'),123.5)
    def test_rlimit_probe(self):
        with tempfile.TemporaryDirectory(dir=ROOT/'tmp') as d:
            with patch.dict(os.environ, {'BWAOPT_CAP':'rlimit'}), patch.object(policy, '_scope_ok', side_effect=AssertionError('must not probe systemd')):
                policy.scope_probe(Path(d)/'probe.log')
                self.assertIn('prlimit', (Path(d)/'probe.log').read_text())
    def test_lock_survives_launcher_kill(self):
        for kind in ('direct', 'nested-sort', 'idxstats'):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory(dir=ROOT/'tmp') as d:
                path=Path(d)
                for sub in ('tmp', 'logs', 'data', 'bin'):
                    (path/sub).mkdir()
                marker, middle = path/'started', path/'middle'
                sleeper = ("from pathlib import Path; import time; "
                           f"Path({str(marker)!r}).touch(); time.sleep(3)")
                for tool in ('sort', 'samtools'):
                    fake=path/'bin'/tool
                    fake.write_text(f"#!{sys.executable}\n" + sleeper + "\n")
                    fake.chmod(0o755)
                (path/'input').write_text('q1\t0\n')
                preamble = ("import sys, os; sys.path.insert(0, '/home/wxedward/bwa-opt/bench'); "
                            "import policy; from pathlib import Path; "
                            f"policy.ROOT=Path({d!r}); "
                            f"os.environ['PATH']={str(path/'bin')!r}+os.pathsep+os.environ['PATH']; ")
                if kind == 'direct':
                    workload = f"[sys.executable, '-c', {sleeper!r}]"
                elif kind == 'idxstats':
                    # Exercise the exact read-preparation call without scanning a BAM.
                    workload = None
                else:
                    nested = (preamble + "import cmp_sam; "
                              f"Path({str(middle)!r}).write_text(str(os.getpid()))\n"
                              "with policy.heavy_lock(): "
                              f"cmp_sam.sorted_copy(Path({str(path/'input')!r}), Path({str(path/'output')!r}), Path({d!r}))")
                    workload = f"[sys.executable, '-c', {nested!r}]"
                if workload is None:
                    code = (preamble + "import prepare_reads; prepare_reads.ROOT=policy.ROOT\n"
                            f"with policy.heavy_lock(): prepare_reads.write_idxstats(Path({str(path/'data')!r}))")
                else:
                    code = preamble + f"\nwith policy.heavy_lock(): policy.run_capped({workload}, '158-161')"
                launcher=subprocess.Popen([sys.executable,'-c',code])
                try:
                    deadline=time.monotonic()+10
                    while not marker.exists() and time.monotonic()<deadline:
                        time.sleep(.02)
                    self.assertTrue(marker.exists())
                    launcher.kill(); launcher.wait()
                    if kind == 'nested-sort':
                        # Leave only sort alive: both Python ancestors are gone.
                        os.kill(int(middle.read_text()), 9)
                    with (path/'tmp/heavy.lock').open('a') as lock:
                        with self.assertRaises(BlockingIOError):
                            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                        deadline=time.monotonic()+10
                        while True:
                            try:
                                fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
                                break
                            except BlockingIOError:
                                if time.monotonic()>deadline:
                                    self.fail('Orphan workload did not release lock on exit')
                                time.sleep(.05)
                finally:
                    if launcher.poll() is None:
                        launcher.kill(); launcher.wait()

    def test_scope_command(self):
        with patch.dict(os.environ,{'MEMCAP':'40G','BWAOPT_CAP':'rlimit'}):
            cmd=policy.scope_command(['/usr/bin/true'],'46')
        self.assertEqual(cmd[:3],['prlimit','--as=42949672960','--'])
        self.assertEqual(cmd[-4:],['taskset','-c','46','/usr/bin/true'])

if __name__=='__main__':
    unittest.main(verbosity=2)
