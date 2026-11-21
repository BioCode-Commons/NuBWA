#!/usr/bin/python3
"""Identical lightweight process monitor for every benchmark arm."""
import hashlib,json,os,resource,subprocess,sys,time
from pathlib import Path
from datetime import datetime,timezone
runner=Path(sys.argv[0]).resolve()
meta=json.loads(runner.with_name(runner.name+'.source.json').read_text())
actual=Path(meta['actual_binary']);out=runner.parent
argv=[meta.get('argv0',str(actual)),*sys.argv[1:]]
heavy_fd=int(os.environ['BWAOPT_HEAVY_FD'])
lock_stat=Path(meta['heavy_lock_path']).stat();fd_stat=os.fstat(heavy_fd)
if (fd_stat.st_dev,fd_stat.st_ino)!=(lock_stat.st_dev,lock_stat.st_ino):
    raise RuntimeError('Inherited heavy-lock descriptor does not identify the lock file')
fd_info=Path(f'/proc/self/fdinfo/{heavy_fd}').read_text()
if not any(line.startswith('lock:') and line.split()[2:5]==['FLOCK','ADVISORY','WRITE']
           for line in fd_info.splitlines()):
    raise RuntimeError('Inherited descriptor does not hold an exclusive flock')
child_env = None
if (cpu_sampler := meta.get('cpu_sampler')) is not None:
    sampler = Path(cpu_sampler['library'])
    if hashlib.sha256(sampler.read_bytes()).hexdigest() != cpu_sampler['sha256']:
        raise RuntimeError(f'CPU sampler SHA-256 mismatch for {sampler}')
    child_env = os.environ.copy()
    child_env.update(LD_PRELOAD=str(sampler), BWA_CPU_SAMPLE_MODE='armed',
                     BWA_CPU_SAMPLE_HZ=str(cpu_sampler['hz']),
                     BWA_CPU_SAMPLE_PATH=str(out / 'cpu-samples.raw'))
# Child inherits the exact CPU affinity chosen by the harness. Monitor retains it,
# applying identical sampling overhead to baseline, candidate and stock arms.
fields=('VmPeak','VmSize','VmRSS','VmHWM','VmData','Threads')
with actual.open('rb') as executable:
    if hashlib.file_digest(executable, 'sha256').hexdigest() != meta['actual_binary_sha256']:
        raise RuntimeError(f'Binary SHA-256 mismatch: {actual}')
    start=time.monotonic();samples=0;maximum={};last=None
    fd=executable.fileno()
    with (out/'memory.jsonl').open('x') as log:
        p=subprocess.Popen(argv,executable=f'/proc/self/fd/{fd}',pass_fds=(heavy_fd,fd),env=child_env)
        try:
            while p.poll() is None:
                try:
                    status=Path(f'/proc/{p.pid}/status').read_text()
                    values={}
                    for line in status.splitlines():
                        key,_,value=line.partition(':')
                        if key in fields:
                            number=int(value.split()[0]);values[key]=number if key=='Threads' else number*1024
                except (OSError,ValueError):
                    pass
                else:
                    sample=dict(elapsed_seconds=time.monotonic()-start,pid=p.pid,**values)
                    log.write(json.dumps(sample)+'\n');samples+=1;last=sample
                    for key,value in values.items():maximum[key]=max(maximum.get(key,0),value)
                time.sleep(meta.get('monitor_interval_seconds',.05))
        except BaseException:
            if p.poll() is None:
                p.kill()
            p.wait()
            raise
rc=p.wait();cap=40*1024**3
summary=dict(actual_binary=str(actual),actual_binary_md5=meta['actual_binary_md5'],actual_binary_sha256=meta['actual_binary_sha256'],actual_source=meta['actual_source'],exit_code=rc,signal=-rc if rc<0 else None,samples=samples,interval_seconds=meta.get('monitor_interval_seconds',.05),elapsed_seconds=time.monotonic()-start,maximum_bytes={k:v for k,v in maximum.items() if k!='Threads'},maximum_threads=maximum.get('Threads'),address_space_cap_bytes=cap,min_sampled_vas_headroom_bytes=cap-maximum.get('VmPeak',0),last_sample=last,finished_utc=datetime.now(timezone.utc).isoformat(),method='Sample /proc child status; VmPeak and VmHWM are kernel high-water values as observed. Last-instant peaks may be missed.')
summary.update(argv=argv, argv0=argv[0], launch_affinity=sorted(os.sched_getaffinity(0)),
               launch_rlimit_as=resource.getrlimit(resource.RLIMIT_AS),
               launch_rlimit_fsize=resource.getrlimit(resource.RLIMIT_FSIZE),
               launch_rlimit_core=resource.getrlimit(resource.RLIMIT_CORE))
(out/'memory-summary.json').write_text(json.dumps(summary,indent=2)+'\n')
sys.exit(rc if rc>=0 else 128-rc)
