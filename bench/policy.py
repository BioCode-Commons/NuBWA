"""Shared resource rules. Import before starting any work."""
import contextlib
import fcntl
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess

ROOT = Path('/home/wxedward/bwa-opt')
CPUS = '46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-163'
GIB = 1024**3

def cpu_set(spec):
    result = set()
    for part in spec.split(','):
        if not re.fullmatch(r'\d+(?:-\d+)?', part):
            raise ValueError('Invalid CPU list')
        ab = [int(x) for x in part.split('-')]
        if len(ab) == 2 and ab[0] > ab[1]:
            raise ValueError('Reversed CPU range')
        result.update(range(ab[0], ab[-1] + 1))
    return result

ALLOWED = cpu_set(CPUS)
os.sched_setaffinity(0, ALLOWED)
os.environ['TMPDIR'] = str(ROOT / 'tmp')
os.environ['TMP'] = os.environ['TMPDIR']
os.environ['TEMP'] = os.environ['TMPDIR']
os.environ['LC_ALL'] = 'C'
os.environ['GIT_OPTIONAL_LOCKS'] = '0'

def inside(path):
    p = Path(path).expanduser().resolve()
    if not p.is_relative_to(ROOT):
        raise ValueError(f'Path must stay under {ROOT}: {p}')
    if p.is_relative_to(ROOT / 'upstream') or p.is_relative_to(ROOT / 'ref'):
        raise ValueError(f'Reference/source tree is read-only: {p}')
    return p

def mem_available():
    for line in Path('/proc/meminfo').read_text().splitlines():
        if line.startswith('MemAvailable:'):
            return int(line.split()[1]) * 1024
    raise RuntimeError('MemAvailable is unavailable')

def cap():
    value = os.environ.get('MEMCAP', '40G')
    m = re.fullmatch(r'([0-9]+)([KMG]?)', value, re.I)
    if not m:
        raise ValueError('MEMCAP must be a positive byte count or integer K/M/G value')
    size = int(m[1]) * 1024 ** ('KMG'.find(m[2].upper()) + 1 if m[2] else 0)
    if not 0 < size <= 40 * GIB:
        raise ValueError('MEMCAP must be positive and <=40 GiB')
    return value

def check_memory():
    available = mem_available()
    if available < 30 * GIB:
        raise RuntimeError(f'Refusing heavy run: MemAvailable={available/GIB:.2f} GiB <30 GiB')
    return available

def usage_bytes():
    return sum(p.stat().st_size for d, _, fs in os.walk(ROOT)
               for p in (Path(d) / f for f in fs) if not p.is_symlink())

def disk_check(reserve=0):
    used = usage_bytes()
    if used + reserve >= 150 * GIB:
        raise RuntimeError('Workspace would reach the 150 GiB usage limit')
    free = os.statvfs(ROOT).f_bavail * os.statvfs(ROOT).f_frsize
    if free < reserve:
        raise RuntimeError('Insufficient free disk space')
    return used

_HEAVY_FD = None

def inherited_heavy_fd():
    value = os.environ.get('BWAOPT_HEAVY_FD')
    if value is None:
        return None
    try:
        fd = int(value)
        st = os.fstat(fd)
        lock = (ROOT/'tmp/heavy.lock').stat()
        if (st.st_dev, st.st_ino) == (lock.st_dev, lock.st_ino):
            return fd
    except (ValueError, OSError):
        pass
    return None


@contextlib.contextmanager
def heavy_lock():
    global _HEAVY_FD
    if _HEAVY_FD is not None:
        raise RuntimeError("Nested heavy_lock is not supported")
    inherited = inherited_heavy_fd()
    if inherited is not None:
        _HEAVY_FD = inherited
        try:
            yield
        finally:
            _HEAVY_FD = None
        return
    (ROOT / 'tmp').mkdir(exist_ok=True)
    with (ROOT / 'tmp/heavy.lock').open('a') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        _HEAVY_FD = f.fileno()
        try:
            yield
        finally:
            # Close our copy only: descendants may still hold this flock.
            _HEAVY_FD = None

_SCOPE_OK = None
def _scope_ok():
    global _SCOPE_OK
    if _SCOPE_OK is None:
        _SCOPE_OK = subprocess.run(['systemd-run', '--user', '--scope', '-q', '-p', 'MemoryMax=1G', '--', '/usr/bin/true'],
                                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0
    return _SCOPE_OK

def _cap_bytes():
    value = cap()
    m = re.fullmatch(r'([0-9]+)([KMG]?)', value, re.I)
    return int(m[1]) * 1024 ** ('KMG'.find(m[2].upper()) + 1 if m[2] else 0)

def scope_command(command, cpus=CPUS):
    chosen = cpu_set(cpus)
    if not chosen or not chosen <= ALLOWED:
        raise ValueError('CPU list contains CPUs outside the permitted list')
    if os.environ.get('BWAOPT_CAP') == 'rlimit' or shutil.which('systemd-run') is None or not _scope_ok():
        # Sandbox fallback: per-process address-space cap (RLIMIT_AS) instead of a cgroup.
        return ['prlimit', f'--as={_cap_bytes()}', '--', 'taskset', '-c', cpus, *map(str, command)]
    return ['systemd-run', '--user', '--scope', '-q', '-p', f'MemoryMax={cap()}',
            '--', 'taskset', '-c', cpus, *map(str, command)]

def scope_probe(log):
    check_memory()
    # Verify RLIMIT_AS itself, including an automatically selected fallback.
    command = scope_command(['/usr/bin/true'])
    if command[0] == 'prlimit':
        command = scope_command(['python3', '-c',
             'import resource; assert resource.getrlimit(resource.RLIMIT_AS)[0] == '
             + str(_cap_bytes())])
    with inside(log).open('w') as f:
        f.write(' '.join(command) + '\n')
        f.flush()
        p = subprocess.run(command, stdout=f, stderr=f)
    if p.returncode:
        raise RuntimeError(f'Required resource cap failed verification; see {log}')


def _locked_kwargs(kwargs):
    if _HEAVY_FD is None:
        raise RuntimeError('Capped workloads require heavy_lock')
    env = dict(kwargs.pop('env', os.environ))
    env['BWAOPT_HEAVY_FD'] = str(_HEAVY_FD)
    passed = tuple(kwargs.pop('pass_fds', ()))
    return dict(kwargs, env=env, pass_fds=tuple(set(passed + (_HEAVY_FD,))))


def run_capped(command, cpus=CPUS, **kwargs):
    """Keep the lock through exec, orphaning, and nested capped workloads."""
    return subprocess.run(scope_command(command, cpus), **_locked_kwargs(kwargs))


def popen_capped(command, cpus=CPUS, **kwargs):
    """Popen counterpart for streaming input to a locked heavy child."""
    return subprocess.Popen(scope_command(command, cpus), **_locked_kwargs(kwargs))


def strict_compare(a, b):
    """Run the lead's gate unchanged; reap its residual FIFO drainers on exit.

    Those background readers can otherwise keep capture pipes and the inherited
    lock open after the gate has returned its final status. A private process
    group confines cleanup to this invocation, after cmp and filters finish.
    """
    if _HEAVY_FD is None:
        with heavy_lock():
            check_memory()
            return strict_compare(a, b)
    check_memory()
    p = subprocess.Popen(scope_command([str(ROOT/'bench/cmp_strict.sh'), str(a), str(b)]),
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                         start_new_session=True,
                         pass_fds=(() if _HEAVY_FD is None else (_HEAVY_FD,)))
    try:
        p.wait()
    finally:
        try:
            os.killpg(p.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    stdout, stderr = p.communicate()
    return subprocess.CompletedProcess(p.args, p.returncode, stdout, stderr)


def strict_gate(a, b, log):
    """Mandatory identity; preserve candidate b on differences and gate errors."""
    import json
    if _HEAVY_FD is None:
        with heavy_lock():
            check_memory()
            return strict_gate(a, b, log)
    check_memory()
    a, b, log = inside(a), inside(b), inside(log)
    p = strict_compare(a, b)
    result = dict(identical='yes' if p.returncode == 0 else 'no',
                  method='cmp_strict.sh (ordered bytes; only @PG removed)',
                  exit_code=p.returncode, stdout=p.stdout, stderr=p.stderr,
                  number_differing_records=0 if p.returncode == 0 else None)
    # Preserve the report schema; exact bytes imply zero diagnostic differences.
    for key in ('differing_reads','primary_position_reads','mapq_reads','cigar_reads',
                'flags_reads','tags_only_reads','missing_or_extra_reads','other_alignment_fields_reads'):
        result[key] = 0 if p.returncode == 0 else None
    result['differing_tag_counts'] = {} if p.returncode == 0 else None
    if p.returncode:
        if b.exists() and not b.is_relative_to(ROOT/'bench/golden'):
            failed = ROOT/'bench/results/failed'
            failed.mkdir(parents=True, exist_ok=True)
            dest = failed/(b.parent.name+'-'+b.name)
            n = 1
            while dest.exists():
                dest = failed/(b.parent.name+f'-{n}-'+b.name)
                n += 1
            b.rename(dest)
            result['preserved_sam'] = str(dest)
        log.write_text(json.dumps(result, indent=2)+'\n')
        raise RuntimeError(f'Strict identity failed; see {log}')
    log.write_text(json.dumps(result, indent=2)+'\n')
    return result
