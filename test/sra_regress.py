#!/usr/bin/env python3
"""Build local VDB fixtures and test SRA and streaming input."""
import os
from pathlib import Path
import random
import resource
import subprocess
import sys
import tempfile
import time


BIN, DECODER, FIXTURE, CLOSE_SHIM = [Path(arg).resolve() for arg in sys.argv[1:]]
LAUNCHER = Path(__file__).resolve().parents[1] / 'tools/nubwa'


def run(*args, **kwargs):
    kwargs.setdefault('capture_output', True)
    kwargs.setdefault('timeout', 30)
    result = subprocess.run(args, **kwargs)
    return result


def success(*args, **kwargs):
    result = run(*args, **kwargs)
    assert result.returncode == 0, (args, result.stderr)
    return result.stdout


def without_pg(sam):
    return [line for line in sam.splitlines() if not line.startswith(b'@PG\t')]


def launcher_failures(work, input_file, scratch, env):
    fake_bin = work / 'fake-bin'
    fake_bin.mkdir()
    fake_dump = fake_bin / 'fasterq-dump'
    fake_dump.write_text("""#!/usr/bin/env bash
case $NUBWA_TEST_DUMP in
    bad-header) printf 'read/1\nAC\n+\nII\n' ;;
    bad-plus) printf '@read/1\nAC\n!\nII\n' ;;
    bad-quality) printf '@read/1\nAC\n+\nI\n' ;;
    upstream) touch "${!#}/chunk"; exit 38 ;;
    signal) touch "${!#}/chunk"; exec sleep 30 ;;
esac
""")
    fake_dump.chmod(0o755)
    fake_align = fake_bin / 'aligner'
    fake_align.write_text('#!/usr/bin/env bash\ncat\n')
    fake_align.chmod(0o755)
    env = dict(env, NUBWA_BIN=str(fake_align), PATH=f'{fake_bin}:{env["PATH"]}')
    command = [LAUNCHER, 'mem-sra', input_file, scratch, 'index']
    for failure in ('bad-header', 'bad-plus', 'bad-quality', 'upstream'):
        result = run(*command, env=dict(env, NUBWA_TEST_DUMP=failure))
        assert result.returncode != 0, failure
        assert not list(scratch.iterdir()), failure

    with subprocess.Popen(command, env=dict(env, NUBWA_TEST_DUMP='signal'),
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE) as process:
        try:
            deadline = time.monotonic() + 5
            while not list(scratch.glob('*/chunk')):
                assert time.monotonic() < deadline and process.poll() is None
                time.sleep(.02)
            process.terminate()
            process.communicate(timeout=3)
            assert process.returncode == 143, process.returncode
        finally:
            if process.poll() is None:
                process.kill()
    assert not list(scratch.iterdir())


def checks(work):
    rng = random.Random(79)
    bases = ''.join(rng.choices('ACGT', k=1000))
    ref = work / 'ref.fa'
    ref.write_text(f'>reference\n{bases}\n')
    success(BIN, 'index', ref)
    scratch = work / 'scratch'
    scratch.mkdir()
    launcher_env = dict(os.environ, NUBWA_BIN=str(BIN))

    def fixture(accession, mode):
        table = work / f'{mode}-table'
        path = work / f'{accession}.sra'
        success(FIXTURE, table, mode)
        success('kar', '-c', path, '-d', table)
        return path

    mixed = fixture('ERR123456.2', 'mixed')
    success('fasterq-dump', mixed, '--split-3', '-e', '2', '-O', work, '-t', scratch)
    mates = [work / f'ERR123456_{n}.fastq' for n in (1, 2)]
    orphan = work / 'ERR123456.fastq'
    result = success(DECODER, '3', mixed, *mates, orphan)
    assert result == b'pairs=32768 orphans=1 bases=2687017\n', result

    for chunk in ('1343488', '1343489'):
        opts = ('-C', '-t', '3', '-K', chunk, ref)
        direct = success(BIN, 'mem', *opts, mixed)
        fastq = success(BIN, 'mem', *opts, *mates)
        assert without_pg(direct) == without_pg(fastq), chunk

    tiny = fixture('ERR123457', 'tiny')
    launcher_failures(work, tiny, scratch, launcher_env)
    for source in (tiny, mixed):
        direct_error = run(BIN, 'mem', '-t', '1', '-o', '/dev/full', ref, source)
        stream_error = run(LAUNCHER, 'mem-sra', source, scratch, '-t', '1', '-o',
                           '/dev/full', ref, env=launcher_env)
        for error in (direct_error, stream_error):
            assert error.returncode != 0 and b'SAM output' in error.stderr, error.stderr
        assert not list(scratch.iterdir())

    output = work / 'close.sam'
    env = dict(os.environ, LD_PRELOAD=str(CLOSE_SHIM), NUBWA_TEST_FAIL_CLOSE=str(output))
    delayed_error = run(BIN, 'mem', '-t', '1', '-o', output, ref, tiny, env=env)
    assert delayed_error.returncode != 0 and b'SAM output' in delayed_error.stderr
    assert without_pg(output.read_bytes())[-1].startswith(b'ERR123457.1\t')

    long_reads = fixture('ERR123458', 'long')

    def memory_limit():
        limit = 256 << 20
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

    result = success(DECODER, '3', long_reads, preexec_fn=memory_limit,
                     env=dict(os.environ, MALLOC_ARENA_MAX='2'))
    assert result == b'pairs=32769 orphans=0 bases=655380000\n', result

    corrupt = fixture('ERR123459', 'corrupt')
    late_error = run(BIN, 'mem', '-t', '1', '-K', '82000', ref, corrupt)
    assert late_error.returncode != 0 and b'mismatched READ and QUALITY' in late_error.stderr
    assert b'\nERR123459.1\t' in late_error.stdout

    sam = work / 'csra.sam'
    sam.write_text('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:reference\tLN:1000\n'
                   f'pair\t73\treference\t1\t60\t50M\t*\t0\t0\t{bases[:50]}\t{"I" * 50}\n'
                   f'pair\t133\t*\t0\t0\t*\treference\t1\t0\t{bases[100:150]}\t{"J" * 50}\n')
    bam = work / 'csra.bam'
    db = work / 'csra-db'
    csra = work / 'SRR123456.sra'
    success('samtools', 'view', '-b', '-o', bam, sam)
    success('bam-load', '-o', db, '-r', ref, '-t', scratch, '--no-verify', bam)
    success('kar', '-c', csra, '-d', db)
    technical_csra = work / 'SRR123457.sra'
    success(FIXTURE, db, 'technical-mate')
    success('kar', '-c', technical_csra, '-d', db)
    for source in (csra, technical_csra):
        reject = run(BIN, 'mem', '-t', '1', ref, source)
        assert reject.returncode != 0 and b'direct cSRA input is unsupported' in reject.stderr
        assert not reject.stdout


with tempfile.TemporaryDirectory(prefix='sra-regress-') as directory:
    checks(Path(directory).resolve())
