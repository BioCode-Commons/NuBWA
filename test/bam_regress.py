#!/usr/bin/env python3
"""Exercise native BAM validation and compare serialized records with samtools."""
import gzip
import io
import os
from pathlib import Path
import random
import resource
import select
import signal
import struct
import subprocess
import sys
import tempfile
import time

EOF_BLOCK = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')


def fastq(name, seq=b'ACGT', qual=b'IIII'):
    return b'@' + name + b'\n' + seq + b'\n+\n' + qual + b'\n'


def decoded(bam):
    stream = io.BytesIO(gzip.decompress(bam))
    assert stream.read(4) == b'BAM\x01'

    def integer():
        return struct.unpack('<I', stream.read(4))[0]

    header = [line for line in stream.read(integer()).splitlines() if not line.startswith(b'@PG\t')]
    dictionary = [(stream.read(integer()), integer()) for _ in range(integer())]
    return header, dictionary, stream.read()


def check(directory, binary):
    ref = directory / 'ref.fa'
    random.seed(18)
    reference = ''.join(random.choices('ACGT', k=4000))
    ref.write_text('>ref annotation\n' + reference + '\n')
    subprocess.run([binary, 'index', ref], check=True, capture_output=True)
    prefix = [binary, 'mem', '-t', '1']
    reads = directory / 'reads.fq'
    mate = directory / 'mate.fq'
    gz = directory / 'reads.fq.gz'
    header = directory / 'header.sam'
    good = fastq(b'good')

    def native(opts, paths, data=None, env=None):
        return subprocess.run([*prefix, '--bam=0', *opts, ref, *paths],
                              input=data, capture_output=True, timeout=10, env=env)

    def rejects(label, result, message=None):
        assert result.returncode != 0 and not result.stdout.endswith(EOF_BLOCK), label
        if message:
            assert message in result.stderr, (label, result.stderr)

    def malformed():
        broken = good + fastq(b'bad', qual=b'II')
        reads.write_bytes(broken)
        rejects('pipelined truncated FASTQ', native([], [reads]))
        rejects('legacy truncated FASTQ', native([], ['-'], broken))
        reads.write_bytes(good + b'@bad\nACGT\n')
        rejects('missing FASTQ separator', native([], [reads]))
        gz.write_bytes(gzip.compress(good)[:-4])
        rejects('pipelined gzip trailer', native([], [gz]))
        rejects('legacy gzip trailer', native([], ['-'], gz.read_bytes()))
        reads.write_bytes(good * 2)
        mate.write_bytes(good)
        for opts in ([], ['-1']):
            rejects('R2 shorter', native(opts, [reads, mate]))
            rejects('R1 shorter', native(opts, [mate, reads]))
        reads.write_bytes(good)
        rejects('long paired file after empty R1', native([], ['/dev/null', reads]))

    def blocked():
        log = directory / 'blocked.log'
        with log.open('wb') as stderr, subprocess.Popen(
            [*prefix, '--bam=0', '-C', '-K', '150000', ref, '-'],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=stderr
        ) as process:
            batch = fastq(b'good', b'N' * 150, b'I' * 150) * 1150
            try:
                process.stdin.write(batch)
                process.stdin.flush()
                assert select.select([process.stdout], [], [], 10)[0], 'stdout did not fill'
                process.stdin.write(fastq(b'bad ZZ:i:4294967296'))
                process.stdin.close()
                end = time.monotonic() + 10
                while time.monotonic() < end:
                    if b'invalid -C auxiliary field' in log.read_bytes():
                        assert process.wait(timeout=2) != 0
                        return
                    time.sleep(.02)
                raise AssertionError(log.read_text())
            finally:
                if process.poll() is None:
                    process.kill()

    def compare(opts):
        sam = subprocess.run([*prefix, *opts, ref, reads], check=True,
                             capture_output=True).stdout
        expected = subprocess.run(['samtools', 'view', '-u', '-'], input=sam,
                                  check=True, capture_output=True).stdout
        observed = native(opts, [reads])
        assert observed.returncode == 0, observed.stderr
        assert decoded(observed.stdout) == decoded(expected), opts

    def headers():
        reads.write_bytes(good)
        header.write_text('@SQ\tSN:ref\tLN:4000\n@SQ\tSN:ref\tLN:4001\n')
        rejects('duplicate references', native(['-H', header], [reads]), b'duplicate')
        header.write_text('@SQ\tSN:ref\tLN:2147483648\n')
        compare(['-H', header])
        header.write_text('@SQ\tSN:ref\tLN:4294967296\n')
        rejects('dictionary length overflow', native(['-H', header], [reads]))

    def fields():
        reads.write_bytes(fastq(b'bad', qual=b'III\x01'))
        rejects('quality below Phred+33 range', native([], [reads]))
        reads.write_bytes(fastq(b'bad ZZ:B:i, 1'))
        rejects('array with whitespace', native(['-C'], [reads]))
        reads.write_bytes(fastq(b'float ZZ:f:no') + fastq(b'integer ZZ:i: -42'))
        compare(['-C'])
        reads.write_bytes(fastq(b'good ZZ:Z:test\t', reference[:80].encode(), b'I' * 80))
        compare(['-C'])
        rejects('empty aux field before XR', native(['-C', '-V'], [reads]))

    def output_close():
        shim = os.environ.get('NUBWA_TEST_CLOSE_SHIM')
        if not shim:
            return
        reads.write_bytes(good)
        output = directory / 'output.bam'
        env = dict(os.environ, LD_PRELOAD=shim, NUBWA_TEST_FAIL_CLOSE=str(output))
        rejects('delayed output close failure', native(['-o', output], [reads], env=env),
                b'output close failed')

    def run_cleanup():
        scratch = directory / 'scratch'
        scratch.mkdir()
        output = directory / 'run.bam'
        args = [binary, 'run', '-t', '1', '--ref', ref, '--sort', 'coordinate',
                '-o', output, '--tmp', scratch, '--sort-memory', '1M']

        def clean():
            assert not list(directory.glob('.nubwa-run.*'))
            assert not list(scratch.iterdir())
            assert not output.exists() and not Path(f'{output}.bai').exists()

        reads.write_bytes(fastq(b'bad', qual=b'III\x01'))
        mate.write_bytes(fastq(b'bad'))
        result = subprocess.run([*args, '--fq', reads, mate], capture_output=True, timeout=10)
        assert result.returncode != 0 and b'invalid QUAL character' in result.stderr, result.stderr
        clean()

        # A signal to the command itself must also interrupt a worker blocked
        # opening a FIFO, leaving the supervisor time to remove private files.
        fifo = directory / 'fifo'
        os.mkfifo(fifo)
        with subprocess.Popen([*args, '--fq', fifo, mate],
                              stderr=subprocess.PIPE, start_new_session=True) as process:
            try:
                end = time.monotonic() + 5
                while not list(scratch.iterdir()):
                    assert process.poll() is None and time.monotonic() < end
                    time.sleep(.02)
                process.terminate()
                process.communicate(timeout=5)
                assert process.returncode == 128 + signal.SIGTERM
            finally:
                if process.poll() is None:
                    os.killpg(process.pid, signal.SIGKILL)
        clean()

        def output_limit():
            resource.setrlimit(resource.RLIMIT_FSIZE, (0, 0))

        reads.write_bytes(good)
        mate.write_bytes(good)
        result = subprocess.run([*args, '--fq', reads, mate], capture_output=True,
                                timeout=10, preexec_fn=output_limit)
        assert result.returncode != 0, result.stderr
        clean()

    cases = (malformed, blocked, headers, fields, output_close, run_cleanup)
    failures = []
    for case in cases:
        if len(sys.argv) > 2 and case.__name__ not in sys.argv[2:]:
            continue
        try:
            case()
        except (AssertionError, subprocess.SubprocessError) as exc:
            failures.append(f'{case.__name__}: {exc}')
    assert not failures, '\n'.join(failures)


if __name__ == '__main__':
    with tempfile.TemporaryDirectory(prefix='bam-regress-') as tmp:
        check(Path(tmp), Path(sys.argv[1]).resolve())
