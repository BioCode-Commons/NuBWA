#!/usr/bin/env python3
"""Exercise pipeline failures and sorter resource limits."""

import gzip
import os
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile


BIN, SORTER, SRA_FIXTURE, SHIM = (Path(arg).resolve() for arg in sys.argv[1:5])
CASES = sys.argv[5:]


def run(*argv, **kwargs):
    return subprocess.run(["timeout", "-k", "2", "30", *argv],
                          capture_output=True, **kwargs)


def success(*argv, **kwargs):
    result = run(*argv, **kwargs)
    assert result.returncode == 0, (result.returncode, result.stderr[-3000:])
    return result.stdout


def rejects(result, message, *outputs):
    assert result.returncode == 1 and message in result.stderr and not any(
        output.exists() for output in outputs
    ), (result.returncode, result.stderr[-3000:], [p.name for p in outputs if p.exists()])


def write_reads(path, count, seq, omit_header=False):
    with path.open("w") as stream:
        for n in range(count):
            header = "" if omit_header and n == 1 else "@"
            stream.write(f"{header}mate{n}\n{seq}\n+\n{'J' * len(seq)}\n")


def pipeline_cases(work, check):
    seq = "".join(random.Random(79).choices("ACGT", k=2000))
    ref = work / "ref.fa"
    ref.write_text(f">reference\n{seq}\n")
    success(BIN, "index", ref)
    scratch = work / "scratch"
    scratch.mkdir()
    reads = (work / "R1.fq", work / "R2.fq")
    for mate, path in enumerate(reads):
        write_reads(path, 150, seq[mate * 50:mate * 50 + 41])

    def sorted_run(case, *source, env=None):
        bam = work / f"{case}.bam"
        bai = Path(f"{bam}.bai")
        result = run(BIN, "run", "-t", "1", "--ref", ref, *source, "--tmp", scratch,
                     "--sort", "coordinate", "-o", bam, env=env)
        assert not list(scratch.iterdir()), list(scratch.iterdir())
        assert not list(work.glob(".nubwa-run.*")), list(work.glob(".nubwa-run.*"))
        return result, bam, bai

    def rejects_run(case, message, *source, env=None):
        result, *outputs = sorted_run(case, *source, env=env)
        rejects(result, message, *outputs)

    def inject(fault, **extra):
        return dict(os.environ, LD_PRELOAD=str(SHIM), NUBWA_TEST_PIPELINE_FAULT=fault, **extra)

    def fault_bam(case, fault, message, **extra):
        result, *outputs = sorted_run(case, "--fq", *reads, env=inject(fault, **extra))
        assert b"fixture injected failure" in result.stderr, result.stderr
        if result.returncode == 0 and fault == "quality":
            first = success("samtools", "view", outputs[0]).splitlines()[0]
            print(f"quality-bam: published QUAL {first.split(bytes([9]))[10]}")
        rejects(result, message, *outputs)

    # create-first and join-pipeio fault the first thread the process creates.
    # Huge-page index loading (BWAOPT_THP) may start loader and collapse
    # threads before the workers; one loader and no collapse thread keep the
    # huge pages but create no helper thread, so the fault lands on a worker.
    positional = dict(BWAOPT_THP_LOADERS="1", BWAOPT_THP_COLLAPSE="0")
    for fault in ("create-all", "create-first", "join"):
        action = b"join" if fault == "join" else b"start"
        extra = positional if fault == "create-first" else {}
        check(f"worker-{fault}", lambda fault=fault, action=action, extra=extra: fault_bam(
            fault, fault, b"could not " + action + b" pipeline worker", BWA_IO_STOCK="1", **extra))
    check("worker-pipeio", lambda: fault_bam(
        "create-pipeio", "create-first", b"could not start I/O worker", BWAOPT_POOL="0", **positional))
    check("worker-pipeio-join", lambda: fault_bam(
        "join-pipeio", "join-pipeio", b"could not join I/O worker", BWAOPT_POOL="0", **positional))

    # The per-read copy and its batch growth are the path of non-AVX-512 executables, and of
    # BWAOPT_PACKED_FASTQ=0; AVX-512BW executables own packed records by default.
    unpacked = dict(BWAOPT_PACKED_FASTQ="0")
    check("quality-bam", lambda: fault_bam("quality", "quality", b"out of memory copying read", **unpacked))
    check("growth-pipeio", lambda: fault_bam(
        "growth-pipeio", "growth", b"out of memory growing FASTQ batch", **unpacked))
    check("growth-fallback", lambda: fault_bam(
        "growth-fallback", "growth", b"out of memory growing FASTQ batch", BWA_IO_STOCK="1"))

    def fault_sam(case, fault, message, **extra):
        sam = work / f"{case}.sam"
        result = run(BIN, "mem", "-t", "1", "-o", sam, ref, *reads, env=inject(fault, **extra))
        assert b"fixture injected failure" in result.stderr, result.stderr
        if sam.exists():
            print(f"{case}: {sum(not line.startswith(b'@') for line in sam.read_bytes().splitlines())} SAM records")
        rejects(result, message, sam)

    check("quality-sam", lambda: fault_sam("quality", "quality", b"out of memory copying read", **unpacked))
    check("quality-packed", lambda: fault_sam("quality-packed", "packed-quality", b"out of memory copying read"))
    check("sam-writer", lambda: fault_sam("writer", "writer", b"out of memory allocating SAM writer buffer"))

    broken = tuple(work / f"broken-{i}.fq" for i in range(2))
    for path in broken:
        write_reads(path, 2, seq[:41], omit_header=True)
    for stock in ("0", "1"):
        check(f"missing-header-{stock}", lambda stock=stock: rejects_run(
            f"missing-header-{stock}", b"malformed input", "--fq", *broken,
            env=dict(os.environ, BWA_IO_STOCK=stock)))

    def archive(name, mode):
        table = work / f"{mode}-table"
        path = work / f"{name}.sra"
        success(SRA_FIXTURE, table, mode)
        success("kar", "-c", path, "-d", table)
        return path

    def whitespace():
        path = archive("sample alpha", "tiny")
        success("fasterq-dump", path, "--split-3", "-e", "2", "-O", work, "-t", scratch,
                "--seq-defline", "@$ac.$si $sn length=$rl", "--qual-defline", "+$ac.$si $sn length=$rl")
        mates = [work / f"sample alpha_{n}.fastq" for n in (1, 2)]
        stock = os.environ.get("NUBWA_TEST_STOCK", str(BIN))
        oracle = success(stock, "mem", "-t", "1", ref, *mates)
        names = {line.split(b"\t", 1)[0] for line in oracle.splitlines() if not line.startswith(b"@")}
        assert names == {b"sample"}, names
        result, *outputs = sorted_run("whitespace", "--sra", path)
        if result.returncode == 0:
            direct = success("samtools", "view", outputs[0])
            print(f"whitespace: stock QNAMEs {names}, direct QNAME {direct.split(bytes([9]), 1)[0]}")
        rejects(result, b"whitespace in SRA basename", *outputs)

    check("sra-whitespace", whitespace)
    for mode, message in (("technical-quality", b"mismatched READ and QUALITY in spot 2"),
                          ("discarded-fragment", b"invalid read length in spot 2")):
        check(f"sra-{mode}", lambda mode=mode, message=message: rejects_run(
            mode, message, "--sra", archive(mode, mode)))


def sorter_cases(work, check):
    def source(name, refs, count):
        sam = work / f"{name}.sam"
        with sam.open("w") as out:
            for index in range(refs):
                out.write(f"@SQ\tSN:r{index}\tLN:1000\n")
            for n in range(count):
                out.write(f"q{n}\t0\tr{n % refs}\t{count % 41 - n % 41 + 42}\t60\t4M\t*\t0\t0\tACTG\tJJJJ\n")
        return gzip.decompress(success("samtools", "view", "-u", "--no-PG", sam))

    def sort(name, decoded, threads, memory, limits=(), **kwargs):
        runs = work / name
        runs.mkdir()
        bam = work / f"{name}.bam"
        bai = Path(f"{bam}.bai")
        result = run("prlimit", *limits, "--", SORTER, runs, bam, bai, str(threads),
                     "bai", memory, input=decoded, **kwargs)
        assert result.returncode == 0, (result.returncode, result.stderr[-16000:])
        oracle = work / f"{name}-oracle.bai"
        success("samtools", "quickcheck", bam)
        success("samtools", "index", "-b", bam, oracle)  # positional output: samtools before 1.15 has no -o
        assert bai.read_bytes() == oracle.read_bytes(), "BAI differs from samtools index"
        return result.stderr

    def descriptors():
        decoded = source("descriptors", 2, 19)
        with open(os.devnull, "rb") as null:
            descriptors = tuple(range(10, 37))
            for fd in descriptors:
                os.dup2(null.fileno(), fd)
            try:
                trace = sort("descriptors", decoded, 1, "0", ("--nofile=40:40",),
                             pass_fds=descriptors, env=dict(os.environ, NUBWA_TEST_SORT_MEMORY="40"))
            finally:
                for fd in descriptors:
                    os.close(fd)
        assert b"merge_reduce_group" in trace and b"sorted 19 spill runs" in trace, trace

    def address_space():
        decoded = source("address-space", 2, 512)
        trace = sort("address-space", decoded, 2, "auto",
                     ("--as=134217728:134217728", "--rss=1073741824:1073741824"),
                     env=dict(os.environ, NUBWA_TEST_ALIGNER_RESERVE=str(128 << 20)))
        assert re.search(rb"sort arena budget=0 slab_limit=0 .*source=address_space", trace), trace

    def dictionary():
        decoded = source("dictionary", 250000, 1024)
        trace = sort("dictionary", decoded, 64, str(64 << 20),
                     ("--as=805306368:805306368", "--stack=1048576:1048576"),
                     env=dict(os.environ, MALLOC_ARENA_MAX="2"))
        assert b"sorted 0 spill runs; 1024 arena records" in trace, trace[-3000:]

    check("descriptors", descriptors)
    check("address-space", address_space)
    check("dictionary", dictionary)


def main():
    failures = []

    def check(name, test):
        if CASES and name not in CASES:
            return
        try:
            test()
        except (AssertionError, OSError) as error:
            failures.append(name)
            print(f"FAIL {name}: {error}", flush=True)
        else:
            print(f"PASS {name}", flush=True)

    with tempfile.TemporaryDirectory(prefix="pipeline-failures-") as directory:
        work = Path(directory)
        pipeline_cases(work, check)
        sorter_cases(work, check)
    if failures:
        sys.exit(f"Failed cases: {', '.join(failures)}")


if __name__ == "__main__":
    main()
