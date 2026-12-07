"""Compare the integrated sorter with samtools across range boundaries."""
import gzip
import os
from pathlib import Path
import re
import resource
import signal
import subprocess
import sys
import tempfile


def write_sam(path, records=43000):
    bases = "ACTG" * 250
    quality = "H" * len(bases)
    kinds = (
        (4, "*", 0, "*"),
        (20, "*", 0, "*"),
        (4, "one", 10, "*"),
        (16, "one", 10, "1000M"),
        (0, "one", 10, "1000M"),
        (0, "two", 1000, "1000M"),
        (0, "one", 4, "1000M"),
        (16, "two", 1000, "1000M"),
        (0, "one", 16380, "500M17000N500M"),
        (0, "one", 32769, "1000M"),
        (0, "two", 65534, "1000M"),
        (0, "two", 130000, "1000M"),
    )
    with path.open("w") as out:
        for ref in ("one", "two", "empty"):
            out.write(f"@SQ\tSN:{ref}\tLN:1000000\n")
        for n in range(records):
            flag, ref, pos, cigar = kinds[n % len(kinds)]
            out.write(f"q{n:06d}\t{flag}\t{ref}\t{pos}\t0\t{cigar}\t*\t0\t0\t"
                      f"{bases}\t{quality}\tNM:i:0\tZZ:i:{n}\n")


def samtools(*args):
    return subprocess.check_output(["samtools", *args])


def compare(actual, expected):
    samtools("quickcheck", "-v", actual)
    assert samtools("idxstats", actual) == samtools("idxstats", expected)
    with gzip.open(actual, "rb") as left, gzip.open(expected, "rb") as right:
        while block := left.read(1 << 20):
            assert block == right.read(len(block)), "decoded BAM differs"
        assert not right.read(1), "decoded BAM is truncated"
    regions = ("one:1-50", "one:16384-16385", "one:32769-32770",
               "one:33500-33900", "one:100000-110000", "two:65536-65537", "empty", "*")
    for region in regions:
        assert samtools("view", "--no-PG", actual, region) == samtools(
            "view", "--no-PG", expected, region), f"indexed region differs: {region}"


def compare_bai(bam):
    actual = Path(f"{bam}.bai")
    oracle = bam.with_suffix(".samtools.bai")
    samtools("index", "-b", bam, oracle)  # positional output: samtools before 1.15 has no -o
    assert actual.read_bytes() == oracle.read_bytes(), f"BAI differs for {bam.name}"


def check_bai_edges(fixture, root):
    header = "@SQ\tSN:one\tLN:1000000\n@SQ\tSN:empty\tLN:1000000\n"
    placed = "q\t0\tone\t10000\t60\t16M20000N16M\t*\t0\t0\t" + "A" * 32 + "\t*\n"
    unplaced = "u\t4\t*\t0\t0\t*\t*\t0\t0\tA\t*\n"
    for name, records in (("header-only", ""), ("all-unplaced", unplaced),
                          ("last-partial-block", placed)):
        source = root / f"{name}.sam"
        source.write_text(header + records)
        decoded = gzip.decompress(samtools("view", "-u", "--no-PG", source))
        for budget in (0, 16 << 20):
            bam = root / f"{name}-{budget}.bam"
            runs = root / f"runs-{name}-{budget}"
            runs.mkdir()
            result = subprocess.run([fixture, runs, bam, f"{bam}.bai", "2", "bai", str(budget)],
                                    input=decoded, stderr=subprocess.PIPE, text=False, check=True)
            compare_bai(bam)
            if not budget and name == "all-unplaced":
                assert b"merge ranges=16 workers=2 empty=15 " in result.stderr, result.stderr


def check_many_runs(fixture, root, count, restrict_hard_limit=False):
    name = f"{count}-runs" + ("-low-nofile" if restrict_hard_limit else "")
    source = root / f"{name}.sam"
    expected = root / f"{name}-expected.bam"
    actual = root / f"{name}.bam"
    runs = root / name
    runs.mkdir()
    write_sam(source, count)
    samtools("sort", "--no-PG", "-l", "1", "-o", expected, source)
    samtools("index", expected)
    decoded = gzip.decompress(samtools("view", "-u", "--no-PG", source))

    _, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    limit = 128 if hard == resource.RLIM_INFINITY else min(hard, 128)
    nofile = f"{limit}:{limit}" if restrict_hard_limit else f"{limit}:"
    env = dict(os.environ, NUBWA_TEST_SORT_MEMORY="1024")
    result = subprocess.run(
        ["prlimit", f"--nofile={nofile}", "--", fixture, runs, actual, f"{actual}.bai", "4", "bai"],
        input=decoded, stderr=subprocess.PIPE, env=env, check=True,
    )
    trace = result.stderr.decode()
    assert f"sorted {count} spill runs" in trace, trace
    assert "[run-stage] merge_intermediate " not in trace, trace
    reduced = re.findall(r"merge_reduce_group item=\d+ detail=(\d+) ", trace)
    if restrict_hard_limit:
        assert reduced and all(int(active) > 1 for active in reduced), trace
    elif hard == resource.RLIM_INFINITY or hard >= 2 * (count + 1) + 32:
        assert not reduced, trace
        merged = re.search(rf"\[run-stage\] merge item={count} detail=(\d+) ", trace)
        assert merged and int(merged[1]) > 1, trace
    compare(actual, expected)
    compare_bai(actual)
    print(f"{name} matched decoded BAM, indexed queries and samtools index bytes "
          f"with {len(reduced)} reduction groups")


def check_drain_failure(fixture, root, decoded):
    """A background drain that cannot write its run fails the sort cleanly."""
    runs = root / "runs-drain-failure"
    runs.mkdir()
    actual = root / "actual-drain-failure.bam"
    cmd = ["prlimit", f"--fsize={4 << 10}", "--", fixture, runs, actual, f"{actual}.bai", "4", "bai",
           str(128 << 20), "drain-failure"]
    with decoded.open("rb") as inp:
        result = subprocess.run(cmd, stdin=inp, stderr=subprocess.PIPE, text=True,
                                preexec_fn=lambda: signal.signal(signal.SIGXFSZ, signal.SIG_IGN))
    assert result.returncode == 1, (result.returncode, result.stderr[-2000:])
    assert "[E::BAM] sort arena could not write a spill run" in result.stderr, result.stderr[-2000:]
    print("Failed background drain reported a clean error")


def check_record_sizes(fixture, root):
    """Batches of short, long and (in one block) very long records alternate,
    so sort-key charges, standard slabs from the cache and larger one-off slabs
    all grow while drained slabs are cached. The fixture checks after every
    batch that mapped slabs plus sort-key charges stay within the budget."""
    source = root / "sizes.sam"
    with source.open("w") as out:
        out.write("@SQ\tSN:one\tLN:1000000\n")
        for n in range(40000):
            batch, offset = divmod(n, 1096)
            if batch % 4 == 3 and offset < 137:
                length = 12000
            else:
                length = 2000 if batch % 2 else 1 + n % 7
            bases = ("ACGT" * 3000)[:length]
            out.write(f"r{n:06d}\t0\tone\t{1 + (n * 7919) % 900000}\t60\t{length}M\t*\t0\t0\t"
                      f"{bases}\t{'I' * length}\n")
    expected = root / "sizes-expected.bam"
    samtools("sort", "--no-PG", "-l", "1", "-o", expected, source)
    decoded = gzip.decompress(samtools("view", "-u", "--no-PG", source))
    for budget in (12 << 20, 32 << 20):
        runs = root / f"runs-sizes-{budget}"
        runs.mkdir()
        actual = root / f"sizes-{budget}.bam"
        result = subprocess.run([fixture, runs, actual, f"{actual}.bai", "8", "bai", str(budget)],
                                input=decoded, stderr=subprocess.PIPE, check=True)
        assert budget < (32 << 20) or b"arena_drain" in result.stderr, result.stderr[-2000:]
        samtools("quickcheck", "-v", actual)
        assert gzip.decompress(actual.read_bytes()) == gzip.decompress(expected.read_bytes()), \
            "decoded BAM differs"
        compare_bai(actual)
    print("Alternating record sizes stayed within the slab budget and matched samtools")


def check_wide_csi(fixture, root):
    source = root / "wide-csi.sam"
    source.write_text("@SQ\tSN:one\tLN:4294967295\n@SQ\tSN:two\tLN:4294967295\n"
                      "last\t0\ttwo\t2147483648\t60\t1M\t*\t0\t0\tA\tI\n"
                      "first\t0\ttwo\t1\t60\t1M\t*\t0\t0\tG\tI\n")
    decoded = gzip.decompress(samtools("view", "-u", "--no-PG", source))
    bam = root / "wide-csi.bam"
    runs = root / "runs-wide-csi"
    runs.mkdir()
    subprocess.run([fixture, runs, bam, f"{bam}.csi", "1", "csi"],
                   input=decoded, stderr=subprocess.PIPE, check=True)
    assert [line.split(b"\t", 1)[0] for line in samtools("view", bam).splitlines()] == [
        b"first", b"last"]
    assert samtools("view", bam, "two:2147483648-2147483648").startswith(b"last\t")


def main():
    fixture = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory(prefix="bam-sort-") as temp:
        root = Path(temp)
        source = root / "ties.sam"
        write_sam(source)
        expected = root / "expected.bam"
        samtools("sort", "--no-PG", "-m", "1M", "-l", "1", "-o", expected, source)
        samtools("index", expected)
        input_bam = root / "unsorted.bam"
        samtools("view", "--no-PG", "-b", "-o", input_bam, source)
        decoded = root / "decoded.bam"
        with gzip.open(input_bam, "rb") as inp, decoded.open("wb") as out:
            while block := inp.read(1 << 20):
                out.write(block)
        for threads, index in ((1, "bai"), (32, "bai"), (2, "csi")):
            runs = root / f"runs-{threads}"
            runs.mkdir()
            actual = root / f"actual-{threads}.bam"
            with decoded.open("rb") as inp:
                result = subprocess.run(
                    [fixture, runs, actual, f"{actual}.{index}", str(threads), index],
                    stdin=inp, stderr=subprocess.PIPE, text=True, check=True,
                )
            compare(actual, expected)
            if index == "bai":
                compare_bai(actual)
            if threads == 32:
                assert "[run-stage] merge_intermediate " not in result.stderr, result.stderr
                matches = re.search(r"merge ranges=256 workers=32 empty=(\d+) split_ties=(\d+) within_run=(\d+)",
                                    result.stderr)
                assert matches and all(int(n) > 0 for n in matches.groups()[1:]), result.stderr
                print(f"Parallel sort fixture covered {matches[1]} empty ranges and "
                      f"{matches[2]} cuts between equal keys ({matches[3]} within a run)")
        for name, budget in (("arena", 256 << 20), ("early-drain", 128 << 20), ("fallback", 24 << 20),
                             ("early-fallback", 24 << 20), ("final-bad-alloc", 256 << 20),
                             ("forced-failure", 128 << 20), ("rlimit", 128 << 20)):
            if name == "rlimit" and os.environ.get("NUBWA_TEST_SKIP_RLIMIT") == "1":
                print("SKIP rlimit: 64 MiB address-space case (NUBWA_TEST_SKIP_RLIMIT=1)")
                continue
            runs = root / f"runs-{name}"
            runs.mkdir()
            actual = root / f"actual-{name}.bam"
            workers = "8" if name in ("fallback", "early-fallback") else "4"
            cmd = [fixture, runs, actual, f"{actual}.bai", workers, "bai", str(budget)]
            env = None
            if name in ("forced-failure", "rlimit", "final-bad-alloc"):
                cmd.append(name)
            if name == "fallback":
                # Without the half-budget drain, the arena fills after several
                # batches. A 16 MiB spill buffer is written in parallel slices.
                cmd.append("full-drains")
                env = dict(os.environ, NUBWA_TEST_SORT_MEMORY=str(16 << 20))
            if name == "rlimit":
                cmd = ["prlimit", f"--as={64 << 20}", "--", *cmd]
            with decoded.open("rb") as inp:
                result = subprocess.run(
                    cmd,
                    stdin=inp, stderr=subprocess.PIPE, text=True, env=env,
                )
            if result.returncode != 0:
                sys.stderr.write(result.stderr[-4000:])
                raise subprocess.CalledProcessError(result.returncode, cmd, stderr=result.stderr)
            compare(actual, expected)
            compare_bai(actual)
            if name == "arena":
                assert "sorted 0 spill runs; 43000 arena records" in result.stderr, result.stderr
            elif name == "early-fallback":
                # The half-budget drain is still charged when the next batches
                # need slabs, so they fall back while it runs.
                assert re.search(r"arena_drain item=\d+ detail=2 ", result.stderr), result.stderr
                assert "sort arena fallback=budget " in result.stderr, result.stderr
            elif name == "final-bad-alloc":
                # The final arena sort fails; its records spill and the cached
                # slabs are gone before the merge (the fixture checks).
                assert "sort arena fallback=allocation " in result.stderr, result.stderr
                assert "[run-stage] arena_drain_foreground " in result.stderr, result.stderr
                assert "after_finish=0" in result.stderr, result.stderr
            elif name == "early-drain":
                # Half the budget starts a background drain between batches.
                assert "arena_fallback" not in result.stderr, result.stderr
                assert re.search(r"arena_drain item=\d+ detail=1 ", result.stderr), result.stderr
                assert re.search(r"sorted [1-9]\d* spill runs", result.stderr), result.stderr
            else:
                fallback = re.search(r"arena_fallback item=(\d+)", result.stderr)
                assert fallback, result.stderr
                if name == "fallback":
                    assert int(fallback[1]) > int(workers), result.stderr
                    assert "sort arena fallback=budget " in result.stderr, result.stderr
                    assert re.search(r"arena_drain item=\d+ detail=2 ", result.stderr), result.stderr
                else:
                    assert "sort arena fallback=allocation " in result.stderr, result.stderr
                    assert "[run-stage] sort_in_memory " in result.stderr, result.stderr
                assert re.search(r"sorted [1-9]\d* spill runs", result.stderr), result.stderr
            print(f"43,000-record {name} fixture matched decoded BAM and samtools index bytes")
        check_drain_failure(fixture, root, decoded)
        check_record_sizes(fixture, root)
        check_bai_edges(fixture, root)
        check_wide_csi(fixture, root)
        for count in (320, 2048, 4096):
            check_many_runs(fixture, root, count)
        check_many_runs(fixture, root, 320, restrict_hard_limit=True)
    print("43,000-record sort fixture matched decoded BAM, statistics and indexed regions")
    print("BAI bytes matched samtools index on the same BAM, including edge cases")


if __name__ == "__main__":
    main()
