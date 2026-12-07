#!/usr/bin/env python3
"""Compare two BWA-MEM2 executables with the same command line and inputs."""

import argparse
from itertools import zip_longest
import json
import os
from pathlib import Path
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
ISA_SUFFIXES = ("sse41", "sse42", "avx", "avx2", "avx512bw")


def mapper_path(path):
    path = path.resolve(strict=True)
    if not path.is_file() or not os.access(path, os.X_OK):
        raise ValueError(f"Mapper is not executable: {path}")
    return path


def stage_mapper(directory, path):
    directory.mkdir()
    (directory / "bwa-mem2").symlink_to(path)
    if path.name == "bwa-mem2":
        for isa in ISA_SUFFIXES:
            sibling = path.with_name(f"bwa-mem2.{isa}")
            if sibling.is_file() and os.access(sibling, os.X_OK):
                (directory / sibling.name).symlink_to(sibling)


def run(directory, command, env):
    sam = directory / "out.sam"
    with sam.open("xb") as output, (directory / "stderr.log").open("xb") as log:
        start = time.perf_counter()
        status = subprocess.run(command, cwd=directory, env=env, stdout=output, stderr=log).returncode
        elapsed = time.perf_counter() - start
    if status or sam.stat().st_size == 0:
        raise ValueError(f"Mapper failed or produced empty SAM. See {directory / 'stderr.log'}")
    return sam, elapsed


def sam_equal_excluding_pg(first, second):
    with first.open("rb") as left, second.open("rb") as right:
        left_records = (line for line in left if not line.startswith(b"@PG\t"))
        right_records = (line for line in right if not line.startswith(b"@PG\t"))
        return all(a == b for a, b in zip_longest(left_records, right_records))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stock", type=Path, required=True, help="Stock dispatcher or ISA executable")
    parser.add_argument("--candidate", type=Path, default=ROOT / "bwa-mem2")
    parser.add_argument("--sidecars", type=Path, help="Prepared NuBWA sidecar directory")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--chunk-size", type=int, help="Fixed -K. Default uses the mapper's chunk size")
    parser.add_argument("--candidate-first", action="store_true", help="Reverse the order of the two runs")
    parser.add_argument("--keep-sam", action="store_true", help="Keep both SAMs after a successful comparison")
    parser.add_argument("--include-pg", action="store_true", help="Require exact SAM including the @PG header")
    parser.add_argument("--output", type=Path, required=True, help="New directory for results")
    parser.add_argument("index", type=Path, help="Existing index prefix")
    parser.add_argument("reads", type=Path, nargs="+", help="One or two FASTQ paths")
    args = parser.parse_args()
    if len(args.reads) > 2 or args.threads < 1 or (args.chunk_size is not None and args.chunk_size < 1):
        parser.error("Expected one or two read files, positive threads and a positive chunk size")

    stock = mapper_path(args.stock)
    candidate = mapper_path(args.candidate)
    index = args.index.resolve()
    reads = [str(path.resolve(strict=True)) for path in args.reads]
    sidecars = args.sidecars.resolve(strict=True) if args.sidecars else None
    output = args.output.resolve()
    output.mkdir()
    stage_mapper(output / "stock", stock)
    stage_mapper(output / "candidate", candidate)
    mem = ["mem", "-t", str(args.threads)]
    if args.chunk_size is not None:
        mem += ["-K", str(args.chunk_size)]
    mem += [str(index), *reads]
    env = {key: value for key, value in os.environ.items() if not key.startswith(("BWAOPT_", "BWA_IO_", "NUBWA_"))}
    env["LC_ALL"] = "C"
    candidate_env = env | {"NUBWA_BIN": "./bwa-mem2"}
    if sidecars:
        candidate_env["NUBWA_SIDECARS"] = str(sidecars)
    jobs = [("stock", ["./bwa-mem2", *mem], env),
            ("candidate", [str(ROOT / "tools/nubwa"), *mem], candidate_env)]
    if args.candidate_first:
        jobs.reverse()
    results = {role: run(output / role, command, settings) for role, command, settings in jobs}
    base_sam, base_wall = results["stock"]
    trial_sam, trial_wall = results["candidate"]
    status = subprocess.run(["cmp", "-s", "--", base_sam, trial_sam]).returncode
    if status not in (0, 1):
        raise ValueError("Could not compare the SAM files")
    complete = status == 0
    equal_excluding_pg = complete or sam_equal_excluding_pg(base_sam, trial_sam)
    passed = complete if args.include_pg else equal_excluding_pg
    summary = {
        "stock": str(stock), "candidate": str(candidate), "sidecars": str(sidecars) if sidecars else None,
        "order": [role for role, _, _ in jobs],
        "argv": ["./bwa-mem2", *mem], "stock_wall_seconds": base_wall, "candidate_wall_seconds": trial_wall,
        "single_pair_speedup": base_wall / trial_wall, "complete_sam_equal": complete,
        "sam_equal_excluding_pg": equal_excluding_pg, "include_pg": args.include_pg,
    }
    payload = json.dumps(summary, indent=2) + "\n"
    (output / "summary.json").write_text(payload, encoding="utf-8")
    print(payload, end="")
    if passed and not args.keep_sam:
        base_sam.unlink()
        trial_sam.unlink()
    return 0 if passed else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError) as error:
        sys.exit(str(error))
