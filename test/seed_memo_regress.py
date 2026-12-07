#!/usr/bin/env python3
"""Exercise exact seed memo replay, collisions and an exhausted entry budget."""

import argparse
import os
from pathlib import Path
import random
import re
import subprocess
import tempfile


def fixture(work):
    rng = random.Random(7231)
    unique = "".join(rng.choices("ACGT", k=19))
    reference = [unique]
    for base in "CA":
        flank = "ACGT".replace(base, "")
        for length in range(30, 120):
            reference.extend(("".join(rng.choices(flank, k=48)), base * length,
                              "".join(rng.choices(flank, k=48))))
    fasta = work / "ref.fa"
    fasta.write_text(">memo\n" + "".join(reference) + "\n")

    poly_c, with_n, poly_a = "C" * 137, "N" + "C" * 163, "A" * 137
    short = "N" * 12
    batch = 512
    blocks = [
        [poly_c, with_n, poly_a] + [short] * (batch - 3),
        [poly_c] * batch,
        [poly_c, with_n, poly_a, unique] + [short] * (batch - 4),
        [poly_c, unique] + [short] * (batch - 2),
        [unique, poly_c] + [short] * (batch - 2),
    ]
    reads = work / "reads.fq"
    with reads.open("w") as output:
        for rid, seq in enumerate(seq for block in blocks for seq in block):
            output.write(f"@read{rid}\n{seq}\n+\n{'I' * len(seq)}\n")
    return fasta, reads, batch * len(blocks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mapper", type=Path)
    args = parser.parse_args()
    mapper = args.mapper.resolve(strict=True)
    strict = Path(__file__).resolve().parents[1] / "bench/cmp_strict.sh"
    env = {k: v for k, v in os.environ.items() if not k.startswith(("BWAOPT_", "BWA_IO_", "NUBWA_"))}

    with tempfile.TemporaryDirectory(prefix="nubwa-seed-memo-") as directory:
        work = Path(directory)
        fasta, reads, count = fixture(work)
        subprocess.run([mapper, "index", fasta], env=env, check=True)

        def align(label, options, overrides):
            sam = work / f"{label}.sam"
            with sam.open("wb") as output:
                result = subprocess.run([mapper, "mem", "-t", "1", "-K", "10000000",
                                         *options, fasta, reads],
                                        env=env | overrides, stdout=output, stderr=subprocess.PIPE)
            if result.returncode:
                raise RuntimeError(result.stderr.decode())
            return sam, result.stderr.decode()

        for label, options, overrides, expected_hits, expected_entries in (
            ("regular", [], {}, 517, 3),
            ("collisions", ["-c", "5"], {"BWAOPT_SEED_MEMO_TEST_COLLIDE": "1"}, 517, 3),
            ("full", [], {"BWAOPT_SEED_MEMO_TEST_COLLIDE": "1",
                          "BWAOPT_SEED_MEMO_TEST_ONE_ENTRY": "1"}, 515, 1),
        ):
            sam, receipt = align(label, options, overrides | {"BWAOPT_SEED_MEMO_VERIFY": "1"})
            baseline, _ = align(f"{label}-off", options, {"BWAOPT_SEED_MEMO": "0"})
            subprocess.run([strict, baseline, sam], check=True)
            stats = re.search(r"^\[SEED-MEMO\] reads=(\d+) candidates=(\d+) hits=(\d+) entries=(\d+) "
                              r"bytes=(\d+) cap=(\d+) verified=(\d+)$", receipt, re.MULTILINE)
            if not stats:
                raise AssertionError(receipt)
            seen, candidates, hits, entries, size, cap, verified = map(int, stats.groups())
            if ((seen, verified, hits, entries) != (count, count, expected_hits, expected_entries)
                    or not hits <= candidates <= count or not 0 < size <= cap == 64 * 1024**2):
                raise AssertionError(f"{label}: {stats[0]}")
            print(f"{label}: {stats[0]}")


if __name__ == "__main__":
    main()
