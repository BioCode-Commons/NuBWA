#!/usr/bin/env python3
"""Verify indexing, dispatcher launch and paired-end SAM on a generated fixture."""

import argparse
import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mapper", type=Path)
    parser.add_argument("--sidecars", action="store_true", help="Prepare and test the Native8 sidecars")
    args = parser.parse_args()
    if not args.mapper.is_file():
        parser.error("Build the mapper before running the smoke test")
    mapper = args.mapper.resolve(strict=True)
    launcher = ROOT / "tools/nubwa"
    clean_env = {key: value for key, value in os.environ.items() if not key.startswith(("BWAOPT_", "BWA_IO_", "NUBWA_"))}
    rng = random.Random(7231)
    reference = "".join(rng.choices("ACGT", k=12000))
    with tempfile.TemporaryDirectory(prefix="nubwa-smoke-") as directory:
        work = Path(directory)
        fasta = work / "ref.fa"
        fasta.write_text(">smoke\n" + reference + "\n")
        mates = [work / "r1.fq.gz", work / "r2.fq.gz"]
        for mate, path in enumerate(mates):
            with gzip.open(path, "wt") as stream:
                for pair in range(32):
                    start = 137 + pair * 280
                    seq = reference[start : start + 100]
                    if mate:
                        seq = reverse_complement(reference[start + 160 : start + 260])
                    stream.write(f"@read{pair}/{mate + 1}\n{seq}\n+\n{'I' * len(seq)}\n")
        subprocess.run([mapper, "index", fasta], env=clean_env, check=True, stdout=subprocess.DEVNULL)
        mem = ["mem", "-t", "2", "-K", "100000", str(fasta), *map(str, mates)]
        ordinary = subprocess.check_output([mapper, *mem], env=clean_env)
        env = clean_env | {"NUBWA_BIN": str(mapper)}
        if args.sidecars:
            sidecars = work / "sidecars"
            subprocess.run([launcher, "prepare", fasta, sidecars, work, "67108864", "2"], env=env, check=True)
            env["NUBWA_SIDECARS"] = str(sidecars)
        featured = subprocess.run([launcher, *mem], env=env, check=True, capture_output=True)
        if args.sidecars:
            for marker in (b"stride=8 io=mmap", b"[REPEAT-PREFIX] enabled ", b"[CROSS-WITNESS] binding=verified"):
                if marker not in featured.stderr:
                    raise ValueError(f"Expected sidecar route was missing: {marker.decode()}")
        if ordinary != featured.stdout:
            raise ValueError("NuBWA profile changed the complete SAM")
        lines = ordinary.splitlines()
        if not any(line.startswith(b"@PG\t") for line in lines):
            raise ValueError("Missing SAM program header")
        records = [line.split(b"\t", 4) for line in lines if not line.startswith(b"@")]
        if len(records) != 64 or any(read[2] != b"smoke" or int(read[3]) < 1 for read in records):
            raise ValueError("Expected 64 reads to align to the generated reference")
    print("NuBWA smoke test passed (64 alignments and complete SAM equality)")


if __name__ == "__main__":
    main()
