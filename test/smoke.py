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


def host_has_vbmi():
    with open("/proc/cpuinfo", encoding="utf-8") as stream:
        flags = next((line.split() for line in stream if line.startswith("flags")), [])
    return "avx512vbmi" in flags and "avx512vl" in flags


def check_fm_core(launcher, mem, env, work, fasta, ordinary):
    """An fm-core sidecar that is writable, corrupt or stale, or an INDEX.0123 with a new identity, falls back
    to reading the index (or comparing INDEX.0123) with the same SAM."""
    core = Path(env["NUBWA_SIDECARS"]) / "reference.fm-core"
    writable = work / "core-writable"
    writable.write_bytes(core.read_bytes())
    corrupt = work / "core-corrupt"
    data = bytearray(core.read_bytes())
    data[(2 << 20) + 100] ^= 1
    corrupt.write_bytes(bytes(data))
    corrupt.chmod(0o444)
    header = work / "core-header"
    data = bytearray(core.read_bytes())
    data[24] ^= 1
    header.write_bytes(bytes(data))
    header.chmod(0o444)
    text = Path(str(fasta) + ".0123")
    cases = [({"NUBWA_FM_CORE": str(writable)}, b"[fm-core] not used: writable"),
             ({"NUBWA_FM_CORE": str(corrupt)}, b"[fm-core] not used: incorrect section checksum"),
             ({"NUBWA_FM_CORE": str(header)}, b"[fm-core] not used: incorrect header checksum"),
             ({"NUBWA_FM_CORE": "0"}, None),
             ("touch-0123", b"[fm-core] storage=shared"),
             ("touch-pac", b"[fm-core] not used: INDEX.pac changed")]
    for case, marker in cases:
        extra = {}
        if case == "touch-0123":
            os.utime(text, ns=(text.stat().st_atime_ns, text.stat().st_mtime_ns + 1000))
        elif case == "touch-pac":
            pac = Path(str(fasta) + ".pac")
            os.utime(pac, ns=(pac.stat().st_atime_ns, pac.stat().st_mtime_ns + 1000))
        else:
            extra = case
        result = subprocess.run([launcher, *mem], env=env | extra, check=True, capture_output=True)
        if marker and marker not in result.stderr:
            raise ValueError(f"Expected fm-core fallback was missing: {marker.decode()}")
        if case == {"NUBWA_FM_CORE": "0"} and b"[fm-core]" in result.stderr:
            raise ValueError("NUBWA_FM_CORE=0 still used the fm-core sidecar")
        if case == "touch-0123" and b"[REF0123] storage=pac-bound" in result.stderr:
            raise ValueError("A changed INDEX.0123 was taken as bound")
        if result.stdout != ordinary:
            raise ValueError(f"fm-core fallback {case} changed the complete SAM")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mapper", type=Path)
    parser.add_argument("--sidecars", action="store_true", help="Also prepare and test the reference sidecars")
    args = parser.parse_args()
    if not args.mapper.is_file():
        parser.error("Build the mapper before running the smoke test")
    mapper = args.mapper.resolve(strict=True)
    launcher = ROOT / "tools/nubwa"
    clean_env = {key: value for key, value in os.environ.items() if not key.startswith(("BWAOPT_", "BWA_IO_", "NUBWA_"))}
    rng = random.Random(7231)
    reference = "".join(rng.choices("ACGT", k=12000))
    # Scratch goes to the runner's TMPDIR (tempfile's default when it is set).
    with tempfile.TemporaryDirectory(prefix="nubwa-smoke-", dir=os.environ.get("TMPDIR")) as directory:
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
            for marker in (b"stride=8 io=mmap", b"[REPEAT-PREFIX] enabled ", b"[CROSS-WITNESS] binding=verified",
                           b"[fm-core] storage=shared"):
                if marker not in featured.stderr:
                    raise ValueError(f"Expected sidecar route was missing: {marker.decode()}")
            if host_has_vbmi():
                if b"text_bound=1" not in featured.stderr or b"[REF0123] storage=pac-bound" not in featured.stderr:
                    raise ValueError("The fm-core sidecar did not bind INDEX.0123")
            else:
                print("SKIP pac-bound: this host lacks AVX-512 VBMI, so INDEX.0123 is not bound")
        if ordinary != featured.stdout:
            raise ValueError("NuBWA profile changed the complete SAM")
        if args.sidecars:
            check_fm_core(launcher, mem, env, work, fasta, ordinary)
        lines = ordinary.splitlines()
        if not any(line.startswith(b"@PG\t") for line in lines):
            raise ValueError("Missing SAM program header")
        records = [line.split(b"\t", 4) for line in lines if not line.startswith(b"@")]
        if len(records) != 64 or any(read[2] != b"smoke" or int(read[3]) < 1 for read in records):
            raise ValueError("Expected 64 reads to align to the generated reference")
    print("NuBWA smoke test passed (64 alignments and complete SAM equality)")


if __name__ == "__main__":
    main()
