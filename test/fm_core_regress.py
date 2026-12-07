#!/usr/bin/env python3
"""FM core sidecar and nubwa-warm checks on a generated 3 Mb reference (several 2 MiB CRC chunks per section).

Every run that uses or rejects the sidecar must give the same SAM as the plain executable:
- a valid sidecar is mapped (and binds INDEX.0123 on hosts with AVX-512 VBMI);
- a FIFO named as the sidecar is rejected without blocking;
- the sidecar of a different index with the same length and counts is rejected;
- a packed reference rejected when the index loader opens INDEX.pac drops the whole sidecar;
- nubwa-warm refuses writable files and files of other users, never drops chunks whose folio size is
  unknown, and reports only verified outcomes when MADV_POPULATE_READ fails.
Scratch goes under TMPDIR, which the runner sets.
"""

import argparse
import os
from pathlib import Path
import random
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"


def host_has_vbmi():
    with open("/proc/cpuinfo", encoding="utf-8") as stream:
        flags = next((line.split() for line in stream if line.startswith("flags")), [])
    return "avx512vbmi" in flags and "avx512vl" in flags


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def write_reads(reference, path_1, path_2, rng):
    with open(path_1, "w", encoding="utf-8") as one, open(path_2, "w", encoding="utf-8") as two:
        for pair in range(2000):
            start = rng.randrange(0, len(reference) - 400)
            first = reference[start:start + 100]
            second = reverse_complement(reference[start + 250:start + 350])
            one.write(f"@p{pair}/1\n{first}\n+\n{'I' * 100}\n")
            two.write(f"@p{pair}/2\n{second}\n+\n{'I' * 100}\n")


def index(mapper, fasta, env):
    subprocess.run([mapper, "index", fasta], env=env, check=True, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL)


def build_core(fasta, output, env):
    subprocess.run([TOOLS / "nubwa-fm-core", fasta, output, "2"], env=env, check=True, stdout=subprocess.DEVNULL)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mapper", type=Path)
    args = parser.parse_args()
    mapper = args.mapper.resolve(strict=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith(("BWAOPT_", "BWA_IO_", "NUBWA_"))}
    rng = random.Random(9091)
    with tempfile.TemporaryDirectory(prefix="nubwa-fm-core-", dir=os.environ.get("TMPDIR")) as directory:
        work = Path(directory)
        # Content checks of the index files are cached here, not in the user's cache directory.
        env["NUBWA_BINDING_CACHE"] = str(work / "binding-cache")
        reference = "".join(rng.choices("ACGT", k=3_000_000))
        fasta = work / "ref.fa"
        fasta.write_text(">big\n" + reference + "\n", encoding="utf-8")
        # Same length and base composition, so the same reference length and counts, but a different BWT.
        bases = list(reference)
        rng.shuffle(bases)
        other = work / "other.fa"
        other.write_text(">big\n" + "".join(bases) + "\n", encoding="utf-8")
        reads = [work / "r1.fq", work / "r2.fq"]
        write_reads(reference, *reads, rng)
        index(mapper, fasta, env)
        index(mapper, other, env)
        core = work / "ref.fm-core"
        other_core = work / "other.fm-core"
        build_core(fasta, core, env)
        build_core(other, other_core, env)
        for path in (fasta, other):
            if (path.with_name(path.name + ".bwt.2bit.64").read_bytes()[:48] !=
                    fasta.with_name(fasta.name + ".bwt.2bit.64").read_bytes()[:48]):
                raise ValueError("the shuffled reference does not have the same length and counts")
        if (2 << 20) * 2 >= core.stat().st_size:
            raise ValueError("the checkpoints do not span several 2 MiB chunks")

        mem = ["mem", "-t", "2", "-K", "1000000", str(fasta), *map(str, reads)]
        ordinary = subprocess.run([mapper, *mem], env=env, check=True, capture_output=True).stdout
        launcher_env = env | {"NUBWA_BIN": str(mapper)}

        def launch(name, marker, extra, absent=None):
            result = subprocess.run([TOOLS / "nubwa", *mem], env=launcher_env | extra, capture_output=True,
                                    timeout=300)
            if result.returncode:
                raise ValueError(f"{name}: exit {result.returncode}: {result.stderr[-2000:].decode()}")
            if marker not in result.stderr:
                raise ValueError(f"{name}: missing {marker.decode()}")
            if absent and absent in result.stderr:
                raise ValueError(f"{name}: unexpected {absent.decode()}")
            if result.stdout != ordinary:
                raise ValueError(f"{name}: SAM differs")
            print(f"PASS {name}")
            return result.stderr

        stderr = launch("valid", b"[fm-core] storage=shared", {"NUBWA_FM_CORE": str(core)})
        if host_has_vbmi():
            if b"[REF0123] storage=pac-bound" not in stderr:
                raise ValueError("valid: INDEX.0123 was not bound")
            print("PASS pac-bound")
        else:
            print("SKIP pac-bound: this host lacks AVX-512 VBMI, so INDEX.0123 is not bound")
        fifo = work / "fifo.fm-core"
        os.mkfifo(fifo, 0o444)
        launch("fifo", b"[fm-core] not used: not a regular file", {"NUBWA_FM_CORE": str(fifo)})
        launch("other-index", b"[fm-core] not used: INDEX.bwt.2bit.64 changed since it was built",
               {"NUBWA_FM_CORE": str(other_core)})
        late = launch("late-pac", b"[fm-core] not used: INDEX.pac does not match when the index is loaded",
                      {"NUBWA_FM_CORE": str(core), "BWAOPT_FM_CORE_TEST_LATE_PAC": "1"},
                      absent=b"storage=pac-bound")
        if b"[THP] region=" in late and b"[THP] region=cp stage=load" not in late:
            raise ValueError("late-pac: the checkpoints were not read from the index")

        warm = TOOLS / "nubwa-warm"

        def warm_run(name, files, expect_rc, marker, extra=None, option=()):
            result = subprocess.run([warm, *option, "--threads", "2", *map(str, files)], env=env | (extra or {}),
                                    capture_output=True, timeout=300)
            text = result.stdout + result.stderr
            if result.returncode != expect_rc or marker not in text:
                raise ValueError(f"warm {name}: exit {result.returncode}: {text.decode()}")
            print(f"PASS warm {name}")
            return text.decode()

        writable = work / "writable"
        writable.write_bytes(core.read_bytes()[: 6 << 20])
        warm_run("writable", [writable], 1, b"refusing")
        foreign = next((path for path in (Path("/usr/bin/env"), Path("/bin/sh")) if path.stat().st_uid != os.geteuid()),
                       None)
        if foreign is None:
            # As root (for example in a container) the system files are this user's; make one that is not.
            foreign = work / "foreign"
            foreign.write_bytes(core.read_bytes()[: 6 << 20])
            os.chown(foreign, 65534, 65534)
        warm_run("other-user", [foreign], 1, b"refusing")
        warm_run("fifo", [fifo], 1, b"not a nonempty regular file")
        line = warm_run("unknown-folios", [core], 0, b"dropped and reread 0",
                        {"NUBWA_WARM_TEST_NO_PAGEMAP": "1"})
        if " unknown 0 before" in line:
            raise ValueError("warm unknown-folios: no chunk was reported unknown")
        line = warm_run("no-populate", [core], 0, b"dropped and reread 0",
                        {"NUBWA_WARM_TEST_NO_POPULATE": "1"}, ("--populate",))
        if " huge 0, unknown 0 before" in line or ", huge 0, unknown" not in line:
            raise ValueError("warm no-populate: reads that bypassed the mapping were reported as classified")
        warm_run("normal", [core], 0, b"after")
    print("fm-core and warm checks passed")


if __name__ == "__main__":
    main()
