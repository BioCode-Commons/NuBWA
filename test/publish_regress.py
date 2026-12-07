#!/usr/bin/env python3
"""Publishing sidecars and BAM output on file systems without renameat2(RENAME_NOREPLACE) or hard links (for
example BeeGFS): NUBWA_TEST_PUBLISH=1 and 2 take the fallbacks. Each level must publish the same files, and
none may replace an existing file."""
import argparse
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mapper", type=Path)
    args = parser.parse_args()
    mapper = args.mapper.resolve(strict=True)
    launcher = ROOT / "tools/nubwa"
    env = {key: value for key, value in os.environ.items() if not key.startswith(("BWAOPT_", "BWA_IO_", "NUBWA_"))}
    env["NUBWA_BIN"] = str(mapper)
    with tempfile.TemporaryDirectory(prefix="nubwa-publish-", dir=os.environ.get("TMPDIR")) as directory:
        work = Path(directory)
        env["NUBWA_BINDING_CACHE"] = str(work / "binding-cache")
        fasta = work / "ref.fa"
        shutil.copyfile(ROOT / "example/ref.fa", fasta)
        subprocess.run([mapper, "index", fasta], env=env, check=True, capture_output=True)
        has_bam = b"WITH_BAM" not in subprocess.run([mapper, "run"], env=env, capture_output=True).stderr
        results = {}
        for level in ("0", "1", "2"):
            level_env = env | {"NUBWA_TEST_PUBLISH": level}
            sidecars = work / f"sidecars-{level}"
            (work / f"prepare-{level}").mkdir()
            subprocess.run([launcher, "prepare", fasta, sidecars, work / f"prepare-{level}", "67108864", "2"],
                           env=level_env, check=True, capture_output=True)
            core = work / f"ref-{level}.fm-core"
            subprocess.run([ROOT / "tools/nubwa-fm-core", fasta, core, "2"], env=level_env, check=True,
                           capture_output=True)
            files = {name: (sidecars / f"reference.{name}").read_bytes()
                     for name in ("text-sa", "repeat-prefix", "cross-witness")}
            files["fm-core-size"] = core.stat().st_size
            before = core.read_bytes()
            again = subprocess.run([ROOT / "tools/nubwa-fm-core", fasta, core, "2"], env=level_env,
                                   capture_output=True)
            if again.returncode == 0 or core.read_bytes() != before:
                raise ValueError(f"level {level}: an existing fm-core was replaced")
            if has_bam:
                # The same relative output name in each level's directory keeps @PG identical.
                out = work / f"run-{level}"
                out.mkdir()
                bam = out / "out.bam"
                run = [launcher, "run", "-t", "2", "-K", "100000", "--ref", str(fasta), "--fq",
                       str(ROOT / "example/R1.fq"), str(ROOT / "example/R2.fq"), "--sort", "coordinate",
                       "-o", "out.bam", "--tmp", "."]
                subprocess.run(run, env=level_env, cwd=out, check=True, capture_output=True)
                files["bam"] = bam.read_bytes()
                files["bai"] = Path(str(bam) + ".bai").read_bytes()
                again = subprocess.run(run, env=level_env, cwd=out, capture_output=True)
                if again.returncode == 0 or bam.read_bytes() != files["bam"]:
                    raise ValueError(f"level {level}: nubwa run replaced an existing BAM")
            if list(work.glob(f"sidecars-{level}/.repeat-prefix.*")) or list(work.glob(f"ref-{level}.fm-core.*")):
                raise ValueError(f"level {level}: a staged file was left behind")
            results[level] = files
            print(f"PASS publish level {level}")
        for level in ("1", "2"):
            differ = [name for name in results["0"] if results[level][name] != results["0"][name]]
            if differ:
                raise ValueError(f"level {level}: the publish fallbacks changed {differ}")
    print("publish checks passed" + ("" if has_bam else " (no BAM: this build lacks WITH_BAM)"))


if __name__ == "__main__":
    main()
