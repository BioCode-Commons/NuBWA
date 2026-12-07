#!/usr/bin/env python3
"""Sidecars bind to the index by identity, or else by content (src/index_binding.h), on the example reference.

- Index and sidecars (text-SA, repeat-prefix, cross-witness, FM core, full SA) are built in A; runs from A use
  every sidecar without a content check.
- The index and the sidecars are copied with plain cp to B (new inodes and change times). With a fresh binding
  cache, runs from B use the same sidecars after one content check per sidecar, and the SAM (without @PG) is
  that of A. The next run from B is served from the cache.
- Cache entries that are group-writable, or a cache directory that is group-writable, are not trusted: the
  contents are checked again. NUBWA_BINDING_CACHE=0 checks them every time.
- An FM core sidecar converted to the old identity-only version is used in A but not in B, with a hint.
- A byte of INDEX.pac or INDEX.ann changed in B, sizes kept: the sidecars bound to that file are not used, and
  the SAM equals the plain executable's SAM for the changed index.
Scratch goes under TMPDIR, which the runner sets.
"""

import argparse
import os
from pathlib import Path
import shutil
import stat
import subprocess
import tempfile
import zlib

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"
EXAMPLE = ROOT / "example"

USED = {
    "text-sa": b"[text-sa] rows=",
    "repeat-prefix": b"[REPEAT-PREFIX] enabled ",
    "repeat-prefix-mmap": b"[REPEAT-PREFIX-MAP] storage=mmap",
    "cross-witness": b"[CROSS-WITNESS] binding=verified",
    "fm-core": b"[fm-core] storage=shared",
    "pac-bound": b"[REF0123] storage=pac-bound",
    "full-sa": b"[full-locate-mmap] storage=shared",
}
BINDING = b"[index-binding] "


def without_pg(sam):
    return b"".join(line for line in sam.splitlines(keepends=True) if not line.startswith(b"@PG\t"))


def used(stderr):
    return {name for name, marker in USED.items() if marker in stderr}


def binding_lines(stderr):
    return [line for line in stderr.splitlines() if line.startswith(BINDING)]


class Runner:
    def __init__(self, mapper, env, reads):
        self.mapper = mapper
        self.env = env
        self.reads = reads

    def stock(self, prefix):
        """The plain executable: no launcher, no sidecars."""
        result = subprocess.run([self.mapper, "mem", "-t", "2", "-K", "100000", str(prefix), *self.reads],
                                env=self.env, check=True, capture_output=True, timeout=600)
        return without_pg(result.stdout)

    def launch(self, name, prefix, sidecars, cache, full_sa=None, optional=False, fm_core=None):
        extra = {"NUBWA_BIN": str(self.mapper), "NUBWA_SIDECARS": str(sidecars),
                 "NUBWA_BINDING_CACHE": str(cache), "NUBWA_FULL_SA": str(full_sa) if full_sa else "0"}
        if fm_core:
            extra["NUBWA_FM_CORE"] = str(fm_core)
        if optional:
            extra["BWAOPT_FULL_INDEX_OPTIONAL"] = "1"
        result = subprocess.run([TOOLS / "nubwa", "mem", "-t", "2", "-K", "100000", str(prefix), *self.reads],
                                env=self.env | extra, capture_output=True, timeout=600)
        if result.returncode:
            raise ValueError(f"{name}: exit {result.returncode}: {result.stderr[-3000:].decode()}")
        lines = binding_lines(result.stderr)
        if len(lines) != len(set(lines)):
            raise ValueError(f"{name}: an [index-binding] line was printed twice: {lines}")
        return without_pg(result.stdout), used(result.stderr), lines, result.stderr


def check(condition, message):
    if not condition:
        raise ValueError(message)


def flip_byte(path, offset):
    data = bytearray(path.read_bytes())
    data[offset] ^= 1
    mode = path.stat().st_mode
    path.chmod(0o644)
    path.write_bytes(bytes(data))   # same size, new content
    path.chmod(stat.S_IMODE(mode))


def legacy_fm_core(core, output):
    """Rewrites a version-2 FM core sidecar as version 1 (identity only, no checksums of the index files)."""
    data = bytearray(core.read_bytes())
    check(int.from_bytes(data[8:12], "little") == 2 and int.from_bytes(data[12:16], "little") == 328,
          "unexpected FM core header")
    header = bytearray(data[:304])
    header[8:12] = (1).to_bytes(4, "little")
    header[12:16] = (312).to_bytes(4, "little")
    header += bytes(4)
    header += zlib.crc32(bytes(header)).to_bytes(4, "little")
    data[:328] = header + bytes(16)
    output.write_bytes(bytes(data))
    output.chmod(0o444)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mapper", type=Path)
    args = parser.parse_args()
    mapper = args.mapper.resolve(strict=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith(("BWAOPT_", "BWA_IO_", "NUBWA_"))}
    reads = [str(EXAMPLE / "R1.fq"), str(EXAMPLE / "R2.fq")]
    run = Runner(mapper, env, reads)
    with tempfile.TemporaryDirectory(prefix="nubwa-binding-", dir=os.environ.get("TMPDIR")) as directory:
        work = Path(directory)
        a, b = work / "A", work / "B"
        a.mkdir()
        prefix_a, prefix_b = a / "ref.fa", b / "ref.fa"
        shutil.copyfile(EXAMPLE / "ref.fa", prefix_a)
        subprocess.run([mapper, "index", prefix_a], env=env, check=True, capture_output=True)
        build_env = env | {"NUBWA_BIN": str(mapper), "NUBWA_BINDING_CACHE": str(work / "cache-build")}
        (work / "scratch").mkdir()
        subprocess.run([TOOLS / "nubwa", "prepare", prefix_a, a / "sidecars", work / "scratch", "67108864", "2"],
                       env=build_env, check=True, capture_output=True)
        full_a = a / "ref.fa.full-sa"
        subprocess.run([TOOLS / "nubwa-full-index", prefix_a, full_a, "--seed-table-k", "10"], env=build_env,
                       check=True, capture_output=True)
        full_a.chmod(0o444)
        check(any((work / "cache-build").iterdir()), "the builders did not record the index checksums")
        stock = run.stock(prefix_a)

        # A: every sidecar by identity. The cross-witness route exists only in the AVX-512BW executable.
        sam_a, used_a, lines, stderr_a = run.launch("A", prefix_a, a / "sidecars", work / "cache-a")
        bound = ("text-sa", "repeat-prefix", "fm-core") + \
            (("cross-witness",) if b"Executing in AVX512 mode" in stderr_a else ())
        for name in bound:
            check(name in used_a, f"A: {name} was not used")
        check(not lines, f"A: unexpected content check: {lines}")
        check(sam_a == stock, "A: SAM differs from the plain executable")
        full_sam_a, full_used_a, lines, _ = run.launch("A full-sa", prefix_a, a / "sidecars", work / "cache-a",
                                                       full_sa=full_a)
        check("full-sa" in full_used_a and not lines, "A: the full suffix-array image was not used by identity")
        check(full_sam_a == stock, "A full-sa: SAM differs")
        print(f"PASS A uses {sorted(used_a | full_used_a)} by identity")

        # B: plain cp of the index files and the sidecars.
        b.mkdir()
        for path in sorted(a.glob("ref.fa*")):
            subprocess.run(["cp", path, b / path.name], check=True)
        subprocess.run(["cp", "-r", a / "sidecars", b / "sidecars"], check=True)
        full_b = b / "ref.fa.full-sa"
        for name in ("ref.fa.bwt.2bit.64", "ref.fa.pac", "ref.fa.0123"):
            check((a / name).stat().st_ino != (b / name).stat().st_ino, "cp kept the inode")
        cache = work / "cache-b"
        sam_b, used_b, lines, _ = run.launch("B first", prefix_b, b / "sidecars", cache)
        check(used_b == used_a, f"B first: sidecars {sorted(used_b)} differ from A {sorted(used_a)}")
        check(sam_b == sam_a, "B first: SAM differs from A")
        labels = {line.split(b":")[0] for line in lines}
        for name in bound:
            check(BINDING + name.encode() in labels, f"B first: no content check reported for {name}: {lines}")
        check(any(b"verified contents of" in line for line in lines), f"B first: nothing was checksummed: {lines}")
        check(not any(b"from cache" in line for line in lines), f"B first: fresh cache was used: {lines}")
        check(stat.S_IMODE(cache.stat().st_mode) == 0o700, "the cache directory is not 0700")
        entries = [path for path in cache.iterdir()]
        check(entries and all(stat.S_IMODE(path.stat().st_mode) == 0o400 for path in entries),
              "cache entries are missing or not 0400")
        check(not any(path.name.startswith(".") for path in entries), "a staged cache entry was left behind")
        for line in lines:
            print("  " + line.decode())
        print(f"PASS B (copied) uses the same sidecars after a content check, same SAM")

        sam_b, used_b, lines, _ = run.launch("B cached", prefix_b, b / "sidecars", cache)
        check(used_b == used_a and sam_b == sam_a, "B cached: sidecars or SAM differ")
        check(any(line.endswith(b"verified from cache") for line in lines) and
              all(line.endswith((b"verified from cache", b"verified earlier in this run")) for line in lines),
              f"B cached: not served from the cache: {lines}")
        print("PASS B again: verified from cache, no checksum computed")

        full_sam_b, full_used_b, lines, _ = run.launch("B full-sa", prefix_b, b / "sidecars", cache, full_sa=full_b)
        check(full_used_b == full_used_a and full_sam_b == sam_a, "B full-sa: sidecars or SAM differ")
        check(any(line.startswith(BINDING + b"full-sa:") and line.endswith(b"verified from cache") for line in lines),
              f"B full-sa: image not bound through the cache: {lines}")
        print("PASS B full suffix-array image bound by content (from cache)")

        # Untrusted cache entries and directory are ignored; NUBWA_BINDING_CACHE=0 disables the cache.
        for path in cache.iterdir():
            path.chmod(0o420)
        sam_b, used_b, lines, _ = run.launch("B group-writable entries", prefix_b, b / "sidecars", cache)
        check(used_b == used_a and sam_b == sam_a, "group-writable entries: sidecars or SAM differ")
        check(any(b"verified contents of" in line for line in lines) and not any(b"cache" in line for line in lines),
              f"group-writable cache entries were trusted: {lines}")
        check(all(stat.S_IMODE(path.stat().st_mode) == 0o400 for path in cache.iterdir()),
              "the untrusted entries were not replaced")
        cache.chmod(0o770)
        sam_b, used_b, lines, _ = run.launch("B group-writable directory", prefix_b, b / "sidecars", cache)
        check(used_b == used_a and sam_b == sam_a, "group-writable directory: sidecars or SAM differ")
        check(not any(b"cache" in line for line in lines), f"a group-writable cache directory was trusted: {lines}")
        cache.chmod(0o700)
        sam_b, used_b, lines, _ = run.launch("B cache off", prefix_b, b / "sidecars", "0")
        check(used_b == used_a and sam_b == sam_a, "cache off: sidecars or SAM differ")
        check(not any(b"cache" in line for line in lines), f"NUBWA_BINDING_CACHE=0 used a cache: {lines}")
        print("PASS untrusted cache entries and directory are ignored; NUBWA_BINDING_CACHE=0 disables the cache")

        # An old identity-only FM core sidecar works where its identity holds, and is refused with a hint after
        # a copy.
        legacy_a = work / "legacy-a.fm-core"
        legacy_fm_core(a / "sidecars" / "reference.fm-core", legacy_a)
        sam, used_now, lines, _ = run.launch("legacy A", prefix_a, a / "sidecars", cache, fm_core=legacy_a)
        check(used_now == used_a and sam == sam_a and not lines, f"legacy A: not used by identity: {lines}")
        legacy_b = work / "legacy-b.fm-core"
        subprocess.run(["cp", legacy_a, legacy_b], check=True)
        sam, used_now, lines, stderr = run.launch("legacy B", prefix_b, b / "sidecars", cache, fm_core=legacy_b)
        check("fm-core" not in used_now and sam == sam_a, "legacy B: an identity-only sidecar was used after a copy")
        check(b"[fm-core] not used: INDEX.bwt.2bit.64 changed since it was built" in stderr and
              any(line.startswith(BINDING + b"fm-core: ") and b"older version" in line for line in lines),
              f"legacy B: missing reason or rebuild hint: {lines}")
        print("PASS an identity-only (version 1) FM core sidecar is used in A, refused with a hint in B")

        # Changed contents, same sizes: the sidecars bound to the changed file are not used.
        # The cross-witness binding needs the text-SA or full-SA sidecar, which a changed file disables.
        for name, offset_of, expect_unused, expect_used in (
                ("ref.fa.pac", lambda data: len(data) // 2, {"text-sa", "fm-core", "full-sa"}, {"repeat-prefix"}),
                ("ref.fa.ann", lambda data: data.index(b" ref") + 1, {"text-sa", "full-sa"},
                 {"repeat-prefix", "fm-core"})):
            target = b / name
            original = target.read_bytes()
            flip_byte(target, offset_of(original))
            changed_stock = run.stock(prefix_b)
            check(changed_stock != stock, f"{name}: the changed byte does not change the plain executable's SAM")
            for full in (None, full_b):
                label = f"changed {name}" + (" full-sa" if full else "")
                sam, used_now, lines, stderr = run.launch(label, prefix_b, b / "sidecars", cache, full_sa=full,
                                                          optional=True)
                check(sam == changed_stock, f"{label}: SAM differs from the plain executable on the changed index")
                route = {"full-sa" if full else "text-sa", "fm-core"}
                unused = expect_unused & route
                check(not (used_now & unused), f"{label}: used {sorted(used_now & unused)} with changed contents")
                check(expect_used <= used_now, f"{label}: {sorted(expect_used - used_now)} not used")
                for sidecar in unused:
                    check(not any(line.startswith(BINDING + sidecar.encode() + b":") for line in lines),
                          f"{label}: {sidecar} reported as verified: {lines}")
            mode = target.stat().st_mode
            target.chmod(0o644)
            target.write_bytes(original)
            target.chmod(stat.S_IMODE(mode))
            print(f"PASS changed {name} (same size): {sorted(expect_unused)} not used, SAM equals the plain "
                  "executable's")
    print("index binding checks passed")


if __name__ == "__main__":
    main()
