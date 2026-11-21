# Historical checkpoint-only GRCh38 benchmark

The default suite runs the existing HG002 L read set on 16 physical cores with BWA-MEM2's default chunk size. It runs original stock then candidate, followed by candidate then original stock. Each arm compares the complete ordered SAM with the same original stock oracle through EOF. Both executables receive the original stock command line, including `argv[0]`, so the comparison also covers `@PG`.

`target4_benchmark.json` records the AVX512BW stock executable, the host CPU sets and the qualified candidate settings. The candidate uses the mapped stride-8 text SA, mapped repeat-prefix annotation and reference sequence, packed input ownership, and checkpoint-only `BWAOPT_THP=cp`. The driver supplies the profile explicitly for candidate arms and starts stock with a clean benchmark environment. Both arms use the same uninstrumented timing and 50 ms memory sampling policy.

| Workload | Read pairs | Threads | Output | Purpose |
| --- | ---: | ---: | --- | --- |
| GRCh38 L | 3,975,198 | 16 physical | One file per arm | Paired stock/candidate wall time |
| GRCh38 L | 3,975,198 | 18 physical plus 14 SMT | One file | Complete SAM and memory qualification |
| Independent chr20 read set against GRCh38 | 11,518,296 | 16 physical | SAM pipe | Complete SAM and memory qualification |

## Run

Build from a clean checkout of the committed candidate source. The following commands use the existing workspace's compile lane and create a manifest for the actual AVX512BW executable.

```sh
workspace=/home/wxedward/bwa-opt
build_tmp="$workspace/tmp/target4-benchmark-build"
mkdir -p "$build_tmp"
flock "$workspace/tmp/post-fr5/compile.lock" \
  env TMPDIR="$build_tmp" TMP="$build_tmp" TEMP="$build_tmp" \
  taskset -c 158-161 nice -n 19 make -j4 CXX=g++-15 BWAOPT_NATIVE8=1 multi

candidate="$PWD/bwa-mem2.avx512bw"
manifest="$candidate.source.json"
source_commit=$(git rev-parse HEAD)
python3 -B - "$candidate" "$manifest" "$source_commit" <<'PY_MANIFEST'
import hashlib
import json
from pathlib import Path
import sys

elf, manifest = map(Path, sys.argv[1:3])
with elf.open("rb") as stream:
    digest = hashlib.file_digest(stream, "sha256").hexdigest()
with manifest.open("x") as stream:
    json.dump({"git_commit": sys.argv[3], "binary_sha256": digest}, stream, indent=2)
    stream.write("\n")
PY_MANIFEST
```

The original benchmark workspace provides the reference and index, paired FASTQs, stock SAM oracles, candidate sidecars, and locks. It also provides the canonical `bench/run_bwa.sh`, `bench/run_bwa.py`, and `bench/policy.py` revisions pinned in the profile. The scoped launcher uses the canonical Python runner and policy with storage changes for the bounded file reservation and chr20 comparator. The workspace and input paths have to agree with the original SAM headers.

```sh
output="$workspace/tmp/target4-benchmark-l16"
python3 -B bench/reproduce/target4/target4_benchmark.py \
  --workspace "$workspace" --candidate "$candidate" \
  --candidate-manifest "$manifest" --output "$output" --dry-run
```

Dry run is the default. It checks the executable identity, file availability, the archived SAM file identities and stock `@PG` command lines, CPU availability, and scoped runner compatibility. It prints the planned arms and resource limits. It takes no locks and opens no alignment output.

Pass `--execute` to run the planned suite in the fresh output directory. Pass `--suite matrix` to append L/32 and the independent chr20 checks using the same ELF. Keep each campaign output under the workspace's `tmp/` directory.

## Resources and evidence

Each arm takes the shared compile and light timing locks before the canonical runner takes the heavy lock. The first stock arm checks the archived L/16 oracle's recorded SHA-256 under that lock after the timed alignment and byte comparison. Under the heavy lock, the canonical policy checks the 150 GiB workspace limit, sufficient free disk, and at least 30 GiB MemAvailable. The scope enforces a 40 GiB per-process address-space limit. File-backed L runs reserve 4.125 GiB and permit a maximum 4 GiB file. The chr20 comparator reads the raw SAM stream directly and reserves 128 MiB for logs and receipts, with a 64 MiB per-file limit.

The driver records the plan and per-arm launch configuration, GNU time metrics, memory samples, logs, and complete SAM comparison. It removes a file-backed SAM after successful validation. A failed run retains diagnostics, and the canonical comparison preserves a differing file-backed SAM. For a stream mismatch, the comparison receipt records the comparator and mapper statuses. The campaign stops on the first failure.

`summary.json` includes each L/16 stock-to-candidate wall ratio and their median, plus the stock and candidate medians for index load, SMEM, suffix-array lookup and chaining, banded extension, SAM, residual, and wall time. The residual is the GNU elapsed time minus the five reported phase times. It is a derived value. The per-arm receipts include these phase times, RSS, sampled peak address space, and compared SAM bytes. Chr20 wall time includes streaming comparison effects and is recorded as qualification. The historical checkpoint candidate's recorded 4.0751749243× median came from wall pairs 166.94 → 40.60 s and 165.62 → 41.01 s. Preflight identifies that exact archived ELF by SHA-256. A rebuilt ELF has its own manifest and results.
