# P1d merge onto m2

Branch `p1-merge`, worktree `wt/p1-merge`, merges `p1-on-m1` (ce3c826) into m2 (4dd1d79). Source merge commit: `1b8deeb`. `opt` was not edited or merged into by this task.

## Merge scope

Retained B2 parallel pread/first-touch loading, THP disabled by default (`BWAOPT_THP=1` opts in), nonfatal advice, B3 SAL prefetch precedence fixes, checked persistent SA coordinates and seed-sort scratch, padded profiling rows for MAX_THREADS=256, the thread cap, generated header dependencies, the harness fixes and unit tests. The znver4/LTO/FP flag changes remain reverted.

Dropped P1 persistent BSW objects and SoA buffers: `bandedSWA.cpp` and `bandedSWA.h` are byte-identical to m2, and `mem_chain2aln_across_reads_V2` still constructs its local BSW objects. P1 mate-SW ownership was dropped; m2 p5-sam retains its exact thread-local kswv creation, sizing and lifetime code. Only worker-index profiling plumbing changes in `bwamem_pair.cpp`. P1 reuse tests now exercise retained scratch buffers only; P5 supplies the mate-SW regression coverage. P5 common test globals use the padded tprof_row layout.

PLAN FNCOL0 adoption was read and respected. This integration does not change BSW semantics or take over p5-bsw work. Tests and comparisons below use the existing specified goldens, reproduced by the adopted stock-z reference.

## Build and tests

Clean AVX-512 build and `make multi CC=gcc-15 CXX=g++-15` passed. All five ISA binaries and dispatcher were produced. Builds use nice -n 19, make -j4 on CPUs 158–161, GCC/G++ 15, stock FP flags. A header-touch dry run confirmed `macro.h` rebuilds `pipeio.o`.

All 22 harness tests passed. P1 loader tests passed with THP disabled, enabled and unset, including unsupported/failed advice and short reads. Checked multi-doubling growth, seed preservation, small-final-block reuse, independent worker scratch, overflow rejection, thread cap and debug profiling assertions passed. All four quick plain P5 tests passed: sort equivalence, rescue utilities, deduplication and kswv equivalence. ASan was omitted because its virtual-address reservation conflicts with the mandatory 40 GiB RLIMIT_AS cap.

## Strict identity

Gate: unchanged `bench/cmp_strict.sh`, ordered byte comparison excluding only @PG. All six identity checks and every A/B run passed. All 12 non-golden SAMs were deleted after acceptance.

| Check | Result | Wall (s) | RSS (GiB) |
|---|---|---:|---:|
| identity-L-t16-K1e8 | PASS | 106.07 | 18.75 |
| identity-L-t32-K1e8 | PASS | 71.10 | 18.81 |
| identity-L-t16-defaultK | PASS | 102.76 | 20.23 |
| identity-L-t8-defaultK | PASS | 232.80 | 18.31 |
| identity-S-t16-K1e8 | PASS | 8.70 | 16.58 |
| identity-M-t16-K1e8 | PASS | 36.40 | 18.75 |

The L/8T default-K identity run also supplies the requested one-run RSS check.

## Interleaved A/B

L, 16T, `-K 100000000`, THP disabled, order A,B,A,B,A,B. A is a saved copy of the requested `build/opt-m2/bwa-mem2.avx512bw`; B is the clean P1 merge AVX-512 binary. Both use CPUS16 (`46-48,53-55,60-62,67-69,74-77`). 32T uses CPUS32 (`46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-159`), including SMT siblings; no SMT gain is counted as an optimization.

Entries are median (min–max), seconds except RSS in GiB. PROCESS includes compute and read/SAM I/O. SMEM, SAL and BSW are native per-worker average timers; SAL includes MEM_SA and SAM is WORKER_SAM. Timers overlap pipeline work and do not sum to wall. Load sums FMI and reference I/O timers. Wall excludes lock wait and strict comparison.

| Arm | Wall | PROCESS | Load | Sys | RSS |
|---|---:|---:|---:|---:|---:|
| A | 122.79 (122.74–133.05) | 107.63 (107.62–117.89) | 11.92 (11.91–11.94) | 22.00 (21.93–22.49) | 19.11 (19.09–19.38) |
| B | 113.13 (97.45–120.50) | 108.21 (92.53–115.38) | 1.73 (1.71–1.87) | 24.98 (24.78–25.67) | 18.83 (18.66–19.05) |


| Arm | SMEM | SAL | BSW | SAM |
|---|---:|---:|---:|---:|
| A | 18.69 (17.68–21.83) | 13.07 (12.72–14.92) | 35.34 (34.47–37.54) | 31.74 (31.07–32.08) |
| B | 17.53 (15.37–20.41) | 12.77 (11.45–14.39) | 36.54 (29.05–38.12) | 31.21 (27.89–31.27) |


| Metric | B median change vs A | Paired min–max change |
|---|---:|---:|
| Wall | -7.87% | -20.60% to -7.87% |
| PROCESS | +0.54% | -14.02% to +0.54% |
| Load | -85.49% | -85.64% to -84.34% |
| Sys | +13.55% | +10.18% to +16.68% |
| SMEM | -6.21% | -17.76% to -0.85% |
| SAL | -2.30% | -12.39% to +0.39% |
| BSW | +3.40% | -15.72% to +3.40% |
| SAM | -1.67% | -10.23% to -1.67% |
| RSS | -1.45% | -2.37% to -1.32% |

Median wall changes -7.87%, while loading changes -85.49%. All three paired wall changes favor B and the observed wall ranges do not overlap. PROCESS changes +0.54% at the median; paired changes span both signs. These runs show a consistent loading reduction and a bundle wall-time gain, without establishing a consistent compute improvement. B's wide wall range (97.45–120.50 s) limits precision about the size of the gain.

Negative timing changes mean faster; negative RSS means less memory. These measurements assess the retained bundle and do not isolate B2/B3/scratch/profiling contributions or establish formal G1 approval.

## Resource and evidence audit

All 12 recorded alignment intervals are sequential. Minimum recorded admission MemAvailable across builds/tests/alignments was 115.91 GiB (required ≥30); maximum alignment RSS was 20.23 GiB. Every heavy build, unit test and alignment used the shared blocking `tmp/heavy.lock`, harness resource controls and BWAOPT_CAP=rlimit with a 40 GiB per-process address-space cap. Alignment lock waits total 1042.08 s; build/test waits are additional and are excluded from timings. Other agents' lock ownership was respected. All writes and temporary files stayed under `/home/wxedward/bwa-opt`; no /tmp use.

Resource exception: the initial read-only task/plan/report cat and pwd/AGENTS discovery were unpinned. This was disclosed before heavy work; all subsequent shell commands were pinned to permitted CPUs. Full resource compliance is not claimed.

RLIMIT_AS is a per-process cap. MemAvailable admission screening is not a memory reservation. The workload inherits the held lock fd through nested capped children.

Evidence: `bench/results/p1d/` contains source-audit.json, source.patch, the A/B binaries and source manifests, build/test/multi/dependency logs, admission.jsonl, per-run stderr/time/metrics/identity/preflight logs, and final-verification.json. Driver: `bench/p1d_run.py`; audit/report generator: `bench/p1d_report.py`; execution log: `bench/p1d-execution.log`. Commits use the configured wxEdward identity and contain no AI trailers.
