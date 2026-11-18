# FR4: SA lookup tidy-up

Status: NOT ACCEPTED: a completed timing gate did not meet the 12% pass threshold.

Base: `opt` at `7418c7b`; worktree `wt/fr4`, branch `fr4`. Comparator: `build/final/bwa-mem2.avx512bw` (source `86c0a58`, source-identical to the base).

## Changes

- Defer a newly reached sampled-SA read until the next interleaving round, prefetching both sample arrays first.
- Select the BWT symbol from the one-hot bits without a data-dependent symbol branch; retain the sentinel branch and its zero result.
- Reuse coordinates for repeated rows within a call through a 4096-slot, 64 KiB per-thread cache. Full row equality protects collisions; replacement only causes an extra walk. Epochs isolate calls and clear safely on wrap. Copies refer to completed original output slots, preserve order, and leave both requested-coordinate counters unchanged.

The duplicate-copy vector retains capacity per thread. No FP/architecture flags, FNCOL0 behavior, or index format changed.

## Verification

- Unit test `test/sa_lookup_test.cpp`: all 600,001 rows of `ref-small/tiny/t300k.fa`, empty inputs, sampled rows, checkpoint boundaries, sentinel and walks into it, 19/20/21-way batching boundaries, 10,000 identical rows, forced cache collisions, output guards, cumulative counters, and 4,000 deterministic randomized calls across four concurrent callers. Oracle: the unchanged `call_one_step` used by the original prefetch path. PASS (`tmp/fr4/unit.log`).
- `make multi CC=gcc-15 CXX=g++-15 -j4`: SSE4.1, SSE4.2, AVX, AVX2, AVX512BW and dispatcher PASS (`tmp/fr4/build-multi.log`).
- W1 FMA audit against stock: ordered FMA instructions, registers, and referenced constants match in `mem_approx_mapq_se` (5), `mem_pestat` (8), `mem_pair` (1). Hot per-slot SMEM helpers remain inlined. PASS (`tmp/fr4/codegen-audit.log`).

- Final continuation audit: all 24 planned GRCh38 runs passed strict identity. Binary hashes, resource settings, paired commands and CPU sets, timer/log consistency, SAM cleanup, 12 chr21 cases, unit evidence, and FMA evidence passed `tmp/fr4/verify_results.py`; output: `tmp/fr4/final-verification.log`. Both existing controllers completed.

### Golden identity matrix

All comparisons use `bench/cmp_strict.sh`, excluding only `@PG`. The harness automatically selects the corresponding golden and stops on any difference. The S/1T check explicitly selects `bench/golden/K1e8/S.t1.sam` through `BWAOPT_GOLDEN`.

| Set | Threads | K | Run | Result | RSS (decimal GB) |
|---|---:|---|---|---|---:|
| S | 1 | 100000000 | `id-K-S-t1` | PASS | 17.651 |
| S | 4 | 100000000 | `id-K-S-t4` | PASS | 17.735 |
| M | 4 | 100000000 | `time-M-1-fr4` | PASS | 19.881 |
| L | 16 | 100000000 | `id-K-L-t16` | PASS | 20.044 |
| L | 8 | default | `id-def-L-t8` | PASS | 19.410 |
| L | 16 | default | `time-L-1-fr4` | PASS | 21.694 |
| L | 32 | default | `id-def-L-t32` | PASS | 26.087 |
| M | 8 | default | `id-def-M-t8` | PASS | 19.310 |
| M | 16 | default | `id-def-M-t16` | PASS | 20.752 |
| M | 32 | default | `id-def-M-t32` | PASS | 23.298 |

### Chr21 checks

| Case | Result |
|---|---|
| `D0` | PASS |
| `D09` | PASS |
| `G50` | PASS |
| `isa-avx` | PASS |
| `isa-avx2` | PASS |
| `isa-avx512bw` | PASS |
| `isa-sse41` | PASS |
| `isa-sse42` | PASS |
| `len250-default` | PASS |
| `len250-scoring` | PASS |
| `len300-default` | PASS |
| `len300-scoring` | PASS |

Chr21 uses 2 threads on CPUs 162–163, fixed K=100000000, stock-z as the oracle (the stock-z AVX2 boundary-fixed build for AVX2). Other ISA builds are compared directly to stock-z AVX512BW. The 250/300 bp datasets contain 3,000 simulated pairs each, including substitutions and N bases. Altered scoring is `-A 2 -B 8 -O 12,12 -E 2,2`. Option cases also cover `-D 0`, `-D 0.9`, and `-G 50`. All 12 cases passed; maximum monitored process-group RSS was 0.281 decimal GB, below the 4 GB limit. These small-reference runs used CPUs 162–163 and did not require the GRCh38 lock. Logs: `tmp/fr4/small/`.

The final audit found that a duplicate small-test controller had overwritten the SSE4.1 comparison with a missing-SAM error (comparator exit 2; no alignment difference was established). That error and its launcher log are preserved in `tmp/fr4/duplicate-runs/small-sse41-harness-error/`. An isolated recheck against the existing stock-z AVX512BW oracle passed strict identity; logs and the successful comparison are in `tmp/fr4/small-recheck/`, and its SAMs were deleted. The successful comparison also replaces the stale primary SSE4.1 identity JSON.

## Interleaved timing gates

Five M/4T pairs (CPUs 158–161, fixed K=100000000), then three L/16T pairs (CPUs 46–48,53–55,60–62,67–69,74–77, default K), as specified by FR4-sal.md. The controller schedules alternating arm order; the table reports actual order by retained measurement timestamps because already queued duplicates can change it. The harness owns the shared heavy lock; this continuation adds no outer flock. Pair 1 was retained from the morning measurements; subsequent runs resumed after the orphaned launcher was cleared at about 17:45 UTC. Other tasks may run between paired arms. All completed timing runs also passed strict golden identity. Ratios below are candidate/baseline, so lower is better. Timers are seconds per thread.

The task gate requests ≥12% lower MEM_SA (or SAL), with <8% a kill. The plan additionally specifies the same-run MEM_SA/SMEM ratio for these memory-bound stages. Both are reported; normalization is `(candidate MEM_SA / candidate SMEM) / (baseline MEM_SA / baseline SMEM)`.

### M

| Pair / order | MEM_SA base | MEM_SA FR4 | SMEM base | SMEM FR4 | SA ratio | Normalized ratio | SAL ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 / final→FR4 | 7.30 | 7.01 | 16.83 | 19.53 | 0.9603 | 0.8275 | 1.0127 |
| 2 / FR4→final | 6.36 | 5.83 | 14.27 | 15.92 | 0.9167 | 0.8217 | 0.9928 |
| 3 / FR4→final | 8.54 | 5.52 | 19.27 | 14.97 | 0.6464 | 0.8320 | 0.6980 |
| 4 / final→FR4 | 7.31 | 5.84 | 16.54 | 15.82 | 0.7989 | 0.8353 | 0.8704 |
| 5 / FR4→final | 6.40 | 6.37 | 14.36 | 17.39 | 0.9953 | 0.8219 | 1.0711 |

Median paired reduction: MEM_SA **8.33%**; normalized **17.25%**; SAL **0.72%**.

### L

| Pair / order | MEM_SA base | MEM_SA FR4 | SMEM base | SMEM FR4 | SA ratio | Normalized ratio | SAL ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 / FR4→final | 6.52 | 5.44 | 14.60 | 14.81 | 0.8344 | 0.8225 | 0.9070 |
| 2 / final→FR4 | 6.49 | 5.40 | 14.46 | 14.78 | 0.8320 | 0.8140 | 0.9039 |
| 3 / FR4→final | 6.64 | 5.31 | 14.97 | 14.44 | 0.7997 | 0.8291 | 0.8715 |

Median paired reduction: MEM_SA **16.80%**; normalized **17.75%**; SAL **9.61%**.

### Wall, user CPU, and RSS

| Pair | Wall base / FR4 (s) | User CPU base / FR4 (s) | RSS base / FR4 (decimal GB) |
|---|---:|---:|---:|
| M 1 | 111.77 / 99.70 | 291.80 / 292.04 | 19.75 / 19.88 |
| M 2 | 82.04 / 82.78 | 288.00 / 284.66 | 19.73 / 19.80 |
| M 3 | 93.28 / 80.05 | 289.08 / 283.34 | 19.94 / 19.74 |
| M 4 | 84.79 / 82.62 | 289.07 / 284.94 | 19.81 / 19.78 |
| M 5 | 80.96 / 85.63 | 288.59 / 288.33 | 19.74 / 19.81 |
| L 1 | 81.63 / 81.15 | 1153.65 / 1138.82 | 21.69 / 21.69 |
| L 2 | 81.41 / 80.73 | 1151.56 / 1137.79 | 21.68 / 21.64 |
| L 3 | 82.05 / 80.27 | 1154.40 / 1133.31 | 21.74 / 21.70 |

### Measurement timestamps

| Pair | Baseline alignment start (UTC) | FR4 alignment start (UTC) |
|---|---|---|
| M 1 | 2026-11-18T09:23:25.433315+00:00 | 2026-11-18T09:25:24.066689+00:00 |
| M 2 | 2026-11-18T17:50:35.361531+00:00 | 2026-11-18T17:45:05.573690+00:00 |
| M 3 | 2026-11-18T18:05:58.786922+00:00 | 2026-11-18T17:56:54.437450+00:00 |
| M 4 | 2026-11-18T18:11:59.038526+00:00 | 2026-11-18T18:15:01.338987+00:00 |
| M 5 | 2026-11-18T18:29:18.657375+00:00 | 2026-11-18T18:26:17.308657+00:00 |
| L 1 | 2026-11-18T18:35:47.297583+00:00 | 2026-11-18T18:33:18.773833+00:00 |
| L 2 | 2026-11-18T18:39:44.891804+00:00 | 2026-11-18T18:41:27.813900+00:00 |
| L 3 | 2026-11-18T18:47:03.363556+00:00 | 2026-11-18T18:45:21.612703+00:00 |

Two controllers left from the earlier session were observed during continuation. Already queued duplicate runs can replace a directory's completed metrics. The tables consistently use the last completed metrics in each named run directory. Observed completed versions are archived in `tmp/fr4/completed-records/`. The first M-pair-2 baseline completion (MEM_SA 6.58, SMEM 14.85, wall 85.45 s) is separately preserved in `tmp/fr4/duplicate-runs/time-M-2-final-first/`; its replacement has MEM_SA 6.36, SMEM 14.27, wall 82.04 s. Both passed strict identity. This continuation launched no duplicate controller.

Duplicate sensitivity (M): using the earliest observed successful completion of every planned arm instead gives median MEM_SA reduction **13.62%**, normalized **17.04%**.

Duplicate sensitivity (L): using the earliest observed successful completion of every planned arm instead gives median MEM_SA reduction **17.95%**, normalized **18.06%**.

L/8T default-K RSS: **19.410 decimal GB**, versus the 29.6 GB target.

## Gate decision

NOT ACCEPTED: a completed timing gate did not meet the 12% pass threshold.

An unqualified pass here requires the task's ≥12% raw MEM_SA (or SAL) reduction and the plan's ≥12% MEM_SA/SMEM reduction for both M screening and L confirmation. M's retained raw median misses that pass threshold; its normalized gate passes. L's raw and normalized gates pass. No completed gate crosses the <8% kill threshold. The report therefore retains a conservative not-accepted result instead of treating the normalized improvement alone as acceptance.

A complete M gate below the kill threshold stops the controller before L and remaining identity configurations, as required by the common stop rule. A completed gate between 8% and 12% is not a pass. No implementation tuning was added during continuation.

## Resources and reproduction

All GRCh38 runs used `bench/run_bwa.sh`, `BWAOPT_CAP=rlimit` (40 GiB address-space cap), `tmp/heavy.lock`, and a fresh MemAvailable ≥30 GiB admission check. Both arms used the same CPU set, thread count, input, K, and default environment; THP remained off by default. Compiles used nice 19, at most four jobs, CPUs 158–161, and TMPDIR=`/home/wxedward/bwa-opt/tmp/fr4`. Successful SAMs were deleted immediately after strict checks.

Workspace-relative evidence: `tmp/fr4/run.py` (paired runs and golden matrix), `tmp/fr4/progress.log`, `tmp/fr4/runs/*/{metrics.json,identity.json,bwa.stderr.log,time.txt}`, `tmp/fr4/small.py`, and `build/fr4/bwa-mem2.avx512bw.source.json`. Candidate binaries for all ISAs are in `build/fr4/`.

Unit reproduction, from `wt/fr4` after an AVX512BW build:

```sh
TMPDIR=/home/wxedward/bwa-opt/tmp/fr4 taskset -c 158-161 nice -n 19 \
  g++-15 -std=c++17 -O2 -mavx512bw -Isrc test/sa_lookup_test.cpp \
  -L. -lbwa -Lext/safestringlib -lsafestring -lz -lpthread -lm \
  -o /home/wxedward/bwa-opt/tmp/fr4/sa_lookup_test
taskset -c 158-161 prlimit --as=4294967296 -- \
  /home/wxedward/bwa-opt/tmp/fr4/sa_lookup_test \
  /home/wxedward/bwa-opt/ref-small/tiny/t300k.fa
```
