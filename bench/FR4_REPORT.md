# FR4: SA lookup tidy-up

Status: ACCEPTED by the bounded clean gate below; earlier measurements are retained as historical evidence.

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

## Bounded + clean gate

Decision: **PASS** under `codex-requests/FR4b-bound.md`. This is the current decision for the bounded implementation; the earlier gate and duplicate-controller results above are historical and contribute no measurements to it.

### Bound and regression tests

The per-thread duplicate-copy vector records at most 4,096 pairs (32 KiB of pair payload). It reserves that fixed bound on the first duplicate; subsequent requests after the bound use the normal LF walk. The row cache remains 64 KiB per thread, for at most 96 KiB of cache-plus-pair payload, plus vector/epoch metadata. The existing request arrays are unchanged. At the beginning of each call, oversized retained vector capacity is discarded defensively. A small internal scratch header exposes the same TLS state to the targeted tests without adding a runtime testing mode.

The expanded unit test passed every row of the 600,001-row tiny index, duplicate counts at 4,096/4,097/4,098 and 100,000, large-then-small/empty calls, injected oversized retained capacity, poisoned stale entries across forced epoch wrap, sequential tiny→chr21→tiny index calls with the same row but different expected coordinates, explicit distinct-row 19/20/21 active-slot boundaries, collisions, guards, cumulative counters, and 4,000 randomized calls across four threads. Size and retained capacity are checked after every call. Only the shrink test deliberately injects capacity above the bound.

Both the ordinary unit executable and the executable with UBSan instrumentation on the lookup implementation and test passed, using a 4 GiB address-space cap. The original unit oracle wrapper and `call_one_step` body are byte-identical to `c57c2c2`; synchronization comments were added beside both LF implementations. UBSan reported no runtime errors on these tests. This does not establish behavior for malformed indexes or inherited unsupported request sizes.

A fresh `make multi CC=gcc-15 CXX=g++-15 -j4` passed for SSE4.1, SSE4.2, AVX, AVX2, AVX512BW and the dispatcher. No FP or architecture flags changed. The ordered FMA instructions, registers and referenced constants match stock in `mem_approx_mapq_se` (5), `mem_pestat` (8) and `mem_pair` (1); hot per-slot SMEM helpers remain inlined.

To rerun the expanded unit executable (the new tests require two different indexes):

```sh
taskset -c 158-161 prlimit --as=4294967296 --core=0 -- \
  tmp/fr4/bounded-20261118T1930/sa_lookup_test \
  ref-small/tiny/t300k.fa ref-small/chr21.fa
```

### Fresh identity matrix

Every row below passed `bench/cmp_strict.sh` against its matching existing golden, excluding only `@PG`. These runs are independent of the timing pairs; all ten timing arms passed strict identity too. Non-golden SAMs were removed immediately after successful comparison.

| Set | Threads | K | Result | Wall (s) | RSS (decimal GB) |
|---|---:|---|---|---:|---:|
| S | 16 | 100000000 | PASS | 7.15 | 17.767 |
| M | 16 | 100000000 | PASS | 24.62 | 19.878 |
| L | 16 | 100000000 | PASS | 79.61 | 20.042 |
| L | 8 | default | PASS | 151.22 | 19.391 |
| L | 16 | default | PASS | 80.65 | 21.681 |
| L | 32 | default | PASS | 59.92 | 26.236 |
| M | 8 | default | PASS | 42.99 | 19.294 |
| M | 16 | default | PASS | 25.90 | 20.802 |
| M | 32 | default | PASS | 21.72 | 23.307 |

Fresh chr21 cases, all PASS: `D0`, `D09`, `G50`, `isa-avx`, `isa-avx2`, `isa-avx512bw`, `isa-sse41`, `isa-sse42`, `len250-default`, `len250-scoring`, `len300-default`, `len300-scoring`. Each case regenerated both stock and candidate outputs; the peak monitored process-group RSS was 0.285 decimal GB. Tests used 2 threads on CPUs 162–163, fixed K=100000000, stock-z as oracle (the stock-z AVX2 boundary-fixed binary for AVX2), and the same synthetic read generator/options described above.

### Prespecified timing gate

One controller, guarded by a separate nonblocking controller lock and an exclusive start marker, ran five L/16T default-K pairs against `build/final/bwa-mem2.avx512bw`, with alternating order final→FR4, FR4→final, final→FR4, FR4→final, final→FR4. Every alignment used CPUs 46–48,53–55,60–62,67–69,74–77. The uniquely named experiment root is `tmp/fr4/bounded-20261118T1930/`; every run directory was fresh and no earlier run was reused. The controller held no outer heavy lock; the harness owned `tmp/heavy.lock` for each run.

The gate was recorded before any new timing run in `started.json`: median candidate/baseline MEM_SA ratio ≤0.88 AND median normalized ratio ≤0.88 AND median paired wall ratio ≤1.0. The normalized ratio is `(FR4 MEM_SA / FR4 SMEM) / (final MEM_SA / final SMEM)`. All five pairs are included. No implementation or acceptance threshold changed after measurements began. Timers below are seconds per thread; ratios are candidate/baseline.

| Pair / order | SA final | SA FR4 | SMEM final | SMEM FR4 | Raw SA ratio | Normalized ratio | Wall ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 / final→fr4 | 6.59 | 5.40 | 14.66 | 14.63 | 0.8194 | 0.8211 | 0.9860 |
| 2 / fr4→final | 6.67 | 5.41 | 14.97 | 14.58 | 0.8111 | 0.8328 | 0.9750 |
| 3 / final→fr4 | 6.51 | 5.46 | 14.44 | 14.80 | 0.8387 | 0.8183 | 0.9920 |
| 4 / fr4→final | 6.56 | 5.42 | 14.68 | 14.64 | 0.8262 | 0.8285 | 0.9825 |
| 5 / final→fr4 | 6.56 | 5.41 | 14.69 | 14.66 | 0.8247 | 0.8264 | 0.9883 |

Median paired reductions: raw MEM_SA **17.53%**, normalized MEM_SA/SMEM **17.36%**, wall **1.40%**. Gate result: **PASS**.

| Pair | Wall final / FR4 (s) | User CPU final / FR4 (s) | RSS final / FR4 (decimal GB) |
|---|---:|---:|---:|
| 1 | 81.63 / 80.49 | 1153.77 / 1133.56 | 21.654 / 21.664 |
| 2 | 81.99 / 79.94 | 1152.39 / 1134.08 | 21.674 / 21.668 |
| 3 | 81.10 / 80.45 | 1151.09 / 1135.83 | 21.628 / 21.679 |
| 4 | 81.80 / 80.37 | 1154.75 / 1136.13 | 21.659 / 21.657 |
| 5 | 81.40 / 80.45 | 1150.56 / 1135.78 | 21.668 / 21.707 |

Median arm wall times: final **81.63 s**, FR4 **80.45 s**.

| Pair | Final alignment start (UTC) | FR4 alignment start (UTC) |
|---|---|---|
| 1 | 2026-11-18T19:46:56.827734+00:00 | 2026-11-18T19:48:40.504616+00:00 |
| 2 | 2026-11-18T19:52:04.675728+00:00 | 2026-11-18T19:50:22.871002+00:00 |
| 3 | 2026-11-18T19:53:48.644152+00:00 | 2026-11-18T19:55:31.624662+00:00 |
| 4 | 2026-11-18T19:58:56.251424+00:00 | 2026-11-18T19:57:14.060860+00:00 |
| 5 | 2026-11-18T20:00:39.952503+00:00 | 2026-11-18T20:02:23.165034+00:00 |

### Evidence and resources

The final audit passed all 19 fresh GRCh38 records and 12 fresh chr21 cases, including exact run sequence, nonoverlapping alignment intervals, strict identity, binary/source hashes, timer/log consistency, cleanup, recalculated paired ratios, frozen oracles, ordinary/UBSan units, and FMA evidence. Minimum admission MemAvailable was 132.03 GiB; maximum GRCh38 RSS was 26.236 decimal GB. L/8T default-K RSS was 19.391 decimal GB, below 29.6 GB. Total harness heavy-lock wait was 201.03 s.

All GRCh38 alignments used `bench/run_bwa.sh`, `BWAOPT_CAP=rlimit` (40 GiB address-space cap), the harness-owned shared lock, and MemAvailable ≥30 GiB at start. THP remained off by default in both arms. Builds used nice 19, four jobs, CPUs 158–161 and TMPDIR=`/home/wxedward/bwa-opt/tmp/fr4`. All task writes stayed under the workspace. Lightweight file inspection/edit commands were not explicitly CPU-pinned; all compiles, unit tests, code-generation audits and alignments used permitted CPUs.

Evidence under `tmp/fr4/bounded-20261118T1930/`: `controller.py`, `started.json`, `progress.log`, `runs/*/{metrics.json,identity.json,bwa.stderr.log,time.txt}`, `pairs.json`, `gate.json`, `small/`, `small-progress.log`, `unit.log`, `ubsan-unit.log`, `build-multi-final.log`, `codegen-audit.log`, `oracle-frozen.txt`, `source.patch`, `sa_row_cache.h`, `verify.py`, `verification.json`, and `final-verification.log`. Immutable candidate binaries and source/hash manifests are in `build/fr4-bounded-20261118T1930/`. The branch retains the bounded implementation for review; nothing was merged into `opt`.
