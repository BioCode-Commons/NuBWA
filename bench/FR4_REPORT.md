# FR4: SA lookup tidy-up

Status: BLOCKED, not accepted for merge. The full golden matrix and paired timing gates could not finish because the shared heavy lock remained occupied for about twenty minutes after the first M pair. Its holder is outside the visible sandbox PID namespace. No active workspace alignment logs were updating during the wait. The waiting controller was stopped; no alignment was interrupted.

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

### Golden identity matrix

All comparisons use `bench/cmp_strict.sh`, excluding only `@PG`. The harness automatically selects the corresponding golden and stops on any difference.

| Set | Threads | K | Run | Result |
|---|---:|---|---|---|
| S | 4 | 100000000 | `id-K-S-t4` | PASS |
| M | 4 | 100000000 | `time-M-1-fr4` | PASS |
| L | 16 | 100000000 | `id-K-L-t16` | PENDING |
| L | 8 | default | `id-def-L-t8` | PENDING |
| L | 16 | default | `time-L-1-fr4` | PENDING |
| L | 32 | default | `id-def-L-t32` | PENDING |
| M | 8 | default | `id-def-M-t8` | PENDING |
| M | 16 | default | `id-def-M-t16` | PENDING |
| M | 32 | default | `id-def-M-t32` | PENDING |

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

Chr21 uses 2 threads on CPUs 162–163, fixed K=100000000, stock-z as the oracle (the stock-z AVX2 boundary-fixed build for AVX2). Other ISA builds are compared directly to stock-z AVX512BW. The 250/300 bp datasets contain 3,000 simulated pairs each, including substitutions and N bases. Altered scoring is `-A 2 -B 8 -O 12,12 -E 2,2`. Option cases also cover `-D 0`, `-D 0.9`, and `-G 50`. All 12 cases passed (24 alignments); maximum monitored process-group RSS was 0.287 decimal GB, below the 4 GB limit. These small-reference runs used CPUs 162–163 and did not require the GRCh38 lock. Logs: `tmp/fr4/small/`.

## Interleaved timing gates

Five M/4T pairs (CPUs 158–161, fixed K=100000000), then three L/16T pairs (CPUs 46–48,53–55,60–62,67–69,74–77, default K), as specified by FR4-sal.md. Arms alternate order by pair. Each run holds the shared heavy lock; the first pair retained it across both arms. All completed timing runs also passed strict golden identity. Ratios below are candidate/baseline, so lower is better. Timers are seconds per thread.

The task gate requests ≥12% lower MEM_SA (or SAL), with <8% a kill. The plan additionally specifies the same-run MEM_SA/SMEM ratio for these memory-bound stages. Both are reported; normalization is `(candidate MEM_SA / candidate SMEM) / (baseline MEM_SA / baseline SMEM)`.

### M

| Pair / order | MEM_SA base | MEM_SA FR4 | SMEM base | SMEM FR4 | SA ratio | Normalized ratio | SAL ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 / final→FR4 | 7.30 | 7.01 | 16.83 | 19.53 | 0.9603 | 0.8275 | 1.0127 |

Median paired reduction: MEM_SA **3.97%**; normalized **17.25%**; SAL **-1.27%**.

### L

| Pair / order | MEM_SA base | MEM_SA FR4 | SMEM base | SMEM FR4 | SA ratio | Normalized ratio | SAL ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
### Wall, user CPU, and RSS

| Pair | Wall base / FR4 (s) | User CPU base / FR4 (s) | RSS base / FR4 (decimal GB) |
|---|---:|---:|---:|
| M 1 | 111.77 / 99.70 | 291.80 / 292.04 | 19.75 / 19.88 |

## Remaining work

After the shared lock becomes available, resume from the workspace root with `TMPDIR=/home/wxedward/bwa-opt/tmp/fr4 taskset -c 158-161 python3 tmp/fr4/run.py >> tmp/fr4/progress.log 2>&1`. The controller reuses only completed strict-identical runs and stops on any difference or a sub-8% raw/normalized lookup gain. Four M pairs, all three L pairs, and seven golden-matrix configurations remain. A completed gate below 12% is not a pass. Regenerate this report with `python3 tmp/fr4/report.py`, update its status from the final evidence, and record the validation result. The first pair alone cannot establish acceptance or rejection.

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
