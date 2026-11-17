# P1 mechanical optimization measurements

Times are seconds; RSS is GiB. SMEM, SAL, and BSW are per-worker averages; SAM is elapsed pool time. SAL includes MEM_SA. All measurements use L, the documented CPUS sets, and `-K 100000000`, except the explicitly labelled default-K check. Identity ignores only @PG and uses `cmp_sam.sh` against the supplied golden.

| Item | Identical? | Wall | PROCESS | SMEM | SAL | BSW | SAM | Load | Sys | RSS | Wall Δ vs stock median | PROCESS Δ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Stock 16T median | yes | 169.69 | 155.73 | 56.27 | 11.13 | 29.14 | 47.03 | 11.08 | 24.06 | 18.65 | — | — |
| B2 initial parallel reads | yes | 153.55 | 139.58 | 40.43 | 9.50 | 30.01 | 46.65 | 12.07 | 103.58 | 18.63 | -9.51% | -10.37% |
| B2 + parallel first touch | yes | 140.78 | 136.53 | 40.63 | 9.42 | 29.11 | 46.48 | 3.09 | 35.07 | 18.68 | -17.04% | -12.33% |
| B3 SAL prefetch | yes | 142.19 | 137.58 | 40.10 | 9.44 | 29.94 | 47.04 | 3.46 | 38.36 | 18.66 | -16.21% | -11.65% |
| B11 znver4 | yes | 134.71 | 132.92 | 38.39 | 9.21 | 28.99 | 45.71 | 0.65 | 16.36 | 18.60 | -20.61% | -14.65% |
| B11 znver4 + LTO | yes | 165.37 | 139.23 | 39.96 | 10.17 | 29.91 | 46.59 | 23.96 | 190.93 | 18.64 | -2.55% | -10.60% |

MEM_SA measurements: b2-L-t16: 4.79, b2-touch-L-t16: 4.72, b3-L-t16: 4.76, b11-znver4-L-t16: 4.60, b11-lto-L-t16: 5.42.

## Final scaling

| Threads | Reps | Identical? | Median wall | Wall range | Median PROCESS | PROCESS range | Stock wall / PROCESS | Wall speedup | PROCESS speedup | Median RSS |
|---|---|---|---|---|---|---|---|---|---|---|

## Implementation and evidence

B2 applies 2 MiB alignment and `MADV_HUGEPAGE` before first touch only to cp_occ, both suffix-array arrays, `.0123`, and `.pac`. File format and ownership/free conventions are unchanged. Disjoint parallel `pread` chunks use min(alignment threads, 8) workers. A first trial faulted pages during kernel copies and loaded in 12.07 s; explicit parallel user-space page touching reduced load to 3.09 s, below the stock median of 11.08 s. Every byte touched is subsequently overwritten by checked file reads. The selected version is the page-touch variant. `smaps.json` stores `/proc/<pid>/smaps_rollup` samples during execution; peak AnonHugePages was 15.822 GiB; the host THP mode is `always [madvise] never`.

The root workspace harness and goldens are existing P0 artifacts. Evidence is under `bench/results/p1/<run>/`: metrics, full runtime profile, GNU time, resource preflight, smaps samples and identity JSON. Non-golden SAMs are removed immediately after comparison. The shared blocking flock is `tmp/heavy.lock`; builds and comparisons also hold it. Build commands use `nice -n 19`, `make -j4`, CPUs 158–161, gcc/g++ 15, and 40 GiB RLIMIT_AS. Runs use the existing harness with `BWAOPT_CAP=rlimit`, a fresh MemAvailable ≥30 GiB check and the requested CPU sets. Temporary files stay inside the workspace.

Resource-rule violation: the initial read-only `pwd`, `rg` discovery and `cat` of the required task/plan/baseline documents were unpinned and uncapped. No heavy work or writes occurred in those commands. All subsequent shell commands were explicitly pinned and capped with workspace TMPDIR/TMP/TEMP. This exception is reported, not treated as authorization to relax the rules.

Per-item results are single samples and may include host noise. The final matrix uses three repetitions in 8/16/32 order. The supplied stock medians are historical measurements, so final speedups are not contemporaneous interleaved A/B estimates. No protected SMEM function is changed.

B3 corrects all three SAL prefetch precedence expressions (two `pos`, one `sp`). The loop already interleaves 20 independent lookups, prefetching the next LF step before the next full round. That distance is retained; no additional data-dependent logic or layout change was introduced.

Review corrected chunk rounding to ceil(bytes / threads) before rounding to 2 MiB, so one-byte tails after an exact chunk boundary are included. The GRCh38 array sizes do not hit this edge; the initial B2/B3 timings use the equivalent chunk sizes for those inputs. A targeted boundary/short-read test validates the corrected helper, and every later L run uses it.

B11 introduces opt-in `arch=znver4` with `-O3 -march=znver4 -mavx512bw -ffp-contract=off` and optional `lto=1` (`-flto=auto`, FP contraction off). The AVX-512BW kernels remain enabled. The link recipe exposes make’s four-job jobserver to GCC LTO. Default architecture flags are unchanged. Both candidates are measured and compared to the fixed-K golden before selecting the final build.

Selected B11: **arch=znver4, lto disabled**. Zen 4 without LTO measured 134.71 s wall / 132.92 s PROCESS; LTO measured 165.37 / 139.23 s and passed identity. The LTO sample suffered 23.96 s index loading and 190.93 s system CPU, so its wall regression cannot be attributed solely to compilation. Its PROCESS result also did not improve on the non-LTO sample. The optional LTO switch remains available but is not used in the final build.
