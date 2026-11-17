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
| B4 before fault guard | yes | 202.82 | 166.33 | 56.04 | 13.62 | 32.24 | 50.54 | 33.50 | 259.53 | 18.44 | +19.52% | +6.81% |
| B4 final + THP fault guard | yes | 150.86 | 147.29 | 42.32 | 10.74 | 32.69 | 48.37 | 1.55 | 21.84 | 18.42 | -11.10% | -5.42% |

MEM_SA measurements: b2-L-t16: 4.79, b2-touch-L-t16: 4.72, b3-L-t16: 4.76, b11-znver4-L-t16: 4.60, b11-lto-L-t16: 5.42, b4-L-t16: 7.29, b4-adaptive-L-t16: 5.21.

## Final scaling

| Threads | Reps | Identical? | Median wall | Wall range | Median PROCESS | PROCESS range | Stock wall / PROCESS | Wall speedup | PROCESS speedup | Median RSS | Median load | Median peak AnonHugePages |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 3 | yes | 305.96 | 297.62–318.17 | 301.01 | 292.96–312.27 | 307.32 / 293.39 | 1.004× | 0.975× | 18.30 | 1.83 | 2.53 |
| 16 | 3 | yes | 162.34 | 155.55–167.55 | 156.87 | 151.04–162.37 | 169.69 / 155.73 | 1.045× | 0.993× | 18.38 | 2.03 | 0.29 |
| 32 | 3 | yes | 106.91 | 103.01–109.31 | 101.74 | 97.94–103.83 | 107.97 / 93.78 | 1.010× | 0.922× | 18.60 | 2.11 | 0.35 |

Default-K L/16T identity vs `bench/golden/defK/L.t16.sam`: **yes**; wall 157.83 s.

## Implementation and evidence

B2 applies 2 MiB alignment and `MADV_HUGEPAGE` before first touch only to cp_occ, both suffix-array arrays, `.0123`, and `.pac`. File format and ownership/free conventions are unchanged. Disjoint parallel `pread` chunks use min(alignment threads, 8) workers. A first trial faulted pages during kernel copies and loaded in 12.07 s; explicit parallel user-space page touching reduced load to 3.09 s, below the stock median of 11.08 s. Every byte touched is subsequently overwritten by checked file reads. The selected version is the page-touch loader with the adaptive guard described below. `smaps.json` stores `/proc/<pid>/smaps_rollup` samples during execution; peak AnonHugePages was 15.822 GiB; the host THP mode is `always [madvise] never`.

The root workspace harness and goldens are existing P0 artifacts. Evidence is under `bench/results/p1/<run>/`: metrics, full runtime profile, GNU time, resource preflight, smaps samples and identity JSON. Non-golden SAMs are removed immediately after comparison. The shared blocking flock is `tmp/heavy.lock`; builds and comparisons also hold it. Build commands use `nice -n 19`, `make -j4`, CPUs 158–161, gcc/g++ 15, and 40 GiB RLIMIT_AS. Runs use the existing harness with `BWAOPT_CAP=rlimit`, a fresh MemAvailable ≥30 GiB check and the requested CPU sets. Temporary files stay inside the workspace.

Resource-rule violation: the initial read-only `pwd`, `rg` discovery and `cat` of the required task/plan/baseline documents were unpinned and uncapped. No heavy work or writes occurred in those commands. All subsequent shell commands were explicitly pinned and capped with workspace TMPDIR/TMP/TEMP. This exception is reported, not treated as authorization to relax the rules.

Per-item results are single samples and may include host noise. The final matrix uses three repetitions in 8/16/32 order. The supplied stock medians are historical measurements, so final speedups are not contemporaneous interleaved A/B estimates. No protected SMEM function is changed.

B3 corrects all three SAL prefetch precedence expressions (two `pos`, one `sp`). The loop already interleaves 20 independent lookups, prefetching the next LF step before the next full round. That distance is retained; no additional data-dependent logic or layout change was introduced.

Review corrected chunk rounding to ceil(bytes / threads) before rounding to 2 MiB, so one-byte tails after an exact chunk boundary are included. The GRCh38 array sizes do not hit this edge; the initial B2/B3 timings use the equivalent chunk sizes for those inputs. A targeted boundary/short-read test validates the corrected helper, and every later L run uses it.

B11 introduces opt-in `arch=znver4` with `-O3 -march=znver4 -mavx512bw -ffp-contract=off` and optional `lto=1` (`-flto=auto`, FP contraction off). The AVX-512BW kernels remain enabled. The link recipe exposes make’s four-job jobserver to GCC LTO. Default architecture flags are unchanged. Both candidates are measured and compared to the fixed-K golden before selecting the final build.

Selected B11: **arch=znver4, lto disabled**. Zen 4 without LTO measured 134.71 s wall / 132.92 s PROCESS; LTO measured 165.37 / 139.23 s and passed identity. The LTO sample suffered 23.96 s index loading and 190.93 s system CPU, so its wall regression cannot be attributed solely to compilation. Its PROCESS result also did not improve on the non-LTO sample. The optional LTO switch remains available but is not used in the final build.

B4 pads each `tprof[stage][tid]` slot to a separate 64-byte cache line while retaining indexing syntax. PE1–PE8 and PE26 writes now use worker IDs; PE19 was already per-worker and benefits from padding. Serial pool/IO timing slots remain serial. `mech_scratch` belongs to logical workers in `mem_cache`, so allocations survive the existing pthread recreation and are freed at pipeline teardown. SA coordinates and per-chain sort data are overwritten before use; mid-block sorted-seed growth preserves collected entries and refreshes its alias. Left/right BSW objects, their DP arrays, 16-bit SoA buffers, and mate-SW objects persist. Mate dimensions only grow; active DP ranges are initialized by existing kernels on every call. Existing calloc-based scalar SW state remains unchanged.

`test/p1/index_memory.cpp` passed boundary-size, worker-clamping, stdio-offset and short-read tests. `test/p1/reuse.cpp` compares fresh and reused BSW/mate-SW objects with changing dimensions, band widths, clipping bonuses, empty batches, SIMD tails, and scratch growth. Its execution result is retained in `reuse-test.log`. New source additions are staged before the B4 build, so `b4-source.patch` includes the new scratch header and tests.

Astra xhigh review is required by PLAN.md and is conducted separately from the broader phase gate. This task's requested L matrix uses the supplied historical stock medians. Formal PLAN G1 signoff remains pending its contemporaneous interleaved A/B and XL-smaps requirements; those extra workloads are not claimed here.


THP fragmentation appeared during later trials: peak AnonHugePages was 15.88 GiB for non-LTO B11, 7.81 GiB for LTO, and only 2.57 GiB for initial B4. Initial B4 remained identical but measured 202.82 s wall / 166.33 s PROCESS, load 33.50 s, sys 259.53 s. Under the host's defrag=madvise policy, huge faults may synchronously reclaim/compact and still fall back. This is a host-state limitation, not evidence that scratch reuse alone caused the regression.

The final B2 loader therefore measures explicit first-touch latency. A fault over 5 ms sets a shared flag; readers apply NOHUGEPAGE only to their own untouched aligned suffixes through pread, then restore HUGEPAGE eligibility after successful reads and joins. Initial advice-before-touch and alignment are retained, with no host setting changes. Logs record fallback bytes and maximum fault latency. This prevents repeated slow faults; an in-flight fault cannot be canceled, and background promotion is not guaranteed by compute start. The focused test forces this path with threshold 0 on fresh untouched storage. Earlier per-item rows are the pre-guard trials; the revised helper is folded into B2, and the final B4 measurement/matrix use the guard. Actual THP coverage and timings are reported without assuming recovery.

Guarded B4 L/16T passed identity with load 1.55 s, sys 21.84 s, wall 150.86 s, PROCESS 147.29 s and peak AnonHugePages 9.746 GiB. Load regression is resolved in this measured fragmented-state trial; actual final repetition values follow above.

The task began from `opt` at immutable base `bb12b68e03db2d9ba16e7f0387658bea122c92b0`. The shared `opt` ref advanced independently during execution, including another agent's SMEM work. This branch stays based on the original task base; protected-function hashes and the four-item history are checked against that immutable commit, preserving merge separation.

## Outcome

The requested fixed-K matrix shows wall speedups of 1.004×/1.045×/1.010× at 8/16/32T. PROCESS ratios are 0.975×/0.993×/0.922×; values below 1 mean slower. Median loads are 1.83/2.03/2.11 s, below stock 11.06/11.08/11.04 s. The mechanical changes preserve output, and guarded index loading avoids the observed compaction stalls, but this matrix demonstrates only small end-to-end gains and no compute-time improvement. It does **not** meet the numeric G1 requirement of at least 1.25× at 16T. Historical baselines, host-state variation and changing THP coverage limit per-item causal conclusions; full PLAN signoff also remains pending its A/B and XL checks.

## Final validation

The final audit passed all 17 alignment runs: all SAMs match the requested goldens ignoring only @PG; all requested final repetitions and default-K L/16T are complete; all non-golden SAMs were deleted after comparison. Every alignment used the requested CPU set, 40 GiB cap and rlimit harness. Minimum recorded launch MemAvailable was 109.77 GiB; maximum observed RSS across the runs was 19.82 GiB. All five protected SMEM function-body hashes match the original task base. The initial discovery resource violation remains documented above. Evidence: `bench/results/p1/final-verification.json`, per-run metrics/identity logs, and the complete `final-source.patch` against the original base. The selected executable is `bench/results/p1/b4-adaptive.avx512bw`.

Astra xhigh final task-level review independently verified the 17 identities, final medians/ratios/THP/RSS, run order and nonoverlapping alignment intervals, recorded constraints, cleanup, protected bodies, and four-item authorship. No remaining implementation, measurement or numerical-report blocker was found. This review does not approve G1 or blanket resource compliance: the numeric target was missed, broader A/B and XL checks remain pending, and the initial discovery violation remains recorded.
