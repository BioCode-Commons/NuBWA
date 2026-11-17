# P1b controlled A/B

All times are seconds; RSS and AnonHugePages use GiB. Entries are median (min–max). SMEM, SAL and BSW are the native per-worker average timers; SAL includes MEM_SA. SAM is the native WORKER_SAM pool timer. PROCESS includes compute and read/SAM I/O; the stage timers overlap pipeline activity and do not sum to wall time. Wall excludes waiting for heavy.lock and the subsequent strict comparison.

Arms: A = immutable opt ce340d9; B = A + B2 parallel index load + B3 SAL prefetch; C = B + B11 znver4 without LTO; D = C + B4 persistent scratch and padded profiling. B/C/D also contain the separate BWAOPT_THP switch. A/B use arch=avx512; C/D use arch=znver4.

The primary matrix ran L, 16T, CPUS16, -K 100000000 in A,B,C,D order three times. BWAOPT_THP=0 was set for every arm, including A (which has no THP advice code). Builds used gcc/g++ 15, nice -n 19, make -j4 and CPUs 158–161. All workloads used the harness with BWAOPT_CAP=rlimit, a 40 GiB RLIMIT_AS and the shared blocking heavy.lock; a fresh MemAvailable ≥30 GiB was required.

## 16 threads

| Arm / threads | Wall | PROCESS | Load | Sys | RSS |
|---|---:|---:|---:|---:|---:|
| A | 141.13 (139.56–150.52) | 125.86 (124.35–135.10) | 11.87 (11.82–12.07) | 25.38 (24.38–27.13) | 18.97 (18.94–19.05) |
| B | 130.48 (129.08–133.12) | 125.41 (123.99–127.68) | 1.82 (1.76–2.19) | 25.81 (25.11–27.45) | 18.99 (18.96–19.04) |
| C | 126.56 (126.23–144.77) | 121.42 (121.09–139.19) | 1.94 (1.80–2.19) | 26.68 (25.59–30.27) | 18.98 (18.96–19.06) |
| D | 124.35 (123.06–133.74) | 118.95 (117.87–128.51) | 1.98 (1.85–2.08) | 25.99 (25.23–26.74) | 18.70 (18.69–18.73) |


| Arm / threads | SMEM | SAL | BSW | SAM |
|---|---:|---:|---:|---:|
| A | 15.25 (15.15–15.90) | 11.50 (11.50–11.53) | 32.88 (31.76–35.17) | 48.34 (47.08–50.13) |
| B | 15.53 (15.22–15.64) | 11.54 (11.47–11.96) | 32.15 (32.14–32.70) | 47.61 (47.34–49.20) |
| C | 14.44 (14.22–16.06) | 11.60 (11.59–12.68) | 31.63 (31.47–37.51) | 48.24 (47.81–50.07) |
| D | 14.52 (14.40–16.10) | 12.21 (12.17–13.39) | 30.45 (30.17–32.72) | 49.50 (48.16–50.93) |


Deltas compare arm medians to A; negative means lower (faster for timings). The spread is the min–max percentage delta of matching repetition numbers, not a confidence interval.

| Arm | Wall Δ median | Paired wall Δ min–max | PROCESS Δ median | Paired PROCESS Δ min–max |
|---|---:|---:|---:|---:|
| A | +0.00% | +0.00%–+0.00% | +0.00% | +0.00%–+0.00% |
| B | -7.55% | -11.56%–-6.51% | -0.36% | -5.49%–+0.85% |
| C | -10.32% | -10.56%–-3.82% | -3.53% | -3.79%–+3.03% |
| D | -11.89% | -11.89%–-11.15% | -5.49% | -5.49%–-4.88% |


Other metrics: median-relative percentage delta versus A (paired min–max in parentheses).

| Arm | Load Δ % | Sys Δ % | RSS Δ % |
|---|---:|---:|---:|
| B | -84.67 (-85.11–-81.86) | +1.69 (-4.87–+12.59) | +0.12 (-0.32–+0.34) |
| C | -83.66 (-84.77–-81.86) | +5.12 (-5.68–+24.16) | +0.05 (-0.03–+0.20) |
| D | -83.32 (-84.35–-82.48) | +2.40 (-4.20–+9.68) | -1.45 (-1.71–-1.30) |


| Arm | SMEM Δ % | SAL Δ % | BSW Δ % | SAM Δ % |
|---|---:|---:|---:|---:|
| B | +1.84 (-1.64–+1.84) | +0.35 (-0.52–+4.00) | -2.22 (-8.62–+1.23) | -1.51 (-2.07–+1.13) |
| C | -5.31 (-6.75–+1.01) | +0.87 (+0.52–+10.26) | -3.80 (-3.80–+6.65) | -0.21 (-0.21–+1.55) |
| D | -4.79 (-5.57–+1.26) | +6.17 (+5.83–+16.43) | -7.39 (-8.24–-4.12) | +2.40 (+1.60–+2.40) |


Incremental comparisons use the same paired repetitions:

| Arm | Wall Δ median | Paired wall Δ min–max | PROCESS Δ median | Paired PROCESS Δ min–max |
|---|---:|---:|---:|---:|
| C vs B | -3.00% | -3.00%–+8.75% | -3.18% | -3.18%–+9.01% |


| Arm | Wall Δ median | Paired wall Δ min–max | PROCESS Δ median | Paired PROCESS Δ min–max |
|---|---:|---:|---:|---:|
| D vs C | -1.75% | -7.62%–-1.49% | -2.03% | -7.67%–-1.77% |


## 32 threads

D had the lowest 16T median wall among B/C/D and was selected before the 32T trials. Order: A,D,A,D, on CPUS32; THP remained disabled.

| Arm / threads | Wall | PROCESS | Load | Sys | RSS |
|---|---:|---:|---:|---:|---:|
| A | 113.65 (112.43–114.86) | 98.25 (97.02–99.47) | 12.14 (12.13–12.14) | 27.25 (27.04–27.47) | 19.21 (19.19–19.23) |
| D | 93.48 (90.33–96.64) | 88.28 (85.23–91.32) | 1.83 (1.69–1.98) | 25.73 (25.42–26.03) | 18.99 (18.98–19.00) |


| Arm / threads | SMEM | SAL | BSW | SAM |
|---|---:|---:|---:|---:|
| A | 10.41 (10.30–10.51) | 7.00 (6.84–7.17) | 29.50 (28.11–30.89) | 35.10 (34.41–35.80) |
| D | 10.66 (10.14–11.18) | 7.82 (7.39–8.25) | 23.86 (22.85–24.86) | 35.94 (35.03–36.84) |


| Arm | Wall Δ median | Paired wall Δ min–max | PROCESS Δ median | Paired PROCESS Δ min–max |
|---|---:|---:|---:|---:|
| A | +0.00% | +0.00%–+0.00% | +0.00% | +0.00%–+0.00% |
| D | -17.74% | -21.36%–-14.04% | -10.15% | -14.32%–-5.88% |


| Arm | Load Δ % | Sys Δ % | RSS Δ % |
|---|---:|---:|---:|
| D | -84.88 (-86.07–-83.69) | -5.61 (-7.46–-3.74) | -1.13 (-1.21–-1.06) |


| Arm | SMEM Δ % | SAL Δ % | BSW Δ % | SAM Δ % |
|---|---:|---:|---:|---:|
| D | +2.45 (-3.52–+8.54) | +11.63 (+3.07–+20.61) | -19.14 (-26.03–-11.56) | +2.36 (+1.80–+2.91) |


## THP information run

One additional L/16T run of D, with BWAOPT_THP unset, passed strict identity. Wall 127.94; PROCESS 123.77; load 1.56; sys 26.34; RSS 18.85 GiB. Peak sampled AnonHugePages 5.748 GiB (93 one-second smaps_rollup samples). This is informational, with no replication; sampling can miss short peaks.

## Identity and resource audit

All 17 runs passed bench/cmp_strict.sh against bench/golden/K1e8/L.sam, preserving record order and removing only @PG lines. Non-golden SAMs were deleted only after successful acceptance. Maximum RSS 19.23 GiB; minimum admission MemAvailable 117.08 GiB; THP-disabled peak sampled AnonHugePages 0.000 GiB. Alignment intervals do not overlap. Total recorded alignment lock wait 2752.53 s.

Harness validation passed 21 tests, including reordered-output rejection, failure-SAM preservation and an actual launcher-kill test that verifies the orphan child retains the lock until exit. Index boundary/short-read tests passed with THP disabled and enabled; scratch reuse tests passed. The final harness check also passed all 21 tests after report-schema refinements. See harness-tests.log, harness-tests-final.log and source-tests.log.

Resource exception: the initial read-only cat of codex-requests/P1b-merge-ab.md was unpinned, before its rules were known. All subsequent shell commands were pinned. Builds and heavy tests/runs used the harness, shared lock and 40 GiB cap; all writes and temporary files stayed inside the workspace. The initial exception is recorded; full resource compliance is not claimed.

Evidence: bench/results/p1b/<arm>-L-t<threads>-r<rep>/ contains metrics.json, identity.json, runtime stderr, GNU time, scope preflight and smaps.json. Builds and provenance are under bench/results/p1b. final-verification.json records the numerical audit. Host meminfo, buddyinfo and THP mode were saved during the first run. RLIMIT_AS caps each process; MemAvailable is admission screening, not a reservation.

## Branch and merge scope

Worktree wt/p1-on-m1 holds branch p1-on-m1; opt was not merged or edited by this task. The original four commits remain separate: B2 fca5018, B3 c5404bf, B11 4ca7cb9, B4 eaf8f13. The independent THP switch is 1ea57dc; harness fixes are 5914b15, 297e14b and 0535fd0. The B4 conflict resolution retained kstring.h, pthread.h and mech_scratch.h together; the P3/P4 implementations were retained. All commits use the repo-configured wxEdward identity and no AI trailers.

These are task-level measurements. Formal PLAN G1 approval and its separate phase review are not claimed here.

## Recommendation

Recommend merging **B2 + B3**, the separate THP switch, and the harness fixes. Use **BWAOPT_THP=0** for the measured configuration. B's 16T wall median improves 7.55% (141.13 → 130.48 s); all three paired wall deltas are negative (−11.56% to −6.51%), and the arm wall ranges do not overlap. Median index load falls 11.87 → 1.82 s. PROCESS changes only −0.36%, with a paired range crossing zero, so this is a demonstrated loading gain rather than an established compute gain. B2 and B3 were measured together; no isolated B3 speedup is claimed. B3 is the small precedence correction restoring the intended SAL prefetch.

Recommend **dropping B11 from the initial performance merge**. C improves the 16T wall median by 3.00% versus B, but its paired effect ranges from −3.00% to +8.75%; PROCESS similarly ranges from −3.18% to +9.01%. Its 126.23–144.77 s wall range contains substantial variability relative to the 3.92 s median gain. This evidence does not justify selecting the broader znver4 code generation change. No LTO run was requested in this matrix; do not enable LTO on this evidence.

Recommend **dropping B4 from the initial merge** under the requested risk/spread criterion. The D-versus-C median improvement is only 2.21 s (1.75%) wall and 2.47 s (2.03%) PROCESS, within C's 18.54 s and D's 10.68 s wall spreads. All three paired D/C effects are favorable (wall −7.62% to −1.49%), so a small benefit is plausible; the typical gain is nevertheless small relative to the observed variation and adds persistent buffer ownership, resizing and lifetime complexity. D's median RSS is 18.70 GiB versus C's 18.98 GiB, a modest reduction that does not change this recommendation.

D remains the fastest observed 16T bundle and is therefore the task's selected arm for 32T and the THP information run. That selection does not establish that every component of D merits merging. The 32T comparison measures the whole bundle and cannot isolate B11 or B4. All four requested P1 commits remain on p1-on-m1 for the lead to select; none has been merged into opt.

At 32T the D bundle has median wall 93.48 s versus A 113.65 s (−17.74%) and PROCESS 88.28 versus 98.25 s (−10.15%). The wall ranges, 90.33–96.64 s for D and 112.43–114.86 s for A, do not overlap. This validates the bundle-level scaling benefit on these two repetitions. It does not isolate B11/B4 at 32T or eliminate the wide incremental 16T variation, so the conservative initial-merge recommendation remains B2+B3, with B11/B4 dropped pending evidence that isolates their contributions at the relevant thread count.

## Review fixes

P1c retains B2, B3 and B4 on `p1-on-m1`; no merge into `opt` was performed.
The fixes prepare this revised branch for the lead's merge selection.
B11 was reverted in `7e0f8f7`: the `znver4`/LTO options and
FP-contraction flag changes are removed. THP is disabled by default and only
`BWAOPT_THP=1` opts in; parallel pread and first touch remain enabled.

| Fix | Implementation |
|---|---|
| B2 loader (`f8b2a4f`) | Advice is attempted before first touch in `index_read`, with its success recorded locally. Only successful huge-page advice enables the fault guard. Failed initial, fallback and restore advice never makes a valid read fatal. Tests inject unsupported advice and failed fallback advice. |
| B4 bounds (`fe173f8`) | Shared scratch reservation doubles until the complete requirement fits, with checked `size_t` addition/multiplication. Sorted-seed growth preserves all `spos` entries; SA coordinates are overwritten per read. `growth.cpp` covers jumps beyond 2×, large blocks followed by a small final block, and overflow rejection. |
| Profiling (`d1e10dd`) | Rows have 256 cache-line slots, indexed through debug assertions. Stock `fastmap.cpp` has no upper thread cap (stock line 655); the revised parser rejects values above `MAX_THREADS` with `Error: ...` and exit 1. |
| Dependencies (`c37df86`, `823d8ca`) | Compilation uses `-MMD -MP`; object dependencies and `main.d` are included, clean/multi remove dependency files along with objects, and generated `.d` files are ignored. |
| Harness (`48a55de`, `98bc036`) | Capped nested children inherit a validated locked fd; diagnostic sort uses `popen_capped` and idxstats uses `run_capped`. The kill test leaves only the nested sort alive, and separately exercises idxstats. The lead's self-cleaning strict gate is copied verbatim; its caller uses the capped runner with the inherited lock fd. |
| Reuse tests (`42f5a7d`) | Fresh/reused comparisons cover BSW 8/16-bit and mate-SW 8/16-bit forward and reverse calls, changing dimensions, bands, clipping bonuses, empty batches and 32/64-lane boundaries. Both reverse kernels must process nonempty batches. |

All 22 harness tests passed, including the nested-sort and idxstats launcher-kill cases and injected strict-filter failure. Loader tests passed with THP disabled, enabled and unset, including failed advice and short reads. Scratch growth, 8/16-bit BSW and forward/reverse mate-SW reuse, thread-limit and debug-index assertions passed. The clean AVX-512 build and all five ISA builds (SSE4.1, SSE4.2, AVX, AVX2 and AVX-512BW), plus the dispatcher, succeeded with GCC/G++ 15. A header-touch dry run confirmed that `macro.h` rebuilds `pipeio.o`.

| Strict identity check | Result | Wall (s) |
|---|---|---:|
| identity-L-t16-K1e8 | PASS | 116.08 |
| identity-L-t32-K1e8 | PASS | 81.65 |
| identity-L-t16-defaultK | PASS | 117.95 |

Every A/B run also passed `cmp_strict.sh`. Only `@PG` lines were excluded; order was preserved. Non-golden SAMs were removed only after acceptance.

Short interleaved A/B: L/16T, CPUS16, `-K 100000000`, THP disabled, order A,D′,A,D′. A is the saved immutable `ce340d9` AVX-512 binary; D′ is the fixed branch built with `arch=avx512` and stock FP flags. Both arms have two repetitions. Entries are median (min–max); seconds except RSS in GiB. Wall excludes lock wait and comparison.

| Arm | Wall | PROCESS | Load | Sys | RSS |
|---|---:|---:|---:|---:|---:|
| A | 133.34 (124.82–141.87) | 118.23 (109.85–126.62) | 11.86 (11.79–11.93) | 23.23 (22.89–23.57) | 18.98 (18.92–19.03) |
| D′ | 114.34 (114.18–114.51) | 109.41 (109.22–109.59) | 1.69 (1.69–1.69) | 25.66 (25.63–25.69) | 18.68 (18.65–18.70) |


| Arm | SMEM | SAL | BSW | SAM |
|---|---:|---:|---:|---:|
| A | 16.06 (14.82–17.30) | 11.70 (11.08–12.32) | 32.46 (28.67–36.25) | 48.34 (46.25–50.42) |
| D′ | 14.91 (14.88–14.94) | 11.28 (11.27–11.29) | 28.34 (28.25–28.43) | 45.84 (45.53–46.14) |

D′ Wall median change versus A: -14.25%; paired changes -19.52% to -8.26%.
D′ PROCESS median change versus A: -7.47%; paired changes -13.74% to -0.24%.

All seven alignment intervals are sequential. Minimum recorded admission MemAvailable was 118.65 GiB; maximum RSS was 20.18 GiB. Every alignment used the rlimit harness, 40 GiB per-process cap and shared lock. Two A/B repetitions are a short comparison and do not establish formal G1 approval or isolate individual B2/B3/B4 effects.

Both paired wall changes favor D′, and the observed wall ranges do not overlap.
The PROCESS result is less conclusive: A varies from 109.85 to 126.62 s, and the
second paired improvement is only 0.24%. This short comparison supports the
bundle's wall-time improvement and the replicated loading reduction, while
leaving the size of any compute improvement and individual component effects
uncertain. No merge or formal phase-gate approval is implied.

Recorded alignment lock wait totals 1483.14 s; waits and comparisons are excluded
from the reported wall times. The lead's final self-cleaning `cmp_strict.sh` is
preserved byte-for-byte in the root harness and branch.

Resource exception: initial read-only `pwd`, task/plan/report `cat`, and broad
AGENTS discovery were unpinned before reading the inherited P1b rules. No heavy
workload ran during those commands. Subsequent commands are pinned; all writes
and temporary files remain inside the workspace. Full resource compliance is
not claimed. All heavy builds, tests and alignment runs used the capped
harness and shared lock, with fresh memory admission checks.

P1c scripts and source evidence are under `bench/results/p1c/`,
`bench/p1c_run.py` and `bench/p1c_report.py`. The audit is recorded in
`bench/results/p1c/final-verification.json`.
Build and test logs, per-run runtime/identity/preflight evidence, `multi.json`,
provenance and the final source patch are preserved there. All seven non-golden
SAMs were deleted after strict acceptance. All commits use the repo-configured
wxEdward identity without AI trailers; no merge into `opt` was performed.
