# W1 cleanup report

Branch `cleanup`, based on `opt` c6cefeb. No merge into opt. No new optimizations.

## Changes

| Commit | Change |
| --- | --- |
| bea141e | Remove the 341 MiB k-mer table, its phase/storage/build/free/verification, controls, counters and assertions; retain interleaving, scalar dispatch, widened positions, capacity fixes, forced inline helpers and fast sort with unequal-tie stock fallback. |
| 3ac822e | Gate SMEM experiment controls/dumps/rotation/allocation hooks with BWAOPT_EXPERIMENTAL; gate exactReruns8 without changing exact reruns; detailed P4 measurement uses BWAOPT_MEASURE. Fix SA depth at 20 and kswv rows at 4; remove dead TEST block. Replace generic DEBUG oracle/layout guards with specific macros. |
| de2d81c | Release REGROUP uses two waves; isolate mutable test overrides/retry atomics, avoid b6_win collection when REGROUP and simulation are off, rename bsw_params_no_wrap, correct independence/default claims. |
| 14b9e8a | Explicitly zero F[ncol] once per group in AVX2 and SSE 16-bit BSW kernels. |
| c8bfd20 | Declare C++17 without changing ISA/FP flags; add OPTIMIZATION.md and README link covering policy, ownership, memory semantics, controls and diagnostic build isolation. |
| ebdd983 | Destroy P4 mutexes/condition variables after joins, aggregate/free P5 counter blocks at OS-thread exit (sum/max preserved), validate chain-dump path and fopen. |
| 5a904bb | P4 success gate remains cmp_strict; input/data errors compare exit status and fatal stderr, with unspecified partial stdout. Add late name mismatch and corrupt-gzip cases in both I/O paths. |
| a08a17c | Keep test ABI consistent with gated kswv fields, specify C++17 in BSW test builds, update test comments and add counter teardown regression (1000 recreated threads). |

Normal tprof/SMEM timers, -v, BWAOPT_THP, BWA_IO_STOCK and BWAOPT_BSW_REGROUP remain. Correctness fallbacks/guards are unconditional. Existing *_STATS/P5_COUNTERS/KSX_TEST_HOOKS/BWAOPT_MEASURE and legacy explicit diagnostic macros remain isolated. The integrated review is historical where superseded: no output-coordination machinery or whole-batch-prefix contract was added.

## Build and code generation

Clean GCC/G++ 15 AVX-512 build and clean five-ISA make multi passed. Isolated experimental and measurement/P5-counter/chain-dump trees also built. SMEM_STATS plus BWAOPT_EXPERIMENTAL compiled after table-counter removal. Build commands used nice 19, -j4, CPUs 158-161 and TMPDIR/TMP/TEMP under tmp/w1. No architecture or FP flags changed. Separate trees: build/cleanup-experimental-src and build/cleanup-measure-src; release artifacts: build/cleanup.

objdump audit matches the ordered FMA instructions, register operands and referenced eight-byte constants in mem_approx_mapq_se (5), mem_pestat (8), and mem_pair (1) against build/stock/bwa-mem2.avx512bw. RIP-relative addresses were resolved before comparison. Hot per-slot SMEM step helpers remain inlined; only per-item setup helpers may remain out of line. Evidence: tmp/w1/codegen-audit.log.

## Successful-run identity

Every row uses bench/cmp_strict.sh: ordered byte identity after removing only @PG. All GRCh38 runs use the harness with BWAOPT_CAP=rlimit, a 40 GiB per-process AS limit, inherited shared heavy.lock, MemAvailable >=30 GiB, and allowed CPU sets. Optimization environment variables are cleared; REGROUP is set only for its labeled row. Large accepted SAMs are deleted.

| Run | Golden | Strict | Wall s | RSS GiB | Index load s |
| --- | --- | --- | ---: | ---: | ---: |
| id-S | K1e8/S | PASS | 8.06 | 16.555 | 2.35 |
| id-M | K1e8/M | PASS | 26.82 | 18.528 | 1.70 |
| id-L | K1e8/L | PASS | 83.06 | 18.698 | 2.17 |
| id-defL-t8 | defK/L.t8 | PASS | 156.61 | 18.124 | 1.62 |
| id-defL-t16 | defK/L.t16 | PASS | 83.36 | 20.184 | 1.80 |
| id-defL-t32 | defK/L.t32 | PASS | 61.98 | 24.219 | 1.68 |
| id-defM-t16 | defK/M.t16 | PASS | 26.59 | 19.360 | 2.27 |
| id-regroup-L | K1e8/L (REGROUP=1) | PASS | 76.39 | 18.667 | 1.69 |

Fixed K is 100000000; S/M/L are 16T except the separately labeled AVX2 check. Default K uses the exact golden thread count. 8T default-K L RSS is also below the historical 29.6 decimal GB (27.57 GiB) acceptance figure. REGROUP matches L but remains a semantic opt-in: synthetic grouping differences still exist.

## AVX2 reference

Copied build/stock-z-src to build/stock-z-avx2-src and added the explicit F[ncol]=0 store to the AVX2 16-bit kernel before a clean arch=avx2 build. Reference artifact: build/stock-z-avx2/bwa-mem2.avx2. Cleanup AVX2 is from make multi. Chr21 S and M, and GRCh38 S, all use 8T, -K 100000000; direct stock-z AVX2 versus cleanup comparisons are strict-identical. GRCh38 S also passes the existing fixed-K golden gate for both binaries. Logs: tmp/w1/chr21-avx2-identity-{S,M}.log and bench/results/w1/avx2-direct-identity.log.

| Dataset / reference | Threads / K | Direct stock-z AVX2 comparison |
| --- | --- | --- |
| chr21 S | 8 / 100000000 | PASS |
| chr21 M | 8 / 100000000 | PASS |
| GRCh38 S | 8 / 100000000 | PASS |

## Regression tests

- test/p5/run_tests.sh: sorting/fallback, rescue/narrowing/windows, dedup, kswv 8/16-bit equivalence, exact reruns and ASan passed; 1000 recreated-thread counter aggregation test passed.
- All three test/p7/*.cpp tests passed (contig hints, chain-filter sort and kbtree reset).
- Fast SMEM sort: 3000 cases, 596 planted unequal-tie fallbacks, zero failures.
- test/bsw experimental: 2000 synthetic batches, 115062 tasks, zero output/DP-state differences. Lazy scheduler: 500 batches, 48730 reads, 1106611 seeds, 6960 second-band tries; zero differing reads across 0/1/2/3/5 waves versus stock order, with 70 no-wrap-guard fallback batches.
- test/smem_diff.sh: 100k-pair edge set, exact passes 1-4 and SAM against stock kernels and independent stock-z; SIMD/scalar/stock-sort/rotation all pass. test/smem_diff_opts.sh: all 15 option sets pass with diagnostic binaries, including -k 1 and -y 1000.
- test/p4_io_regress.sh: 153 checks, zero failures, including late mismatched name and corrupted gzip for both I/O paths, exit status/fatal stderr comparisons, malformed/stream/FIFO/comment-size/thread/RSS cases passed. No partial-SAM equality requirement on error runs.
- Chain-dump unset/invalid paths return status 1 with clear diagnostics; valid path plus measured P4 timing and P5 aggregation over many small batches passed.

Small chr21 runs stayed below 4 decimal GB RSS, monitored for the whole test process group. Initial experiments used a stricter 4 GiB AS limit, under which attempts failed intermittently, including stock-z AVX2 with its large untouched buffer reservations; these attempts are not acceptance results. Re-ran with RSS monitoring and sufficient virtual space (bounded at 40 GiB): all acceptance tests pass. Logs and RSS records are under tmp/w1. AS and RSS are distinct limits.

## Timing sanity (not a final benchmark)

Three interleaved base/cleanup pairs on L, 16T, -K 100000000. Base is build/opt-m6/bwa-mem2.avx512bw. All outputs passed strict identity. Local regression/build activity finished before these timing runs.

| Pair | Base wall s | Cleanup wall s | Cleanup/base | Base/cleanup RSS GiB | Base/cleanup index s |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 80.05 | 81.05 | 1.0125 | 19.016 / 18.656 | 1.85 / 1.70 |
| 2 | 80.29 | 80.65 | 1.0045 | 19.010 / 18.661 | 1.82 / 1.73 |
| 3 | 80.72 | 81.08 | 1.0045 | 19.019 / 18.663 | 1.82 / 1.70 |

Median wall: 80.29 -> 81.05 s (+0.95%). Median RSS: 19.016 -> 18.661 GiB; reduction 0.354 GiB. Median index load: 1.82 -> 1.70 s.

Median paired delta: +0.36 s (+0.45%). Run ranges: base 80.05-80.72 s, cleanup 80.65-81.08 s. Timing sanity gate passes: the paired delta is within the observed run-to-run spread. Three pairs do not rule out sub-percent changes.

### M pass timers and forced-inlining check

Three additional interleaved M pairs, 16T, fixed K; ordinary in-process pass timers, seconds per worker.

| Pair | Pass 1 base / cleanup | Pass 2 base / cleanup | Pass 3 base / cleanup | Sort base / cleanup |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1.35 / 1.37 | 1.54 / 1.50 | 0.46 / 0.73 | 0.06 / 0.06 |
| 2 | 1.34 / 1.36 | 1.53 / 1.51 | 0.46 / 0.73 | 0.06 / 0.06 |
| 3 | 1.37 / 1.34 | 1.56 / 1.48 | 0.47 / 0.71 | 0.06 / 0.06 |

SMEM pass1 (SMEM) avg: median 1.35 -> 1.36 s; paired deltas [0.02, 0.02, -0.03].

SMEM pass2 (reseed) avg: median 1.54 -> 1.50 s; paired deltas [-0.04, -0.02, -0.08].

Pass 1 is unchanged within the paired spread; pass 2 is lower. The pass-1/2 and inline-codegen checks pass. Pass-3 work increases as expected when the table is removed.

## Evidence and limits

bench/results/w1 contains per-run commands, profiles, wall/RSS logs, identity JSON and admission/cap evidence; tmp/w1 contains build, unit, differential, lifecycle, small-test and codegen logs. Index-load values sum the harness FMI/reference timers. Results are a sanity check on a shared host, not a new release speedup claim. The optimization guide distinguishes retention thresholds, high-water scratch and oversized input allowances from external resource bounds.

Maximum observed small-test process-group RSS: 2.736 GB (chr21-M-cleanup.rss.json), below 4 GB.

Release binary MD5: `8758625bee3d0ecc4dc2851e334e376e`; all eight release identity runs record this same binary hash.

PASS: diagnostic controls/report strings/test globals absent from release; supported runtime controls present.

Allocation-growth injection also passed strict identity against independent stock-z (tmp/w1/allocation-identity.log).
