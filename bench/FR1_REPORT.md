# Chain filter scan

Base: `opt` at `7418c7b`. Worktree: `wt/fr1`, branch `fr1`. Scope: the pairwise scan inside `mem_chain_flt` and its differential test.

## Change and equivalence

The filter retains the existing weight calculation, exact sort permutation (including equal weights), ALT overlap rule, overlap and weight expressions, first-shadow selection, extension limit, and final compaction. For finite nonnegative drop ratios, representable nonnegative seed thresholds, and valid nonnegative query intervals, it stores compact per-thread arrays of kept chain intervals, weights and ALT status, plus indices whose `first` is unset.

Kept weights are non-increasing. For a fixed current chain, both stock stopping conditions are monotone in the kept weight, so chains that can stop the scan form a prefix. Its boundary only advances as the current weight decreases. The prefix is scanned in stock order and stops at the same first significant overlap. If it has no significant overlap, no later comparison can stop the scan: the remaining effects are setting unset `first` fields to the current index and determining whether any significant overlap exists. Already shadowed chains need at most a search for one overlap. Other option or interval values use the unchanged stock loop, preserving its conditional arithmetic evaluation.

Each thread reuses its scratch allocations across reads. Worst-case disjoint intervals can still require quadratic overlap searches; the change removes repeated work on already shadowed chains in repeat-rich inputs. There are no new runtime controls or FP/ISA flag changes. FNCOL0 behavior is untouched.

## Validation

`test/chain_flt_test.cpp` compiles the production implementation and compares it with the frozen base filter, including retained chain order, weights, `first`, `kept`, ALT status and seed identity. It covers 93,601 cases / 6,600,990 chains: all 720 permutations of a six-chain adversarial set, randomized permutations, dense and disjoint overlaps, nested intervals, equal weights, primary/ALT mixes, repeated scratch reuse and multiple read groups. Drop ratios: -1, -0.1, 0, 0.1, 0.5, 0.9, 1, 1.5, infinity and NaN; max-chain gaps: 1, 50, 151 and 10000; mask levels: 0, 0.5 and 1; extension limits: 1 and 50. PASS. Build/run instructions are at the top of the test. The complete frozen reference function was also compared with `7418c7b` and matched exactly after normalizing line endings (`tmp/fr1/oracle-audit.log`).

The AVX-512 build passed with GCC/G++ 15. The objdump FMA audit against `build/stock/bwa-mem2.avx512bw` passed: ordered instructions, register operands and referenced eight-byte constants match in `mem_approx_mapq_se` (5), `mem_pestat` (8), and `mem_pair` (1). Evidence: `tmp/fr1/fma-audit.log`.

The clean five-ISA `make multi` build passed (SSE4.1, SSE4.2, AVX, AVX2, AVX-512BW). Its AVX-512 executable matches the initial tested executable byte-for-byte (MD5 `a25b3d3a2d871c384b14c515ed5df122`). Build logs: `tmp/fr1/build.log`, `tmp/fr1/build-multi.log`.

## Strict identity matrix

Every comparison uses `bench/cmp_strict.sh`: ordered bytes with only `@PG` removed, at matching `-t` and `-K`.

| Set | Threads | K | Result | RSS GB | Log directory under `tmp/fr1/runs/` |
|---|---:|---|---|---:|---|
| S | 4 | 100000000 | PASS | 17.675 | `id-S-t4-K1e8` |
| M | 4 | 100000000 | PASS | 19.783 | `iter-M` |
| L | 16 | 100000000 | PASS | 20.100 | `id-L-t16-K1e8` |
| L | 8 | default | PASS | 19.396 | `id-L-t8-defK` |
| L | 16 | default | PASS | 21.681 | `time-L-t16-p1-fr1` |
| L | 32 | default | PASS | 26.053 | `id-L-t32-defK` |
| M | 8 | default | PASS | 19.299 | `id-M-t8-defK` |
| M | 16 | default | PASS | 20.775 | `id-M-t16-defK` |
| M | 32 | default | PASS | 23.282 | `id-M-t32-defK` |

Extra option paths against newly generated `build/stock-z` output:

| Case | Result | Evidence under `tmp/fr1/` |
|---|---|---|
| chr21-D0 | PASS | `chr21-D0.identity.json` |
| chr21-D09 | PASS | `chr21-D09.identity.json` |
| chr21-G50 | PASS | `chr21-G50.identity.json` |
| alt-default | PASS | `alt-default.identity.json` |
| alt-D0 | PASS | `alt-D0.identity.json` |
| alt-D09 | PASS | `alt-D09.identity.json` |
| alt-G50 | PASS | `alt-G50.identity.json` |
| GRCh38 M, 4T, K=100000000, D=0.9 | PASS | `runs/M-D09-fr1/identity.json` |

The chr21 inputs are 10,000 simulated pairs with mixed read lengths of 1–301 bp (`tmp/p7smem/simA_R{1,2}.fq`). The tiny ALT case contains a 12 kb primary contig and an 11 kb alternate contig with a homologous segment, divergent tail, `.alt` file, and 800 pairs drawn from both contigs. Both arms use 4T and K=100000000. Both aligners report `Read 1 ALT contigs`, confirming that the ALT annotation was loaded. Inputs and index are retained under `tmp/fr1/alt/`.

Chain dump builds use the same base library, replacing only `bwamem.o` with the base or changed source compiled with `BWAOPT_CHAIN_DUMP`. Sorting dump lines removes worker scheduling order; each line already hashes chain/seed order within its read. Both pre-filter and post-filter hashes agree:

| Set | Lines per arm | Sorted SHA-256, both arms |
|---|---:|---|
| S | 400000 | `35f04e0f683ea6a28aff641f304613696f4e3c229c72593be834c18ba5707ad9` |
| M | 4000000 | `1f5580638f5f2e12bc619375435a45e1f01652409431f9df91c24edbca8f923a` |

## Three interleaved L/16T pairs, default K

Arms: `build/final/bwa-mem2.avx512bw` followed by `tmp/fr1/bwa-mem2.avx512bw` in each pair. CPU set is CPUS16 from `bench/cpuset.sh`: `46-48,53-55,60-62,67-69,74-77`. Times are seconds; stage times are per thread. Other kernel = KERNEL - SMEM - SAL - BSW, calculated from printed timers (0.01 s rounding). Ratios are changed/base, so lower is faster. Every timed arm also passed the default-K L/16T golden.

| Pair | Other base | Other changed | Saved | Ratio | PROCESS base | PROCESS changed | Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4.97 | 2.36 | 2.61 | 0.475 | 76.27 | 74.28 | 0.974 |
| 2 | 4.93 | 2.33 | 2.60 | 0.473 | 76.00 | 74.80 | 0.984 |
| 3 | 5.08 | 2.36 | 2.72 | 0.465 | 77.24 | 75.22 | 0.974 |

| Pair | Wall base | Wall changed | Ratio | User CPU base | User CPU changed | Ratio | RSS base GB | RSS changed GB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 81.25 | 79.21 | 0.975 | 1151.86 | 1116.13 | 0.969 | 21.665 | 21.681 |
| 2 | 80.96 | 79.79 | 0.986 | 1152.67 | 1116.91 | 0.969 | 21.639 | 21.702 |
| 3 | 82.18 | 80.20 | 0.976 | 1159.38 | 1118.49 | 0.965 | 21.656 | 21.675 |

Gate: **PASS**. Other kernel 2.33–2.36 s/thread; savings 2.60–2.72 s/thread (median 2.61). Required: <=2.6 s/thread and >=1.5 s/thread saved, with zero differences.

## Resource record

All GRCh38 alignments used `bench/run_bwa.sh`, `BWAOPT_CAP=rlimit` (40 GiB address-space ceiling), the blocking shared `tmp/heavy.lock`, and >=30 GiB MemAvailable at start. The minimum recorded admission across alignment and small-reference runs was 132.76 GiB. Small-reference runs used `bench/policy.py` lock, memory check and capped execution on CPUs 158-161. Compiles used nice 19, -j4, CPUs 158-161, and TMPDIR under `tmp/fr1`.

Default-K L/8T RSS: 19.396 GB (18.063 GiB), below 29.6 GB. Largest measured GRCh38 RSS across these runs: 26.053 GB. Matching large SAMs were deleted after their strict checks; hash dump files were deleted after comparison. Per-run commands, timing, user CPU, RSS, memory admission and identity evidence remain in `tmp/fr1/runs/`; option-case resource/time logs remain in `tmp/fr1/`.

This report covers the FR1 acceptance matrix and three-pair L/16T gate. Combined-change release sign-off (including 18 physical cores and chr20) belongs to the lead integration run.

## Review fixes

The fast path now requires `0 <= min_seed_len <= INT_MAX/2`, a finite nonnegative `drop_ratio`, and `0 <= cbeg <= cend` for every chain in the sequence group. Endpoint collection checks interval validity without subtracting endpoints. Any failed condition selects the original pairwise loop unchanged, so the optimized prefix test never introduces an evaluation of the seed shift or span subtraction outside those preconditions. A source comparison confirmed the fallback loop is unchanged (`tmp/fr1b/fallback-audit.log`). A short comment states the growing stopping-prefix invariant and its two cases: stop at the first significant prefix overlap, or update unset `first` fields and determine suffix-overlap existence. The algorithm remains worst-case quadratic and fast on typical repeat-rich inputs.

Added the review's primary, single-seed disjoint chains `[0,100)` / `[200,250)`, weights 100 / 50, `drop_ratio=0.9f`, `min_chain_weight=0`, and `min_seed_len=-1`. Both must remain `kept=3, first=-1`. The same case checks `INT_MIN`, zero, `INT_MAX/2`, `INT_MAX/2+1`, and `INT_MAX` thresholds. Two malformed-interval cases exercise span overflow that the stock loop skips (a reversed interval, and a negative-to-positive span excluded by the ALT rule); both arms retain borrowed seed storage.

The ordinary and UBSan differential tests each passed **93,609 cases / 6,601,006 input chains**. UBSan used `-fsanitize=undefined -fno-sanitize-recover=undefined` with the documented C++17/O2 build command. As a sensitivity check, the same revised test compiled against the unfixed `3f4b8e7` source failed at `min_seed_len=-1` with `runtime error: left shift of negative value -1` (expected exit 1). Logs and executables: `tmp/fr1b/{unit,ubsan,unfixed-ubsan}{-build,}.log` and `tmp/fr1b/chain_flt_test*`.

The production AVX-512 build passed with unchanged compiler/FP/ISA flags; the FMA audit again matched the stock instruction sequences and constants in all three audited functions (`tmp/fr1b/build.log`, `tmp/fr1b/fma-audit.log`). Builds and unit runs used CPUs 158–161 at nice 19; make used `-j4`, and compiler TMPDIR was `tmp/fr1b`.

Inherited empty-after-minimum-weight-filter behavior remains unchanged, including the potential resurrection of a borrowed chain or use-after-free for owned seeds. This change neither repairs nor claims validation of that stock defect; it needs a separate fix.

All rerun alignments used 16 threads on `46-48,53-55,60-62,67-69,74-77`, through `BWAOPT_CAP=rlimit bench/run_bwa.sh`, which acquired `tmp/heavy.lock` itself. Each passed `bench/cmp_strict.sh` against the matching golden, with only `@PG` removed. Large SAMs were deleted after the successful comparisons. The fixed executable MD5 is `72e86511119cc77e6817b1fb78b29489`; source diff and provenance are retained in `tmp/fr1b/`.

| Rerun / identity | Strict | Wall s | User CPU s | RSS GB | MemAvailable at start GiB | Evidence under `tmp/fr1b/runs/` |
|---|---|---:|---:|---:|---:|---|
| M fixed, K=100000000, 16T | PASS | 24.59 | 281.04 | 19.889 | 136.08 | `id-M-t16-K1e8` |
| L fixed, default K, first, 16T | PASS | 83.82 | 1152.24 | 21.768 | 134.50 | `id-L-t16-defK` |
| L pre-fix control, default K, 16T | PASS | 79.19 | 1117.18 | 21.653 | 135.73 | `control-L-t16-defK-unfixed` |
| L fixed, default K, repeat, 16T | PASS | 79.27 | 1118.09 | 21.670 | 134.05 | `time-L-t16-defK-fixed-r2` |

The first fixed L run was slower across unchanged stages too (SMEM 15.49, BSW 22.82, SAM 22.41 s/thread). To resolve that variability, one pre-fix FR1 control was run immediately afterward, followed by one fixed repeat. All three results are retained below; both comparisons share the same control and are not independent pairs. Other kernel is again KERNEL - SMEM - SAL - BSW using printed timers. Ratios are fixed/pre-fix, so lower is faster.

| Comparison | Other control s/thread | Other fixed s/thread | Ratio | PROCESS control s | PROCESS fixed s | Ratio | Wall ratio | User CPU ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First fixed / adjacent control | 2.31 | 2.50 | 1.082 | 74.20 | 78.44 | 1.057 | 1.058 | 1.031 |
| Adjacent control / fixed repeat | 2.31 | 2.36 | 1.022 | 74.20 | 74.35 | 1.002 | 1.001 | 1.001 |

The fixed repeat's other-kernel time is **2.36 s/thread**, matching the earlier three-pair FR1 range of 2.33–2.36. Against the fresh control, total wall differs by +0.10% and user CPU by +0.08%; the derived other-kernel difference is +0.05 s/thread (+2.2%, with 0.01 s component rounding). This spot-check supports performance neutrality at the run level and preserves the <=2.6 s/thread stage gate; it is not a new multi-pair precision estimate. Both fixed L runs met that stage gate, and every requested identity and sanitizer check passed.
