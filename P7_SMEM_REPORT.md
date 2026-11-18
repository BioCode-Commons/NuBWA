# P7 / SMEM round 2: k-mer table, fast sort, inlined state machine

Branch `p7-smem2`, based on `opt` 82b720d. Commits:

| commit | content |
|---|---|
| `a7a5cc8` | 12-mer forward-interval table, used by all three passes; counting sort replacing qsort + per-read introsort; forced inlining of the slot state machine; pass-4 (sorted) SMEM dump; test-only rotation A/B and `-DSMEM_STATS` counters |
| `7011d5e` | `test/smem_diff.sh` covers the table and the sort; `test/smem_sort_test.cpp` |
| `74a1668` | runtime table k (`BWAOPT_SMEM_KMER_K`) and per-pass mask (`BWAOPT_SMEM_KMER_PASSES`); the defaults are unchanged |
| (this file) | report |

**Identity: no differences.** All strict checks pass: GRCh38 S/M/L at `-K 1e8`, L at the default K with 16T and 8T; all 25 L runs of this round (base and new, several configurations) are strict-identical. SMEM dumps match the original kernels at every pass, including the sorted array. Section 2 has the details.

**Speed: this round reached only part of the target.** On L at 16T, total SMEM time fell by about 8% in paired runs: pass 3 is about 30% faster and the sort about 70% faster. Pass 1 and pass 2, which make up about 80% of SMEM, did not get faster. The 11-12 s target is not met. Section 4 explains why and lists what was tried.

## 1. Changes

### 1.1 k-mer forward-interval table (`FMI_smem_batch.cpp`, hook in `FMI_search::load_index`)
- **Contents.** Levels L = 1..12. Each level holds, for every L-mer P, the forward interval (k, l, s) that the kernels hold after starting at P[0] and extending forward over P[1..L-1].
  - Level 1 uses the count-based initialisation.
  - Level L+1 comes from level L through the stock `FMI_search::backwardExt`, called exactly as the kernels call it: swap k/l, extend with 3-a, swap back.
  - Empty intervals (s = 0) are extended too. Pass 3 keeps extending them while the seed is shorter than `minSeedLen`, so their values matter.
  - The table therefore holds by construction what the stepwise extension produces.
- **Size.** Entries are packed into 16 bytes: k, l and s each get 40 bits. The build checks that every value fits; if one does not, it falls back to no table. Total: 22.4 M entries, 341 MiB.
- **Build.** Level by level at index load, parallel over parents with `nthreads` threads, with cp_occ prefetch. Measured: 0.12-0.39 s at 16 threads (typically 0.13 s), 0.21 s at 8 threads.
  - It follows the index THP policy (`BWAOPT_THP`).
  - It is not built when `BWAOPT_SMEM_IMPL=stock` or `BWAOPT_SMEM_KMER=0`.
  - No cache file is needed.
- **Passes 1 and 2.** When an SMEM search starts at x, the leading ACGT run q[x..x+L) is looked up, with L = min(12, read end, first N). The search then prefetches the table lines and yields. One step then emulates the L-1 forward steps from the table values with exactly the same control flow:
  - `prev[]` pushes happen when s changes;
  - the search ends early when s < minIntv, with `nextX = j`;
  - otherwise normal stepping continues at x+L.
- **Pass 3.** Each seed start looks up its leading run. Because `minSeedLen` (20) is larger than L, no step inside the run can end the seed, so only the level-L entry is fetched: one line instead of 11 extension steps. For `minSeedLen <= L` all levels are emulated. The comparison is done in the stock unsigned arithmetic.
- **Switches.** `BWAOPT_SMEM_KMER=0` disables the table. `BWAOPT_SMEM_KMER_K=2..12` sets k (default 12). `BWAOPT_SMEM_KMER_PASSES=<mask>` selects passes (default 7). The `[SMEM]` line prints `kmer=<k>`.

### 1.2 SMEM sort (`FMI_search::sortSMEMsFast`, call site in `mem_collect_smem`)
- **Stock order.** Stock runs qsort(compare_smem: rid, m, n desc) and then a per-read ks_introsort(intv_lt1: m, n). The combined result is ordered by (rid, m, n) ascending; only entries with equal (rid, m, n) can depend on the algorithm.
- **New sort.** A stable counting sort by rid into scratch, then a per-read sort on m<<32|n: insertion sort up to 24 entries, `std::sort` above that.
- **Ties.** Every tie is checked to have identical k, l and s. If one ever does not, the array is left untouched, the stock sort runs for that block, and a one-time note is printed. This never happened in any test.
- **Test.** `test/smem_sort_test.cpp` compares against the stock code on 3,000 random arrays: long reads, tiny arrays, duplicate entries, and 596 planted tie mismatches, all of which fell back correctly. Result: 0 failures.
- `BWAOPT_SMEM_FASTSORT=0` keeps the stock sort.

### 1.3 Forced inlining of the per-slot lambdas
Adding the table paths made GCC move the per-slot step lambdas out of line. Each call then reached the captured state through the closure, which made pass 1 about 2x slower and pass 2 about 1.8x slower in in-process A/B.

The fix is `__attribute__((always_inline))` on the state-machine lambdas. The base binary happened to inline everything, so this fix only keeps the new code as fast as base; it is not a gain by itself. It does make the codegen robust to future edits. A paired check with the same binary and no table matches base on pass 1 and 2.

### 1.4 Dumps and test hooks
- `BWAOPT_SMEM_DUMP` now also writes pass 4, the sorted SMEM array, so the sort is checked record by record.
- `BWAOPT_SMEM_ROTATE=v0,v1,...` (test only) runs each thread's blocks in rotation over variants, such as no table or a K override (bits 4-6), and prints cycles per read per pass for each variant at exit. Output is unaffected.
- `-DSMEM_STATS` adds work counters.

## 2. Identity

### 2.1 Small references (CPUs 162-163, `test/smem_diff.sh`)
Each run covers 4 configurations: stock kernels, batched SIMD with table and fast sort, batched scalar with table and fast sort, and batched SIMD without table or fast sort. Dumps are compared exactly for passes 1-4, and SAMs byte for byte.

| input / reference | result |
|---|---|
| simulated edge set (100k pairs; N runs, single Ns, lengths 1-301, random reads) / chr21 | dumps identical: R1 383,871, R2 213,802, R3 1,034,687, R4 1,632,360 records. SAMs identical to the stock kernels and to **stock-z** |
| simulated set, 10k pairs, with table k = 8 and k = 10 | identical |
| same, with rotation of all A/B variants | identical |
| 40 single-end reads of 150-70,001 bp / 300 kb reference | identical (the stock binary segfaults on this set, as in P3) |
| 1,024 single-end 30 kb reads (enc_qdb-growth trigger) / 300 kb reference | identical, also to stock-z |
| S reads (100k pairs) / chr21, 2T, plain and with `BWAOPT_TEST_SMEM_CAP=1000 BWAOPT_TEST_SMEM_REALLOC=1` (1,172 re-allocations) | byte-identical to stock-z |
| avx2 build (`occ=scalar`) / chr21 | identical, also to the stock avx2 binary |
| sse41 build / chr21 | identical |

`make multi` builds every ISA without errors.

### 2.2 GRCh38 (harness, `bench/cmp_strict.sh`)

| run | binary | result |
|---|---|---|
| S 8T K1e8 | a7a5cc8 | STRICT_IDENTICAL |
| M 16T K1e8 | a7a5cc8; plus 9 rotation runs of intermediate builds | all STRICT_IDENTICAL |
| L 16T K1e8 | 3 a7a5cc8 runs, 6 runs of the passes/k builds, 6 base runs | all STRICT_IDENTICAL |
| L 16T default K | a7a5cc8 | STRICT_IDENTICAL vs `defK/L.t16.sam` |
| L 8T default K | a7a5cc8 and base | STRICT_IDENTICAL vs `defK/L.t8.sam` |
| S 8T SMEM dumps, `IMPL=stock` vs new | a7a5cc8 | dumps byte-identical for all passes: R1 523,978, R2 1,186,455, R3 1,187,382, R4 (sorted) 2,897,815, 800,000 C |

Final-HEAD (`74a1668`) reruns of S, M, L defK 16T and 8T: see section 2.3.

### 2.3 Final HEAD reruns
Binary = HEAD `74a1668` (byte-identical to the worktree build).

| run | result | RSS (GiB) |
|---|---|---|
| S 8T K1e8 | STRICT_IDENTICAL | 16.84 |
| M 16T K1e8 | STRICT_IDENTICAL | 18.94 |
| L 16T default K | STRICT_IDENTICAL vs `defK/L.t16.sam` | 20.56 |
| L 8T default K | STRICT_IDENTICAL vs `defK/L.t8.sam` | 18.40 (base 18.07) |
| chr21 simulated set, 4 configurations + stock-z | all dumps (passes 1-4) and SAMs identical |  |

## 3. Performance

### 3.1 End to end, L, 16T, `-K 1e8`
Seven interleaved base/new pairs on CPUS16. Base is `opt` 82b720d. New is the table with k = 12 on all passes: 3 runs of a7a5cc8 and 4 runs of the same code built with the runtime switches.

Values are per-worker seconds, as the median of 7 runs. The ratio column is the median of the 7 paired ratios.

| | base | new | paired ratio |
|---|---|---|---|
| SMEM total | 15.79 | 15.03 | **0.917 (-8%)** |
| pass 1 | 5.66 | 5.98 | ~+5% (noise ±5%; see 4.3) |
| pass 2 | 6.34 | 6.66 | ~+5% |
| pass 3 | 2.90 | 2.03 | **0.70** |
| sort | 0.84 | 0.25 | **0.30** |
| PROCESS | 95.8 | 95.8 | 1.00 (within noise) |
| wall | 100.8 | 101.3 | ~1.00 |

The host was heavily loaded (load average 60-80). BSW alone varied between 28.8 and 34.3 s across runs. The SMEM saving, about 0.8 s per worker or 0.8% of PROCESS, is below the run-to-run noise of PROCESS.

### 3.2 In-process A/B (rotation per block; GRCh38 M, 16T; cycles per read)
Each run below is a single process, so the variants within a run are directly comparable.

| variant | pass1 | pass2 | pass3 | sort | total |
|---|---|---|---|---|---|
| table + fast sort (default; slots 4 and 0 of the run) | 23.6k | 27.1k | 8.1k | 1.0k | 59.8k |
| no table | 24.6k | 27.5k | 13.1k | 1.1k | 66.3k |
| table + stock sort | 23.7k | 27.1k | 8.1k | 3.6k | 62.5k |
| K = 8 / 12 (default 16) | 23.7-23.9k | 26.0-27.2k | 7.9-8.2k | 1.1k | 59.0-60.2k |

### 3.3 Memory and load time
- **RSS.** L 8T default K: base 18.07 GiB, new 18.39 GiB (+0.32 GiB, the table). L 16T K1e8: 18.7 → 19.0 GiB. This is far below the 29.6 GB cap at 8T.
- **Load time.** The table build takes 0.12-0.39 s at 16T (typically 0.13 s) and 0.21 s at 8T. The harness index-load median rose from 1.78 to 2.11 s (+0.33 s, which includes page-faulting the 341 MiB).
- **Smaller k.** With `BWAOPT_SMEM_KMER_K=10` the table is 21 MiB and builds in 0.01 s, but pass 3 then saves less (2.22 s vs 2.03 s at L16).

## 4. What did not help, and why pass 1/2 did not move

### 4.1 Work profile (GRCh38 S, 200k reads, `-DSMEM_STATS`)

| | items | forward steps computed | via table | backward steps | backward ext ops |
|---|---|---|---|---|---|
| pass 1 | 200k reads | 25.9M | 4.1M levels | 3.5M | 33.5M |
| pass 2 | 300k | 4.2M | 3.3M levels | 7.6M | **111.8M** (15 entries per step) |
| pass 3 | 200k reads | 12.8M | 1.47M seed starts | - | - |

- **Pass 2.** 89% of pass-2 work is backward extension of `prev[]` entries. The table cannot replace these, because the strings are long (repeats keep s >= minIntv for many bases). The ops share cp_occ lines heavily: 56M distinct lines for 92M computed ops.
- **Pass 1.** The forward chains mostly extend unique matches far beyond 12 bases, so the table removes only about 14% of forward steps there.

### 4.2 Sensitivity experiments (rotation, M 16T)
- **Doubling the extension arithmetic** (the same ext computed twice per op): pass 1 +27%, pass 2 +40%, pass 3 +20%.
- **Adding one random cp_occ prefetch per op:** +35% in total.

Both compute and DRAM lines (or TLB walks) therefore matter, and neither dominates. The lines that remain are for long strings, which no table can cover. Short strings have intervals whose boundary lines are already cache-hot.

### 4.3 Tried and dropped (all exact)

| idea | result |
|---|---|
| (b) phase-grouped dispatch: separate lists of TAB/FWD/BWD slots, one step each per sweep | no gain (135.1k vs 134.9k cycles per read), but measured while the out-of-line codegen (1.3) was present, so not conclusive. Its extra call sites made that codegen worse; removed |
| (c) de-duplicating cp_occ prefetches of nested `prev[]` entries | no gain (94.9k vs 92.1k); removed |
| backward-phase table use: short strings in the BWD phase served from the table | Proven exact: every non-empty entry's backward extension was verified against the table at build time. 34% of pass-1 and 18% of pass-2 BWD ops would come from the table, but there was no measurable gain, because those lines are already cache-hot. Removed |
| leaner SIMD extension: `vpsrlvq` instead of mask loads, single-lane l by masked reduce | -1.5% (within noise of the end-to-end runs); not shipped |
| branchless keep in the BWD loop | no gain |
| K = 8 / 12 / 24 / 32 | flat within 1-2%; K stays 16 |
| table only in pass 3, or k = 10/11 (to rule out L3 pollution by the 341 MiB table) | within noise of k = 12 on all passes |

The pass-1/2 numbers for the new binary in 3.1 are about 5% above base in 5 of 7 pairs. The same binary without a table matched base, and table-only-pass-3 and k = 10 showed the same small offset. That points to run-to-run noise or a small global cache effect, not to the table work itself; the rotation A/B shows the table *saving* about 3% in pass 1/2. If a quieter host confirms the offset, `BWAOPT_SMEM_KMER_PASSES=4` keeps the pass-3 gain alone.

### 4.4 Remaining options for SMEM (not done here)
1. **THP for cp_occ** (`BWAOPT_THP=1`, owned by P1). P3 measured -12% in SMEM, matching the TLB-walk cost seen above. This is the largest single lever left.
2. **AVX512-VPOPCNTDQ** for the occurrence count (Zen 4 has it). It needs per-TU flags with runtime dispatch (plan round 3). The LUT popcount is about 7 of the ~40 µops per extension, so it is worth a few % of pass 1/2.
3. Algorithmic reduction of pass-2 BWD work would need non-stock search logic. The algorithm keeps every distinct-s entry alive until it drops below minIntv, so an exact algorithm cannot skip them.

## 5. Review fixes (Astra step review: merge after fixes)

1. **`test/smem_diff.sh` is now reliable under any inherited environment.**
   - Every run sets `BWAOPT_SMEM_IMPL/_SIMD/_K/_KMER/_KMER_K/_KMER_PASSES/_FASTSORT` explicitly and clears `BWAOPT_SMEM_ROTATE` (`env -u`).
   - The binary's `[SMEM]` line now prints the effective settings, including the overrides: `... kmer=12 passes=7 sort=fast rotate=none`. Every run asserts that line.
   - Rotation is tested in its own run, `rot`, with `BWAOPT_SMEM_ROTATE=0,1,256,16,32`: table on and off, stock sort, K = 8 and 12. The run asserts `rotate=0,1,256,16,32` and that at least one no-table block ran.
   - Check: with `BWAOPT_SMEM_ROTATE=257 BWAOPT_SMEM_KMER_PASSES=0 BWAOPT_SMEM_FASTSORT=0 BWAOPT_SMEM_KMER=0` exported, the script still runs and asserts the intended configurations, and everything is identical. Run directly with such an environment, the binary prints `passes=0 ... rotate=257`, so a bypass is visible.
2. **The pass-3 per-level stop path is now covered.**
   - Alignment options are a parameter (`SMEM_DIFF_OPTS`), and `test/smem_diff_opts.sh` runs a 15-set option matrix: `-k 1/5/11/12/13/19`, then `-k 1 -y 1000`, `-k 5 -y 2`, `-k 11 -y 1`, `-k 11 -y 100000`, `-k 12 -y 50`, `-k 13 -y 1000`, `-k 19 -y 1`, `-k 19 -y 0` and `-k 8 -y 0`.
   - Input: 2,000 pairs of the simulated edge set on chr21, which contains N runs, single Ns, reads of 1-301 bp and random reads.
   - Each set checks the 5 configurations and stock-z. Result: **all identical**, dumps for passes 1-4 and SAMs.
   - New `-DSMEM_STATS` counters show the paths really run. Examples:

     | options | table starts | per-level loop completed | stops in the loop | of which empty |
     |---|---|---|---|---|
     | `-k 1` | 44,305 | 16,462 | 27,843 | 92 |
     | `-k 5 -y 2` | 33,823 | 30,816 | 1,672 | 295 |
     | `-k 11 -y 1` | 9,282 | 8,433 | 200 | 200 |
     | `-k 11 -y 100000` | 47,323 | - | 42,688 | 473 |
     | `-k 12` / `-k 13` | | fast path only | | |

   - Pass-1/2 table stops: 401 in pass 1 and 204-4,528 in pass 2, depending on `-k`.
   - Prefixes cut short by an N or the read end come from the edge set's N runs and short reads.
3. **Exhaustive table check.** With `BWAOPT_SMEM_KMER_VERIFY=1`, every k-mer of every length 1..12 (22,369,620) is recomputed from scratch, not from its table parent.
   - Each starts from the count-based 1-mer interval the kernels use and takes one forward step per base, both with the stock `backwardExt` and with the kernels' `bwd_ext_simd`. The result is compared with the table's k, l and s.
   - Results:
     - 300 kb reference: 0 mismatches, of which 20,849,871 are empty intervals (6.2 s);
     - chr21: 0 mismatches, of which 5,428,250 are empty intervals (6.7 s).
   - Also checked: the 1-mer intervals equal one backward step from the full interval.

Post-fix checks with the review-fix binary:
- the full simulated set (100k pairs) through the new `smem_diff.sh` (5 configurations, rotation included, plus stock-z): all identical;
- GRCh38 S 8T K1e8: STRICT_IDENTICAL.

The kernel code paths are unchanged by these fixes. They only change the config print, the test hooks and the scripts.
