# P3 / B1: interleaved SMEM seeding

Branch `p3-smem` (base `opt` = upstream 97978f9 plus the gcc-15 safestringlib fix).

**Identity: no differences found.** In every test below, the SMEMs from each pass of
`mem_collect_smem` match stock exactly, both in content and in order. Since the review
round, every SAM check is byte-for-byte after removing `@PG` (`bench/cmp_strict.sh`, or the
same `grep -v '^@PG' | cmp` inside `test/smem_diff.sh`). The SAM output matches the stock
binary and the GRCh38 goldens. Section 5 covers the review fixes; section 2 has the latest
test matrix, which uses the final HEAD binaries.

## 1. Design

### Problem
`getSMEMsOnePosOneThread`, `getSMEMsAllPosOneThread` and `bwtSeedStrategyAllPosOneThread`
process one read at a time. Each forward or backward extension (`backwardExt`) reads two
random 64-byte `cp_occ` lines from a 6.2 GB table, and the next step depends on the result.
Every step therefore waits for DRAM and a TLB walk. The existing prefetch is issued
right before the line is used, so it hides almost nothing.

### Interleaved state machines (`src/FMI_smem_batch.cpp`)
Each thread keeps K slots (`BWAOPT_SMEM_K`, default **16**, maximum 256). Each slot is a
small state machine that runs one *item*:

| pass (caller in `mem_collect_smem`) | item | per-slot state |
|---|---|---|
| 1 SMEM (`getSMEMsAllPosBatched`) | one read: all of its SMEM searches (rounds), x = 0 .. len | phase FWD/BWD, j, x, next_x, current SMEM, `prev[]` |
| 2 re-seeding (`getSMEMsOnePosBatched`) | one (rid, query_pos, min_intv) entry | same as pass 1, single round |
| 3 LAST-like (`bwtSeedStrategyBatched`) | one read: forward-only seeds over all start positions | x, j, next_x, current seed |

A slot executes the stock arithmetic step by step. A step is one forward extension, or
one backward-extension pass over all `prev[]` entries at position j. Everything that needs
no memory runs ahead eagerly: ambiguous bases, end of read, the switch from FWD to BWD,
reversing `prev[]`, emitting the final SMEM, and starting the next round or next item.
When the slot reaches a step that needs `cp_occ`, it issues `_mm_prefetch(T0)` for every
line that step will touch, then yields:

- FWD: two lines, at `l` and `l+s`.
- BWD: two lines per `prev[]` entry, at `k` and `k+s`.

The driver loop runs one step per active slot in round-robin, so up to K slots x 2..2*numPrev
misses are in flight while the other slots compute. A slot that finishes its item
commits the output and loads the next item. When no items are left, it retires and its
place is taken by the last active slot.

### Output order
Slots finish out of order. Each slot therefore buffers its item's SMEMs (pass 1 also
records the output count of each round), then appends them to a thread-local arena. At the
end, the outputs are emitted in exactly the stock order:

- pass 1: round-major (every read's 1st SMEM search, then every read's 2nd, and so on), with reads in index order within a round. This is exactly the order of the active-list loop in `getSMEMsAllPosOneThread`.
- pass 2: item order. `query_pos_array[i] = next_x` is written as in stock.
- pass 3: read order, start positions ascending.

`matchArray` is therefore byte-identical to stock before `sortSMEMs`.

**Is order relevant downstream?** Probably not. `sortSMEMs` runs `qsort` (not stable)
keyed on (rid, m, -n), and then a per-read `ks_introsort` keyed on (m, n). The bi-interval
(k, l, s) is a function of the substring, so two entries with equal (rid, m, n) should be
identical, and the sorted result should not depend on input order. Keeping the stock order
costs one copy (about 32 B per SMEM), so the original order is preserved anyway, and the
differential test can check exact sequences, not just multisets.

### Occurrence counting (`bwd_ext_simd`, measured separately)
The batched path inlines its own `backwardExt` with identical arithmetic:

- Both checkpoint lines go into one zmm (count[4] | bits[4] for sp and ep).
- The bits are masked with the broadcast `one_hot_mask`.
- All eight popcounts are done at once. The default `-mavx512bw` build uses a vpshufb nibble LUT plus vpsadbw; builds with AVX512VPOPCNTDQ (e.g. `-march=znver4`) use `vpopcntq`.
- k, s and l for the chosen base are derived with a lane suffix sum and `vpermd` extracts.

`BWAOPT_SMEM_SIMD=0` selects the scalar macro version (`GET_OCC`, identical to stock).

A third variant, branchless scalar with cmov selects, was tried and was slower than SIMD,
so it was not kept.

### Switches, debugging and profiling
- `BWAOPT_SMEM_IMPL=stock|batched` selects the original kernels, which are still in `FMI_search.cpp`, or the interleaved ones (the default). Any other value is an error.
- `BWAOPT_SMEM_K` sets the interleave width (default 16). `BWAOPT_SMEM_SIMD=0|1` selects the occurrence count; it is always scalar in non-AVX512BW builds.
- Each run prints its effective configuration once to stderr, e.g. `[SMEM] kernels=batched K=16 occ=simd simd_build=1`.
- `BWAOPT_SMEM_DUMP=<file>` writes, per pass and block:
  - `R <block> <pass> <ordinal> <read> <mate> <name> <m> <n> <k> <l> <s>` for every SMEM, in output order;
  - `C <block> <pass> <read> <mate> <name> <count>` for every read, including reads with 0 SMEMs.
  - Block and read ids are global read indices, so they do not depend on the thread count.
- `test/smem_dump_cmp.py A B` canonicalises both dumps with GNU sort on (block, pass, type, ordinal) and compares the full records byte for byte; there is no hashing. This checks content and per-block/pass order at any thread count, and it also checks the C counts against the R records.
- `test/smem_diff.sh` runs three configurations, each with every switch set explicitly: stock kernels, batched SIMD, batched scalar. It asserts each run's `[SMEM]` line, compares every dump with the stock-kernel dump, and compares every SAM byte for byte with the stock-kernel run and, optionally, with an independent stock binary. It accepts paired or single-end input.
- Test hooks, off by default:
  - `BWAOPT_TEST_SMEM_CAP=<entries>` shrinks the initial SMEM and read buffers.
  - `BWAOPT_TEST_SMEM_REALLOC=1` forces both matchArray re-allocations inside `mem_collect_smem` on every block.
- The runtime profile now prints per-pass sub-timers under "SMEM compute": pass1, pass2, pass3 and sort.

### Commits
1. `c57a910` Interleave SMEM search across reads (all three passes), plus the dump and stock switch.
2. `f95d3f7` AVX-512 occurrence counting for the interleaved kernels, plus `test/smem_diff.sh`.
3. `4ce6f85` Per-pass SMEM sub-timers in the runtime profile.
4. `88f2573` Default K = 16, chosen from the GRCh38 sweep below.
5. `12cfaa2` This report.

Review fixes (section 5):

6. `f4e7b28` [1] Build the AVX-512 occurrence count only with `__AVX512BW__`; other ISAs use the scalar batched path.
7. `30fbed4` [2] Keep the pass-2 SMEMs when matchArray grows before pass 3 (inherited bug).
8. `ae284db` [3] Track enc_qdb and per-item buffer capacities separately (inherited enc_qdb overflow), plus the `BWAOPT_TEST_SMEM_CAP` hook.
9. `282b828` [6] int32 query positions in every pass and in the caller.
10. `3a9487e` [7] Bounded scratch: sparse round records, per-item prev[], no pass-3 prev or round data, 4 MiB TLS cap.
11. `a3c7b36` [5] Exact dump records and comparator; `[SMEM]` configuration line; strict `BWAOPT_SMEM_IMPL` values.
12. `654058d` [4] `test/smem_diff.sh`: explicit configuration, assertions, check against an independent stock binary.
13. `7b74e5a` `BWAOPT_TEST_SMEM_REALLOC` test hook.
14. `4dba134` `test/smem_diff.sh`: single-end input.

The SAL prefetch precedence bug (`pos & SA_COMPX_MASK == 0`) was **not** touched, because
SAL is outside this change. It remains for B3.

## 2. Differential tests

All small-index runs used CPUs 162-163, under a cgroup `MemoryMax=4G`; peak RSS was below 1.3 GB.

### Latest matrix (after the review fixes; HEAD `4dba134` binaries from `make multi`)

Every `smem_diff` row runs three configurations: stock kernels, batched SIMD and batched
scalar. Each configuration's `[SMEM]` line matched what was requested. Dumps are compared
exactly, and SAMs byte for byte minus `@PG`, against the stock-kernel run and against the
independent stock binary.

| # | binary | input / reference | T | SMEM dumps (R records pass1/2/3, C lines) | SAM |
|---|---|---|---|---|---|
| M1 | avx512bw | S (100k pairs) / chr21 | 1 | identical: 570,400 / 883,445 / 163,079, 600,000 C | identical to stock kernels and to the **stock avx512bw binary** |
| M2 | avx512bw | S / chr21 | 8 | identical (same counts) | identical to both |
| M3 | avx512bw | S / chr21 | 16 | - | `cmp_strict` identical to the stock binary |
| M4 | avx512bw | simulated edge cases / chr21 | 1 | identical | identical to both |
| M5 | **avx2** (`occ=scalar simd_build=0`) | S / chr21 | 2 | identical | identical to both, against the **stock avx2 binary** |
| M6 | sse41, sse42, avx | tiny (10k pairs) / chr21 | 2 | identical: 57,193 / 88,152 / 16,379 | identical to both (stock avx2 binary) |
| M7 | `bwa-mem2` dispatcher | tiny / chr21 | 2 | - | launches `bwa-mem2.avx512bw` with `occ=simd` |
| H1 | avx512bw + `BWAOPT_TEST_SMEM_CAP=1000 BWAOPT_TEST_SMEM_REALLOC=1` | S / chr21 | 8 | identical | identical to both; 1,172 re-allocation messages, so every path ran |
| H2 | **pre-fix-2** build + `BWAOPT_TEST_SMEM_REALLOC=1` | tiny / chr21 | 2 | - | **differs** from the stock binary (`cmp_strict`): the dropped pass-2 SMEMs change the output |
| E1 | avx512bw | 1,024 single-end 30 kb exact reads in 2 blocks (fix-3 trigger, below) / 300 kb ref | 1 | identical: 1,024 / 121 / 1,534,790 | identical to both |
| E1-asan | ASan build of HEAD / of **pre-fix-3** | same | 1 | - | HEAD: no ASan report, and output identical to the stock binary. **Pre-fix-3: heap-buffer-overflow** writing enc_qdb (`mem_collect_smem`, bwamem.cpp:761) |
| E2 | avx512bw | 40 single-end reads of 150-70,001 bp (32767, 32768, 33000, 40000, 65536, 70001) / 300 kb ref | 2 | identical: 451 / 68 / 79,991 | identical between stock kernels and batched (SIMD and scalar). The stock binary **segfaults** (exit 139) |

`make clean; make multi CC=gcc-15 CXX=g++-15` (CPUs 162-163, -j2) builds sse41, sse42, avx,
avx2, avx512bw and the dispatcher without errors.

**E1 trigger.** Block 1 holds 512 × 30,000 bp exact reads. The kernel grows matchArray, enc_qdb
and the per-item arrays to tot_len (15,360,000). Pass 1 then grows matchArray again, to
mem_lim + num_smem1 (15,360,512). Block 2 holds 256 bp more sequence (15,360,256), which is
below the grown wsize_mem, so stock skipped the re-allocation and wrote 256 bytes past
enc_qdb. The stock binary happened to produce the same SAM anyway.

**Paired 30 kb reads** crash the *stock binary itself* in the SAM stage: a heap-buffer-overflow
in `kswv512_16` (mate rescue, bwamem_pair.cpp:652), found by ASan in HEAD too. That stage
is not touched by this branch, so the fix-3 and long-read tests use single-end input.

**ASan note.** With ASan's default fake stack (`detect_stack_use_after_return`), the `-O3`
ASan build faults on an aligned `vmovdqa64` store into the over-aligned local slot array.
The fake stack does not honour 64-byte alignment. With `detect_stack_use_after_return=0`,
or with the batch file built at `-O1`, the same input runs clean, and the non-ASan builds
produce identical dumps. This is an ASan runtime limitation, not an out-of-bounds access.

### GRCh38 (harness, `-K 100000000`, final HEAD avx512bw binary, `bench/cmp_strict.sh`)

| Run | Result |
|---|---|
| S, 8T, `BWAOPT_SMEM_IMPL=batched` + dump | `STRICT_IDENTICAL` to `golden/K1e8/S.sam` |
| S, 8T, `BWAOPT_SMEM_IMPL=stock` + dump | `STRICT_IDENTICAL` to the golden. The dumps are identical: 523,978 / 1,186,455 / 1,187,382 R records and 600,000 C lines over 1,173 (block, pass) groups |
| M, 16T, batched | `STRICT_IDENTICAL` to `golden/K1e8/M.sam`. SMEM 3.68 s per worker (before the fixes: 3.74), PROCESS 29.42 s |

The lead also checked L at 16T independently: byte-identical, wall 126.9 s vs 169.7 s for stock.

### Earlier rounds (before the review fixes; `cmp_sam.sh`, record-order-insensitive)

- chr21: S at 1, 8 and 16T and the simulated set were identical to the stock binary, and the dumps were byte-identical at 1T.
- GRCh38: S at 8T matched the golden (old hashed dump comparison: 0 mismatches). M at 8T and 16T matched the golden: K=32, the rotation build that mixed K, SIMD and stock kernels per block, the rotation + THP experiment, and the K=16 binary.

The simulated set is chr21 substrings from both strands. 30% of reads have lengths drawn
from {1, 5, 19, 20, 31, 50, 75, 100, 150, 151, 200, 250, 301}. There is a 1% substitution
rate, a 0.2% single-N rate, and N runs of up to 30 bp in 2% of reads; 1% of reads are random
sequence.

The new comparator was checked against tampered dumps: one changed `s`, two swapped records
and one changed C count are each reported as DIFFERENT.

## 3. Timings

Host: EPYC 9634 (Zen 4). The host is shared and other teams' jobs run on neighbouring and
SMT-sibling CPUs, so single-run timings vary by about +-10%. Below are the medians of three
interleaved repetitions (stock 8T, new 8T, stock 16T, new 16T) on M (1M pairs), `-K 100000000`,
CPUS8 and CPUS16. Times are seconds. SMEM is the per-worker average of the "SMEM compute"
timer, which covers all three passes plus the sort.

| T | binary | SMEM compute (reps) | PROCESS | wall | compute wall (wall - index load) | peak RSS (GiB) |
|---|---|---|---|---|---|---|
| 8 | stock | 27.02 (26.37 / 28.09 / 27.02) | 75.60 | 91.35 | 78.69 | 18.24 |
| 8 | p3-smem | **7.67** (7.35 / 7.68 / 7.67) | **56.78** | **71.02** | 59.84 | 18.24 |
| 8 | speedup | **3.52x** | **1.33x** | 1.29x | 1.31x | same |
| 16 | stock | 13.86 (13.73 / 13.90 / 13.86) | 39.63 | 54.18 | 42.72 | 18.42 |
| 16 | p3-smem | **3.74** (3.74 / 3.74 / 3.67) | **29.78** | **44.07** | 32.82 | 18.37 |
| 16 | speedup | **3.71x** | **1.33x** | 1.23x | 1.30x | same |

SAL and BSW are unchanged: 8T SAL 5.47 vs 5.73 and BSW 14.42 vs 14.48; 16T SAL 2.78 vs 2.80
and BSW 7.19 vs 7.27. SMEM drops from about 35% of PROCESS to about 13%. There is no RSS
increase: GiB is used throughout, and the per-thread scratch is a few hundred KB and capped
at 4 MiB. These timings were taken before the review fixes. The post-fix M 16T run
(SMEM 3.68, PROCESS 29.42) is within the earlier spread.

Per-pass split on GRCh38, set M at 8T, in per-worker seconds. Stock is the same HEAD binary run
with `BWAOPT_SMEM_IMPL=stock`, which also matches the M golden; new is the median of the three
reps above:

| | pass1 SMEM | pass2 reseed | pass3 LAST-like | sort | total |
|---|---|---|---|---|---|
| stock kernels | 11.28 | 7.52 | 7.55 | 0.41 | 26.79 |
| interleaved | 2.71 | 2.99 | 1.44 | 0.43 | 7.67 |
| speedup | 4.2x | **2.5x** | 5.2x | 1.0x | 3.5x |

At 16T (new, rep 1) the split is 1.32 / 1.46 / 0.73 / 0.20.

Pass 2 (re-seeding) is fully interleaved, item by item, but gains the least. Its items do
long backward phases with many `prev[]` entries, so even stock gets some memory overlap
inside a single step. After interleaving, pass 2 is mostly compute-bound, and it is now
the largest pass (about 39% of new SMEM time). This matches the lead's profile, where pass 2
does about 56% of all FM extensions.

**All timings in this report use the stock index allocation: 4 KB pages, no
MADV_HUGEPAGE.** The SAL prefetch bug is also left as in stock. Both belong to the
`p1-mech` branch and are not on `p3-smem`. The only THP numbers are the separate
test-only experiment column below.

For comparison, stock on chr21 at 1T: pass1 11.40, pass2 2.98, pass3 3.25. New on chr21 at 1T:
4.60, 1.19, 0.62.

### Choosing K, and SIMD vs scalar
Separate runs were too noisy to compare K values, so a test-only build rotated the
configuration per 512-read block inside a single run. The table shows TSC cycles per read
for the three passes, GRCh38, set M:

| config | 8T | 16T | 8T + THP on cp_occ |
|---|---|---|---|
| stock kernels | 243,235 | 236,662 | 228,981 |
| K=4 | 77,974 | 76,439 | 76,171 |
| K=8 | 63,184 | 62,213 | 59,018 |
| K=12 | 63,277 | **61,756** | 56,870 |
| **K=16** | **62,803** | 62,376 | **55,275** |
| K=24 | 63,883 | 64,100 | 58,115 |
| K=32 | 65,897 | 63,438 | 56,212 |
| K=48 | 67,197 | 63,980 | 57,719 |
| K=64 | 65,919 | 64,445 | 56,942 |
| K=16, scalar occ | 69,014 | 66,848 | 59,773 |

- **Best K is 16**. The range 8-16 is flat; above 24 the kernel slowly gets worse from L1 pressure and the limit on outstanding misses.
- The SIMD occurrence count is worth about 9% of SMEM time (62.8k vs 69.0k cycles per read).
- The kernel is about **3.9x** faster than stock at 8T and 16T.
- On chr21 (1T) the optimum is K=8: stock 198k, K=8 68.3k (2.9x), K=16 70.1k, K=32 72.7k; scalar is 6-8% slower.
- On a 300 kb reference whose `cp_occ` fits in cache, the new code is still about 2x faster than stock: 102k vs 49k cycles per read. Part of the gain is therefore compute, from inlining `backwardExt` and not returning SMEMs through memory, not just hidden latency.

## 4. Remaining ideas

1. **Huge pages for cp_occ (B2)** give a further **~12%** on top of interleaving (55.3k vs 62.8k cycles per read at K=16, 8T). They are complementary, and B2 should madvise `cp_occ` first.
2. **SMEM is now mostly compute and branch bound.** At 8T, SMEM is about 13% of PROCESS, down from about 35%. Further kernel work has limited end-to-end value. If pursued:
   - Lower the branch-misprediction cost of the per-slot phase dispatch, for example by grouping slots by phase or by a computed-goto dispatch.
   - Shorten the SIMD dependency chain in the forward phase, where each step depends on the previous one.
   - Dedupe the `k`/`k+s` prefetches that fall in the same line.
3. **Sort:** `qsort` plus the per-read introsort take about 5% of the new SMEM time. Equal (rid, m, n) keys imply identical entries, so a counting sort by rid followed by a small per-read sort on (m, n) would give the same result more cheaply.
4. **Pass 2 is now the largest pass on GRCh38** (2.5x vs 4-5x for the other passes). Each re-seed item repeats forward and backward extensions over the middle of long SMEMs, so items from the same read share prefixes. Caching across items could cut work, but needs care to stay identical.
5. The `-march=znver4` build (B11) enables `vpopcntq` in `bwd_ext_simd` automatically.

## 5. Review fixes (Astra step review)

1. **[P1] ISA guard.** The SIMD occurrence count is compiled only under `__AVX512BW__`, like the other kernels. `smem_simd()` returns 0 elsewhere, so sse41/sse42/avx/avx2 run the scalar batched kernels. `make multi` builds cleanly, and the avx2 binary matches the stock avx2 binary (M5).
2. **[P1, inherited] Pass-3 re-allocation dropped the pass-2 SMEMs.** It now copies `num_smem1 + num_smem2` entries. H1 (forced re-allocation) matches stock; H2 (pre-fix with the same hook) differs.
3. **[P1, inherited] enc_qdb overflow.** `mem_kernel1_core` now grows each buffer against its own capacity:
   - matchArray against `wsize_mem`;
   - enc_qdb against `wsize_mem_s`, which must cover tot_len;
   - min_intv_ar, query_pos_ar and rid against `wsize_mem_r`, which must be at least max(matchArray capacity, nseq), because re-seeding items are indexed up to num_smem1.

   E1 triggers the bug with ordinary input: ASan flags the pre-fix build, and HEAD runs clean.
4. **[P2] `test/smem_diff.sh`** sets IMPL, SIMD and K explicitly for every run, asserts the printed `[SMEM]` line, and compares against an independent stock binary.
5. **[P2] SMEM dump** records carry block id, read id, mate, pass, ordinal and per-read counts (including 0). The comparison is exact (canonical sort plus byte compare), with no 64-bit hashes, at any thread count.
6. **[P2] 16-bit positions.** `query_pos_ar` and `query_pos_array` (including the pass-2 midpoint) and the pass-3 start x are now int32 in the caller, in the reference kernels and in the batched kernels.
   - **Supported lengths for seeding:** any read length that fits in int32. SMEM m/n are uint32.
   - Results are unchanged for reads shorter than 32,768 bp; all identity tests use such reads, except E2.
   - For reads of 32,768 bp or more, stock's int16 positions wrap, which is undefined behaviour. The stock binary segfaults on E2 (exit 139). This branch's two kernel paths agree on E2.
   - Later stages are unchanged. In particular, the reference kernels keep a stack `prev` array of max_readlength SMEMs, and paired long reads hit the inherited kswv overflow above.
7. **[P2] Bounded scratch.**
   - Pass 1 stores only non-empty rounds, as (ordinal, count) pairs.
   - `prev[]` is a per-slot vector sized (len - x) + 1 for the current item, not K × max_readlength.
   - Pass 3 allocates neither prev nor round data.
   - The thread-local scratch is kept across blocks but released after any call that leaves it above 4 MiB.
