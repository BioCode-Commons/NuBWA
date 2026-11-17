# P3 / B1: interleaved SMEM seeding

Branch `p3-smem` (base `opt` = upstream 97978f9 plus the gcc-15 safestringlib fix).

**Identity: no differences found.** In every test below, the SMEMs from each pass of
`mem_collect_smem` match stock exactly, both in content and in order. The SAM output
matches the stock binary and the goldens, ignoring `@PG`.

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
- `BWAOPT_SMEM_IMPL=stock` runs the untouched original kernels, which are still in `FMI_search.cpp`.
- `BWAOPT_SMEM_DUMP=<file>` writes every SMEM of every pass, in output order, as `name pass m n k l s`.
- `test/smem_dump_cmp.py A B` compares two dumps per (read name, pass), both as an exact sequence (order-sensitive hash) and as a multiset (order-free hash plus count). It works at any thread count.
- `test/smem_diff.sh` runs stock-impl, SIMD and scalar with dumps, then compares the dumps and the SAMs.
- The runtime profile now prints per-pass sub-timers under "SMEM compute": pass1, pass2, pass3 and sort.

### Commits
1. `c57a910` Interleave SMEM search across reads (all three passes), plus the dump and stock switch.
2. `f95d3f7` AVX-512 occurrence counting for the interleaved kernels, plus `test/smem_diff.sh`.
3. `4ce6f85` Per-pass SMEM sub-timers in the runtime profile.
4. `88f2573` Default K = 16, chosen from the GRCh38 sweep below.

The SAL prefetch precedence bug (`pos & SA_COMPX_MASK == 0`) was **not** touched, because
SAL is outside this change. It remains for B3.

## 2. Differential tests

All small-index runs used CPUs 162-163, under a cgroup `MemoryMax=4G`; peak RSS was below 1 GB.

### Small index (chr21 from GRCh38_no_alt, indexed with the stock binary into `ref-small/`)

| Input | Threads | SMEM dump: stock impl vs new (SIMD and scalar) | SAM |
|---|---|---|---|
| S set (100k HG002 pairs) | 1 | dumps **byte-identical**; 1,616,924 SMEMs (pass1 570,400 / pass2 883,445 / pass3 163,079); per-read sequence and multiset mismatches: 0 | identical to stock impl; identical to the **stock binary** (`cmp_sam.sh`) |
| S set | 8 | per-read sequence and multiset mismatches: 0 | identical to stock impl and to the stock binary |
| S set | 16 | - | identical to the stock binary |
| Simulated, 100k pairs (see below) | 1 | dumps **byte-identical**; 1,632,360 SMEMs (383,871 / 213,802 / 1,034,687) | identical to stock impl |
| Simulated | 8 | - | identical to the stock binary |

The simulated set is chr21 substrings from both strands. 30% of reads have lengths drawn
from {1, 5, 19, 20, 31, 50, 75, 100, 150, 151, 200, 250, 301}. There is a 1% substitution
rate, a 0.2% single-N rate, and N runs of up to 30 bp in 2% of reads; 1% of reads are random
sequence.

The dump comparator was checked against tampered dumps: one changed `s` field is reported
as a multiset mismatch, and two swapped lines are reported as an "order only" mismatch.

The final HEAD binary was also re-run through the full small-index matrix: S at 1T and 8T
plus simulated reads at 1T through `test/smem_diff.sh`, and SAM vs the stock binary at
1, 8 and 16 T. Everything was identical.

### Full genome (GRCh38, harness `BWAOPT_CAP=rlimit bench/run_bwa.sh ... -K 100000000`)

| Run | Result |
|---|---|
| S, 8T, new kernels + dump (first build: K=32, scalar occ) | SAM identical to `bench/golden/K1e8/S.sam` |
| S, 8T, `BWAOPT_SMEM_IMPL=stock` + dump | SAM identical to the golden. Dumps vs new: 291,967 (read, pass) keys, 2,897,815 SMEMs (523,978 / 1,186,455 / 1,187,382); sequence mismatches 0, multiset mismatches 0 |
| M, 8T and 16T, K=32 SIMD build | identical to `golden/K1e8/M.sam` |
| M, 8T and 16T, rotation build (K changes per block over stock/4/8/.../64/scalar) | identical to the M golden at both thread counts. This also tests mixing kernels within one run. |
| M, 8T, rotation + MADV_HUGEPAGE on cp_occ (experiment only) | identical to the M golden |
| M, 8T and 16T, final binary (HEAD: K=16, SIMD), rep 1 | identical to the M golden |

## 3. Timings

Host: EPYC 9634 (Zen 4). The host is shared and other teams' jobs run on neighbouring and
SMT-sibling CPUs, so single-run timings vary by about +-10%. Below are the medians of three
interleaved repetitions (stock 8T, new 8T, stock 16T, new 16T) on M (1M pairs), `-K 100000000`,
CPUS8 and CPUS16. Times are seconds. SMEM is the per-worker average of the "SMEM compute"
timer, which covers all three passes plus the sort.

| T | binary | SMEM compute (reps) | PROCESS | wall | compute wall (wall - index load) | peak RSS GiB |
|---|---|---|---|---|---|---|
| 8 | stock | 27.02 (26.37 / 28.09 / 27.02) | 75.60 | 91.35 | 78.69 | 18.24 |
| 8 | p3-smem | **7.67** (7.35 / 7.68 / 7.67) | **56.78** | **71.02** | 59.84 | 18.24 |
| 8 | speedup | **3.52x** | **1.33x** | 1.29x | 1.31x | same |
| 16 | stock | 13.86 (13.73 / 13.90 / 13.86) | 39.63 | 54.18 | 42.72 | 18.42 |
| 16 | p3-smem | **3.74** (3.74 / 3.74 / 3.67) | **29.78** | **44.07** | 32.82 | 18.37 |
| 16 | speedup | **3.71x** | **1.33x** | 1.23x | 1.30x | same |

SAL and BSW are unchanged: 8T SAL 5.47 vs 5.73 and BSW 14.42 vs 14.48; 16T SAL 2.78 vs 2.80
and BSW 7.19 vs 7.27. SMEM drops from about 35% of PROCESS to about 13%. The peak-RSS change
is within noise, since the per-thread scratch is a few hundred KB.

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
