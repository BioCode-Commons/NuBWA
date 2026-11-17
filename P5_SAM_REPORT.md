# P5: SAM stage / mate rescue

Branch `p5-sam` (based on `opt` = upstream 97978f9 + gcc-15 build fix). This branch only changes the SAM stage: `bwamem_pair.cpp`, `kswv.cpp/.h`, the region dedup/sort code in `bwamem.cpp`, and new headers (`ksort_exact.h`, `rescue_util.h`, `p5_counters.h`). It does not touch SMEM, index loading, or fastmap I/O.

## Result

- **Identity.** The output is byte-identical to stock in every test (Section 3). This includes GRCh38 S, M and L at `-K 1e8` (16T), all three L timing reps, and L at default K (16T).
- **Speed.** L at 16T (CPUS16), `-K 1e8`, interleaved with stock, median of 3 runs each:
  - stock: wall 168.76 s, PROCESS 153.63 s, WORKER_SAM 47.34 s
  - p5: wall 149.24 s, PROCESS 134.07 s, WORKER_SAM 28.40 s
  - speedups: **SAM stage (WORKER_SAM) 1.67×, PROCESS 1.146×, wall 1.131×**. Against the reference stock medians (169.69 / 155.73 s): wall 1.137×, PROCESS 1.162×.
- **Inherited stock bug (fixed in a separate commit).** Long mates (e.g. 30 kb pairs) crash stock bwa-mem2 in `kswv512_16` with a heap-buffer-overflow. ASan reproduces it with `test/long_mate_rescue/run_asan.sh` (Section 2.6).

## Commits

| Commit | What |
|---|---|
| 841afee | Stock bug: rescue windows that would wrap the int16 row/column counts of the kswv kernels go to the scalar `ksw_align2` fallback (separate commit, with an ASan repro) |
| c68d857 | Opt-in counters (`-DP5_COUNTERS=1`); allocation-free exact introsort on proxy keys for region sorts |
| c19bec1 | Reference fetched once (pre); post clips only. Reverse complement built once per pair. Provably no-op rescue dedups skipped. Persistent kswv object and SoA buffers |
| 88ad29b | `kswv512_u8`: hoisted masks, mask-free main columns, in-place H row, row-major packing (bit-identical) |
| 08c4fe0 | Rescue dedup after a single insertion evaluates only the pairs that involve the new region; scans stop early; minimal copy-back |
| 550783e | Explicit fixed-point test; cached end order plus merge, replacing the two introsorts |

## 1. What rescue computes, and what is wasted (counters)

The counters are compiled only with `-DP5_COUNTERS=1`, so the production binary does not contain them.

| Counter | GRCh38 L (3.98M pairs) | GRCh38 S (100k) | chr21 S (100k) |
|---|---:|---:|---:|
| (end, candidate) iterations in pre | 23,432,066 | 581,506 | 1,137,177 |
| … with all 4 orientations already consistent (skipped) | 11,966,349 | 298,473 | 165,524 |
| rescue SWs batched in pre (phase 0) | 11,456,673 (2.88/pair) | 282,805 | 971,653 |
| phase-1 SWs (start position, score ≥ minsc) | 8,683,480 | 213,061 | 339,552 |
| SW results used by post | 11,342,682 | 279,970 | 960,457 |
| **computed but discarded (post skipped the window)** | **113,991 (1.0%)** | **2,835 (1.0%)** | **11,196 (1.2%)** |
| … of those, in windows classified "certain" in pre | 0 | 0 | 0 |
| windows classified "uncertain" (near an earlier candidate of the same end) | 1,223,919 | 30,216 | 53,801 |
| scalar fallback (window needed but not batched) | 0 | 0 | 0 |
| SW results inserted as a region | 8,569,490 (75%) | 210,226 | 328,356 |
| reference fetches, stock (pre + post) | 2 × ~11.4M | 283,033 + 280,196 | 971,653 + 960,457 |
| reference fetches, p5 (pre only; post 0) | 11,456,673 (15.6 GB decoded) | 282,805 | 971,653 |
| rescue dedup calls (`mem_sort_dedup_patch` from post) | 11,342,682 | 279,970 | 960,457 |
| … nothing inserted since the previous dedup (provable no-op) | 2,617,769 (23%) | 65,810 (24%) | 566,272 (59%) |
| … exactly one region inserted into a fixed point | 8,012,054 | 196,377 | 299,762 |
| … of which the cached-order fast path applied | 7,951,632 | 194,800 | 295,248 |
| mean list length per executed dedup / n-weighted mean / max | 145 / 348 / 2068 | 144 / 343 / 1450 | 51 / 95 / 616 |
| kswv objects constructed, stock → p5 | 1 per 512-read chunk → 1 per thread per batch | 391 → 16 | 391 → 2 |
| reverse-complement mallocs, stock → p5 | 1 per window → 0 | 563,229 → 0 | 1,932,110 → 0 |

The earlier profile's "23.4M batched mate-SW calls" equals phase 0 plus phase 1 (11.46M + 8.68M ≈ 20.1M kernel lanes, plus 64-lane padding).

Findings:

- **(a) Discarded SWs are rare (1%).** Pre runs the orientation check against the *original* mate list. Post runs it against a list that grows with each rescue, so a later candidate's window may already be covered by an earlier rescue. Pre's "uncertain" class contains every discarded SW (0 certain-but-discarded), but that class is 10× larger than the waste. Avoiding the waste therefore needs a second batched round with a resumable post. That would save about 1% of rescue kernel time, so it is not implemented (Section 6).
  - Score thresholds known before the SW cannot discard anything: every result with score ≥ `min_seed_len` is inserted and can affect XA, sub, MAPQ and pairing.
- **(b) Double reference fetch.** Confirmed: every batched window was fetched and decoded twice. Post needs only the clipped window and the rid.
- **(c) Bookkeeping is dominated by `mem_sort_dedup_patch`.** Lists are long on GRCh38 (repeats; n up to 2068). Every rescue SW triggers a full sort-by-end, an O(n·window) redundancy scan, a sort-by-score, and two struct sorts (112-byte structs), each with a malloc. About 23% of these calls are provably no-ops (59% on chr21). About 70% add exactly one region to a list that is already deduplicated.
- **(d) Allocations.** Per window: `rev` and `ref` mallocs, twice. Per pair: candidate vectors. Per chunk: a kswv object with 5 buffers. Per kswv batch call: SoA buffers. Per introsort: the stack.

## 2. What changed, and why the output is identical

### 2.1 Exact region sorts (`ksort_exact.h`, `mem_sort_dedup_patch`, `mem_mark_primary_se`)

`ks_introsort` is not stable, so the order of equal keys must be reproduced. `ksx::introsort` is klib's introsort/combsort/insertsort, unchanged, written as a template; only the partition stack is moved to the C stack.

It sorts small proxy records (the comparator's keys plus the index), and the regions are permuted once at the end. The algorithm makes the same comparisons and the same swaps, and the comparator reads only the proxied keys. The resulting permutation is therefore identical, including ties.

Verified against `ks_introsort` on 2M random arrays (heavy ties, sorted/reversed/periodic inputs) and on 20k adversarial inputs that reach the combsort fallback. This covers `mem_ars2`, `mem_ars`, `mem_ars_hash` and `mem_ars_hash2`. The BSW-stage call of `mem_sort_dedup_patch` (which does patch) only gets the faster sorts.

### 2.2 Reference fetched once

Pre clips the window exactly as `bns_fetch_seq` does (`rescue_clip`). It then decodes the 2-bit pac directly into `seqBufRef` (`rescue_get_seq`, a 4-bases-per-byte LUT). The bytes are the same as `bns_get_seq`; this was checked on 1M random intervals, both strands, including boundary and empty cases.

Post calls only `rescue_clip`, which returns the same rid and the same clipped rb/re. It fetches the sequence only for the scalar fallback, where it calls the original `bns_fetch_seq`.

### 2.3 Rescue dedup without redundant work

Let `f` = `mem_sort_dedup_patch(opt, 0,0,0, …)` (no patching). After each call, `sort_dedup_impl` tests the output `y` for these conditions:

- `0 <= mask_level_redun < 1`;
- every region has `re > rb` and `qe > qb`;
- nothing was marked identical;
- **consistent rid layout**: any region preceding `p` in end order with `re > p.rb` has `p`'s rid.

If the test passes, then:

1. Every pair of kept regions that could be redundant was compared in that pass. Redundancy needs `q.re > p.rb`, so the backward scan from `p` reaches `q`: all regions in between have the same rid and an end of at least `q.re`.
   - For equal ends the scan order may differ between passes. In that case the redundancy test is symmetric, because both ref overlaps are at least the shorter length and the query-overlap formula is symmetric.
   - Hence `y` is pairwise non-redundant. Its (score, rb, qb) keys are distinct, because the identical-marking step removed duplicates.
2. Therefore `f(y)` removes nothing, and its final introsort has a unique result: **`f(y) == y`**. A rescue dedup with no insertion since the last one is skipped.
3. If exactly one region `b` was inserted into `y`, comparisons between two `y` regions cannot exclude anything. `mem_sort_dedup_rescue(newi)` evaluates only the comparisons involving `b`, in the original order and with the original scan limits:
   - `b`'s own backward scan is unchanged;
   - a later region reaches `b` iff it, and every region in between, has `b`'s rid, and `p.rb < b.re + max_chain_gap`.
4. If all ends are distinct, `y`'s end order is cached. When `b`'s end and key also differ from all others, both sort orders are unique. The end order is then built by inserting `b` into the cached order, and the final order by merging `b` into the kept regions' current array order. With distinct keys, introsort must produce exactly these orders. Otherwise the exact proxy introsort runs.
5. Without patching, with all regions non-degenerate and `mask_level_redun >= 0`, a pair can be redundant only if `q.re > p.rb`. The backward scan visits `q` in non-increasing end order, so it stops at the first `q.re <= p.rb`; the remaining iterations were no-ops.

The rid condition matters. A randomized test with deliberately inconsistent rids (regions on one rid placed inside another rid's coordinates) found a list that is *not* a fixed point. In real data, regions always lie inside their rid's contig: BSW clips to the chain's contig, and rescue clips to `a->rid`. The test is cheap, so it is checked rather than assumed.

Validation against a copy of the stock `ks_introsort`-based function:

- 300k random lists (ties, degenerate regions, removals): byte-identical;
- 411k random insertion sequences (cached and uncached paths, inconsistent rids, equal ends and keys): byte-identical at every step. `f(y) == y` was also checked directly whenever the test passed.

### 2.4 Buffers and objects

- One kswv object per worker thread. It is re-created only when a batch needs larger buffers, and owns the SoA staging buffers. Every row and column the kernels read is written for the current batch, so buffer size and history cannot affect scores.
- Per-pair reverse complements and candidate vectors are thread-local, with RAII cleanup. `kt_for` creates threads per batch, so nothing leaks.

### 2.5 `kswv512_u8` (Zen 4)

All rescue SWs of 151-bp reads use the 8-bit kernel. The changes keep every lane value bit-identical:

- `(s2 == DUMMY5)` and `msb(s2)` are per-column, `msb(s1)` is per-row.
  - Columns where no lane is a dummy or padding byte need no masks. With equal-length mates, these are all but the last 9 of 160.
  - The other columns use a merge-masked shuffle, which equals the dummy blend. They also use a zero-masked saturating subtract, which equals blend-to-zero followed by the subtract, because `subs(0, sft) == 0`.
- When `o_del+e_del == o_ins+e_ins`, the deletion gap term reuses the insertion one.
- A single H row is updated in place: the old value is read as the next diagonal before it is overwritten.
- The reference SoA is filled row by row (same bytes), instead of with a 64-byte stride per base.
- The 8-bit saturation and overflow (score 255) semantics are untouched: same saturating ops, same exit test.

Checked against upstream `kswv.cpp` (class renamed and linked side by side) on 6000 random batches. These covered mixed lengths 1–1500 × 20–249, N bases, dummy/padding lanes, both phases, minsc/endsc variants, and three score/gap settings: 909k lanes, all `kswr_t` fields identical.

An experiment shows the remaining cost is mainly the per-cell `cmpgt`→blend that tracks the query end (`iqe`) on Zen 4 mask registers. Dropping it would be 16% faster, but it is needed for an exact `qe`.

### 2.6 Inherited stock bug: long mates crash `kswv512_16`

- **Cause.** `kswv512_u8/16` take `nrow`/`ncol` as `int16_t`. With 30 kb mates the rescue window is longer than 32767 bp, so `nrow` wraps negative. The DP loop is skipped and `rowMax[(i-1)*32]` is stored at index −1 (ASan: heap-buffer-overflow 64 bytes before the `rowMax16` block, `kswv.cpp:1112`, from `mem_sam_pe_batch` `bwamem_pair.cpp:652`).
- **Fix (841afee).** Pre does not batch windows where `re - rb > 32767` or where the 16-padded mate length is over 32767 (`gar = -1`). Post then uses its existing scalar `ksw_align2` fallback, as bwa does. Shorter windows are not affected.
- **Repro.** `test/long_mate_rescue/run_asan.sh <asan-binary> ref-small/tiny/t300k.fa <dir>` (40 simulated 30 kb pairs, `-I 35000,1500,42000,28000`):
  - stock (ASan build of 97978f9 + gcc fix): heap-buffer-overflow in `kswv::kswv512_16`, exit 1;
  - fixed: no report, exit 0, 80 records.
- **Not fixed (left as stock behaviour).** Below 32767, `kswv512_16` still computes the score2 band limits `te ± ceil(score/qmax)` in int16, which can wrap when `len1 + len2 > 32767`. Stock silently produces the same values there, so changing it would change output; it is noted here only.
- The SMEM agent's own 30 kb set also hits a separate stock overflow in `mem_collect_smem` before rescue; that belongs to p3-smem.

## 3. Identity matrix

The strict gate is `bench/cmp_strict.sh`: byte-for-byte after removing `@PG`.

| Test | Result |
|---|---|
| chr21, S (100k pairs), t = 1/8/16, `-K 1e8` and default K, vs stock binary | 6/6 STRICT_IDENTICAL (after every step; final binary included) |
| chr21, 60k pairs with random trimming to 15–151 bp (mixed lane lengths, dummy/padding lanes), t = 1/4 | STRICT_IDENTICAL |
| chr21, 20k simulated 250–400 bp pairs, 20% discordant (16-bit kswv path: 5,542 SWs), t = 1/4 | STRICT_IDENTICAL |
| ASan build (-O1) of the final code: tiny (chr21), 250–400 bp set, long-mate repro | no ASan report; tiny and 250–400 bp outputs STRICT_IDENTICAL |
| GRCh38 S, 16T, `-K 1e8` vs `golden/K1e8/S.sam` | STRICT_IDENTICAL |
| GRCh38 M, 16T, `-K 1e8` vs `golden/K1e8/M.sam` | STRICT_IDENTICAL |
| GRCh38 L, 16T, `-K 1e8` vs `golden/K1e8/L.sam` (3 timing reps) | STRICT_IDENTICAL ×3 |
| GRCh38 L, 16T, default K vs `golden/defK/L.t16.sam` | STRICT_IDENTICAL |
| Counters builds (stock+timers, p5+counters), GRCh38 L ×2 each; p5 counters build also on GRCh38 S | STRICT_IDENTICAL |

## 4. Timing

### 4.1 Release binaries: L, 16T (CPUS16), `-K 1e8`, interleaved

Each run went through `BWAOPT_CAP=rlimit bench/run_bwa.sh`. Times are in seconds. p5 binary md5: `f15602b39c0834f660d7460940887441`.

| Run | wall | PROCESS | WORKER_SAM | max RSS (GB) | identity |
|---|---:|---:|---:|---:|---|
| p5 r1 | 148.94 | 133.88 | 28.10 | 19.60 | STRICT_IDENTICAL |
| stock r1 | 168.76 | 153.63 | 47.34 | 19.60 | (golden) |
| p5 r2 | 150.75 | 135.73 | 28.65 | 19.62 | STRICT_IDENTICAL |
| stock r2 | 181.41 | 166.33 | 49.86 | 19.60 | |
| p5 r3 | 149.24 | 134.07 | 28.40 | 19.57 | STRICT_IDENTICAL |
| stock r3 | 167.66 | 152.66 | 46.97 | 19.55 | |
| **median p5** | **149.24** | **134.07** | **28.40** | | |
| **median stock** | **168.76** | **153.63** | **47.34** | | |
| **speedup** | **1.131×** | **1.146×** | **1.667×** | | |

Other runs with the same p5 binary: L default K, 16T: wall 161.40, PROCESS 146.36, WORKER_SAM 31.33 (identical); M: PROCESS 39.34; S: PROCESS 4.14. The host was shared: load average was about 55–70 from other teams during these runs.

### 4.2 SAM-stage sub-timers

These use the opt-in `P5_COUNTERS` builds of stock (841afee + timers only) and of p5. Values are rdtsc ticks summed over the 16 worker threads, converted to thread-seconds at 2.25 GHz.

- `pre`: `mem_sam_pe_batch_pre` loop and `sort_classify`.
- `ksw`: `mem_sam_pe_batch`, i.e. both kswv phases, packing and the restart post-processing.
- `post rescue`: the rescue loop in `mem_sam_pe_batch_post` (orientation checks, insertion, dedup).
- `post other`: primary marking, pairing, `mem_reg2aln` and SAM formatting.

The counters runs were not interleaved with the timing runs, and host load differed between them. The "b" pair ran back to back and had similar non-SAM kernel times (117.3 s vs 113.5 s); the first pair did not (102.0 s vs 118.0 s).

| L 16T, thread-s | stock (b) | p5 (b) | ratio (b) | stock (1st) | p5 (1st) |
|---|---:|---:|---:|---:|---:|
| pre | 36.9 | 18.8 | 1.96× | 33.6 | 19.1 |
| ksw (kswv kernels) | 362.4 | 320.9 | 1.13× | 335.4 | 321.8 |
| post rescue | 290.0 | 61.8 | **4.69×** | 272.8 | 61.6 |
| … of which dedup (p5) | | 45.8 | | | 45.3 |
| … of which orientation checks (p5) | | 9.4 | | | 9.3 |
| post other (not in scope) | 98.1 | 100.8 | 0.97× | 92.3 | 100.3 |
| WORKER_SAM wall (s) | 50.51 | 32.18 | 1.57× | 46.92 | 32.19 |

chr21/S at 2T (CPUs 162,163, same builds), in TSC ticks summed over threads:

| | pre | ksw | post rescue | post other |
|---|---:|---:|---:|---:|
| stock | 4.40e9 | 54.1e9 | 16.6e9 | 8.29e9 |
| p5 | 1.65e9 | 43.0e9 | 2.51e9 | 8.22e9 |

Kernel microbenchmark: `tmp/p5/kb/kbench`, stock and p5 `kswv.cpp` linked side by side, one core.
- Phase-0 shape (151 × 1362): 1.26–1.27×.
- Phase-1 shape (reversed query 40–151 × reversed ref 100–1300, `XSTOP`): 1.13×. In phase 1 the query lengths differ per lane, so more columns take the masked path.

## 5. FP / FMA check

I did not change any FP flags. `mem_approx_mapq_se`, `mem_pestat`, `mem_pair` and the MAPQ code are untouched. I compared the FMA instructions in the SAM-stage functions of the final binary with the stock binary:

- `mem_approx_mapq_se` (5 `vfmadd132sd`), `mem_pair` (1), `mem_pestat` (8) and `mem_sam_pe` (3) are unchanged.
- `mem_sam_pe_batch_post` has the same 3 fused operations on the same operands. One is encoded as `vfmadd132sd reg` instead of `vfmadd213sd mem`: `q_pe*(1-.5*(frac_rep sum)) + .499`, with the `.499` constant in a register instead of memory. This is the same single-rounding operation.
- The only FP expression in the code I touched is the float `or_ > mask_level_redun * mr` comparison. It is kept verbatim, and a multiply feeding a compare cannot be contracted.

## 6. Ideas not shipped

- **Avoid the 1% discarded rescue SWs.** It needs a second batched kswv round and a resumable post. Per-lane results are independent of the other lanes in a batch:
  - scores, ends and starts update only on strict increases;
  - padding columns/rows only hold values decayed from real cells, so they can never exceed the row/global maximum;
  - `score2` masks rows at or beyond each lane's own length.

  So the change would be exact, but the gain is about 1% of the kernel time.
- **Remove the `iqe` blend** (16% of the kernel). Recovering `qe` afterwards needs either a row scan, which nearly every row would need with 64 lanes, or storing rows. Not cheaper.
- **VBMI `vpermb` encoding** would drop the dummy mask entirely. It needs AVX512-VBMI, which Zen 4 has, but the `avx512bw` binary also runs on CPUs without it (e.g. Skylake-X), so it would need a separate dispatch.
- **Fix the int16 score2 band arithmetic for long windows.** This would change output where stock silently wraps. Not done.
- **"post other"** (primary marking, `mem_reg2aln`, formatting; about 100 thread-s on L) was not in scope. Only the region hash sorts there were replaced with the exact proxy sort.
