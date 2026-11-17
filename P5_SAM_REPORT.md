# P5: SAM stage / mate rescue

Branch `p5-sam`, rebased onto `opt` at ce340d9 (upstream 97978f9 + gcc-15 fix + p3-smem interleaved SMEM + p4-io pipelined I/O). The rebase applied without conflicts. This branch only changes the SAM stage: `bwamem_pair.cpp`, `kswv.cpp/.h`, the region dedup/sort code in `bwamem.cpp`, and new headers (`ksort_exact.h`, `rescue_util.h`, `p5_counters.h`). It does not touch SMEM, index loading, or fastmap I/O.

## Result

- **Identity, on the rebased branch (final binary md5 `216ac1dc83bc39dea22f6b4f4263dba8`).** The output is byte-identical to stock in every test (Section 3):
  - GRCh38 S, M and L at 16T `-K 1e8`, and L at 32T `-K 1e8`, vs the goldens;
  - L at default K, 16T, vs `defK/L.t16.sam`;
  - the chr21 matrix vs the stock binary;
  - the `test/p5` suite against verbatim stock code.
- **Speed, rebased branch** (includes opt's SMEM and I/O work). L at 16T, `-K 1e8`, 2 interleaved runs each:
  - stock: PROCESS 149.87 / 150.34 s, WORKER_SAM 46.02 / 46.05 s
  - p5+opt: PROCESS 103.50 / 91.69 s, WORKER_SAM 31.12 / 27.54 s
  - The SAM stage is 1.48–1.67× faster; the rest of the gain comes from the other branches.
  - L at 32T: PROCESS 63.37 s, WORKER_SAM 18.34 s.
- **Speed, before the rebase (P5 alone).** L at 16T (CPUS16), `-K 1e8`, interleaved with stock, median of 3 runs each:
  - stock: wall 168.76 s, PROCESS 153.63 s, WORKER_SAM 47.34 s
  - p5: wall 149.24 s, PROCESS 134.07 s, WORKER_SAM 28.40 s
  - speedups: **SAM stage (WORKER_SAM) 1.67×, PROCESS 1.146×, wall 1.131×**. Against the reference stock medians (169.69 / 155.73 s): wall 1.137×, PROCESS 1.162×.
- **Inherited stock out-of-bounds accesses (UB), now made safe.** Long mates (e.g. 30 kb pairs) make stock bwa-mem2 write before the `rowMax` buffer in `kswv512_16`, which crashes. Long windows can also make stock read before it.
  - Wherever stock's behaviour is defined, it is emulated exactly, including stock's int16 narrowing of the window length (Section 2.6).
  - ASan repro: `test/long_mate_rescue/run_asan.sh`.

## Commits

Hashes are after the rebase onto `opt`.

| Commit | What |
|---|---|
| 3fe9449 | (superseded by b2c3a02) Routed long rescue windows to the scalar `ksw_align2`. This changed output where stock is defined, so it was reverted in substance |
| eb29f03 | Opt-in counters (`-DP5_COUNTERS=1`); allocation-free exact introsort on proxy keys for region sorts |
| 2da3536 | Reference fetched once (pre); post clips only. Reverse complement built once per pair. Provably no-op rescue dedups skipped. Persistent kswv object and SoA buffers |
| 886bc2a | `kswv512_u8`: hoisted masks, mask-free main columns, in-place H row, row-major packing (bit-identical) |
| 4ed938d | Rescue dedup after a single insertion evaluates only the pairs that involve the new region; scans stop early; minimal copy-back |
| 3827956 | Explicit fixed-point test; cached end order plus merge, replacing the two introsorts |
| 238a38f | First version of this report |
| b2c3a02 | Keep stock's int16 window narrowing exactly; make its out-of-bounds write (`rowMax[-1]`) and reads (wrapped score2 bound) safe; `run_asan.sh` fails on any error |
| d477334 | Fixed-point certification requires `max_chain_gap >= 0` (`-G` may be negative) |
| 7be3381 | `test/p5/`: equivalence tests against verbatim stock code |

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

- `max_chain_gap >= 0`. `-G` accepts negative values. Then `q.re > p.rb` no longer implies that the backward scan reaches `q`, and a list can survive one stock pass yet lose a region in the next. The lead's counterexample (`-G -50`, five regions) is a deterministic regression test in `test/p5/dedup_test.cpp`, and the test fails without this check.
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

Validation against a verbatim copy of the stock `ks_introsort`-based function, now in `test/p5/dedup_test.cpp`:

- random lists with ties, degenerate regions and removals;
- random insertion sequences driven exactly like `rescue_dedup()`, including runs with nothing inserted (where stock re-runs the dedup);
- `-G` 10000, 0, 100 and −50, and `mask_level_redun` 0.95, 0.5, 0, 1.0, 1.2 and −0.1;
- the negative-`-G` regression;
- BSW-style calls with real patching: `mem_patch_reg` on a synthetic reference, 8,225 merged lists;
- `mem_mark_primary_se` with mixed `is_alt`.

All results are byte-identical.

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

### 2.6 Inherited stock UB in the kswv kernels (long windows)

Stock narrows each 64-lane (8-bit) or 32-lane (16-bit) block's longest reference window to `int16_t nrow`, and the padded mate length to `int16_t ncol`. The rule here is to be identical to stock wherever stock is defined, and to deviate only where stock accesses memory out of bounds (UB). The cases:

| Case | Stock | p5 |
|---|---|---|
| window ≤ 32767 bp, no score2 wrap | defined | identical (same code path) |
| window narrows to a positive value, e.g. 65556 → 20 rows, 98303 → 32767 rows | defined: aligns only the narrowed number of rows, for **every** lane of the block | identical: same narrowed `nrow`. Tested in `kswv_test`, and end to end (`-I 50000,1000,67778,32222`, 30 kb mates, 65556-bp windows): STRICT_IDENTICAL with the stock binary |
| window narrows to ≤ 0, e.g. 32768 → −32768, 65536 → 0, 44000 → −21536 | **UB**: DP loop skipped, then `rowMax[(i-1)*W]` is stored at index −1, 64 bytes before the heap block. Release stock aborts ("corruption"); ASan reports heap-buffer-overflow at `kswv.cpp:1112` | `rowMax` has one spare row in front. The store lands there and is never read; everything else is stock's code, so the block's lanes get stock's defined values (score 0, no rescue) |
| score2 upper bound `high = te + ceil(score/qmax)` wraps in `int16_t` (te near 32767, e.g. a 32767-bp window, alignment at the end, 300-bp mate; 8-bit as well) | **UB**: the upper `rowMax` scan starts at a negative row and reads before the allocation (ASan confirms for both kernels) | The scan starts at row 0. Without a wrap `high >= -1`, so in-bounds cases are unchanged. With a wrap the lane's score2 comes only from in-bounds rows |
| padded mate length > 32767 (`ncol` narrows) | defined if `ncol > 0` (fewer columns); a non-positive `ncol` leaves the column loops empty and reads stay in bounds | identical (same code) |

- The superseded commit 3fe9449 sent windows over 32767 bp to the scalar `ksw_align2`. That changed the defined narrowed cases, so b2c3a02 replaces it.
- **Repro.** `test/long_mate_rescue/run_asan.sh <asan-binary> ref-small/tiny/t300k.fa <dir>` uses 40 simulated 30 kb pairs, `-I 35000,1500,42000,28000`, giving 44 kb windows. The script now fails on a nonzero exit, any sanitizer report, or a wrong record count.
  - stock (ASan build of 97978f9 + gcc fix): heap-buffer-overflow in `kswv::kswv512_16`, exit 1, script FAIL;
  - p5 (rebased): exit 0, no report, 80 records, PASS.
- **Not changed (stock behaviour kept):** the batched path has **no score-255-triggered 16-bit rerun**. Scalar `ksw_align2` redoes an 8-bit alignment in 16 bits when the score saturates. In `mem_sam_pe_batch` a saturated 8-bit lane keeps score 255 (no `score2`). The 8-bit kernel is only used for `l_ms * a < 250`, so this needs a large `-A`/`-T` combination; it is reproduced as is.
- The SMEM agent's own 30 kb set also hits a separate stock overflow in `mem_collect_smem` before rescue; that is fixed on p3-smem, which is now part of `opt`.

### 2.7 Tests (`test/p5/run_tests.sh`)

The tests build against `libbwa.a` and verbatim stock code. Stock kswv is extracted with `git show 97978f9:src/kswv.cpp` and renamed.

- `sort_exact_test`: introsort permutations including ties. It asserts that the combsort depth-limit fallback is reached (23,844 times).
- `rescue_util_test`: the 2-bit decoder (300k intervals), and `rescue_clip` vs `bns_fetch_seq` on synthetic multi-contig references (600k windows, both strands, contig ends).
- `dedup_test`: as in 2.3.
- `kswv_test`, plain and ASan:
  - the `mem_sam_pe_batch` flow with 8-bit and 16-bit phase 0 and phase-1 inputs derived from it, using one persistent p5 object across batch sizes from 1 to 400 against a fresh stock object (600 batches, 58,722 lanes);
  - windows of 32766, 32767, 65537, 65556 and 98303 bp compared with stock;
  - 32768, 65536 and 50000 bp and the wrap cases run in p5 only, under ASan. The test asserts that the wrap cases really wrap. Running stock on them under ASan gives heap-buffer-overflow / use-after-free reads in `kswv512_u8` and `kswv512_16`.

## 3. Identity matrix

The strict gate is `bench/cmp_strict.sh`: byte-for-byte after removing `@PG`.

Final rebased binary (md5 `216ac1dc83bc39dea22f6b4f4263dba8`):

| Test | Result |
|---|---|
| `test/p5/run_tests.sh` (sort, decode/clip, dedup incl. patching / is_alt / -G / mask_level_redun, kswv plain + ASan) | ALL PASSED |
| chr21 S, t = 1/8/16, `-K 1e8` and default K, vs stock binary | 6/6 STRICT_IDENTICAL |
| chr21 trimmed 15–151 bp and simulated 250–400 bp sets, t = 1/4 | 4/4 STRICT_IDENTICAL |
| t300k, 30 kb mates with 65556-bp windows (`nrow` narrowed to 20), vs stock binary | STRICT_IDENTICAL |
| t300k, 30 kb mates with 44 kb windows (stock UB): ASan `run_asan.sh` | stock FAIL (overflow), p5 PASS |
| GRCh38 L 16T `-K 1e8` vs `golden/K1e8/L.sam` (2 runs) | STRICT_IDENTICAL ×2 |
| GRCh38 L 32T (CPUS32) `-K 1e8` vs `golden/K1e8/L.sam` | STRICT_IDENTICAL |
| GRCh38 L 16T default K vs `golden/defK/L.t16.sam` | STRICT_IDENTICAL |
| GRCh38 M 16T `-K 1e8` vs `golden/K1e8/M.sam` | STRICT_IDENTICAL |
| GRCh38 S 16T `-K 1e8` vs `golden/K1e8/S.sam` | STRICT_IDENTICAL |

Before the rebase (P5 alone, binary md5 `f15602b39c0834f660d7460940887441`):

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

### 4.0 Rebased branch (P5 + opt's SMEM and I/O), L, `-K 1e8`

These runs went through the harness on a shared host and are interleaved: p5, stock, p5-32T, defK, M, S, p5, stock.

| Run | wall | PROCESS | WORKER_SAM | identity |
|---|---:|---:|---:|---|
| p5+opt 16T r1 | 118.66 | 103.50 | 31.12 | STRICT_IDENTICAL |
| stock 16T r1 | 164.98 | 149.87 | 46.02 | |
| p5+opt 32T | 78.49 | 63.37 | 18.34 | STRICT_IDENTICAL |
| p5+opt 16T default K | 107.22 | 92.21 | 27.29 | STRICT_IDENTICAL (defK golden) |
| p5+opt 16T r2 | 106.92 | 91.69 | 27.54 | STRICT_IDENTICAL |
| stock 16T r2 | 165.44 | 150.34 | 46.05 | |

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

These use the opt-in `P5_COUNTERS` builds of stock (pre-rebase commit 841afee, the now-superseded 3fe9449, which is identical to stock for these reads, + timers only) and of p5. Values are rdtsc ticks summed over the 16 worker threads, converted to thread-seconds at 2.25 GHz.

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
- **Align full windows when stock narrows `nrow`** (e.g. all 65556 rows instead of 20). This would be more correct, but it changes output where stock is defined, so it is not done. Section 2.6 only makes the UB cases safe.
- **"post other"** (primary marking, `mem_reg2aln`, formatting; about 100 thread-s on L) was not in scope. Only the region hash sorts there were replaced with the exact proxy sort.
