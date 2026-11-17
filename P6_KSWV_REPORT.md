# P6: mate-rescue kswv kernel (kswv512_u8)

Branch `p6-kswv`, based on `opt` 4dd1d79 (m2). Only `src/kswv.cpp`, `src/kswv.h` and `test/p5/` change. Binary measured: built from 0b20624, md5 `9ff5ff245223b716c2fbbcbb8c57ac91` (counters build `998132c1c76c26f9b5156445532c63b4`).

## Result

- **Identity.** Every output is identical to the reference wherever stock is defined (Section 3). For SAM files this means byte identity of the whole file excluding `@PG` header lines, as checked by `bench/cmp_strict.sh`:
  - GRCh38 S, M and L at 16T with `-K 1e8` vs `golden/K1e8`; L at 16T with default K vs `golden/defK/L.t16.sam`. Nine L runs in all, including three counters-build runs, every one STRICT_IDENTICAL.
  - chr21 S at t = 1/8/16 and M at t = 1/8 (default K), plus M at t = 16 with `-K 1e8`, vs `build/stock-z`.
  - `test/p5` against verbatim stock kswv: about 1.03M random 8-bit lanes over 11 scoring/gap settings, the boundary windows, the 16-bit flow, persistent objects with changing batch sizes, and an ASan build.
- **Speed.** L at 16T, `-K 1e8`, base (opt 4dd1d79) vs p6, interleaved:
  - rescue kswv sub-timer (`ticks_ksw`): **1.53×** (median 679e9 → 443e9 ticks; per pair 1.53 / 1.59 / 1.45);
  - WORKER_SAM: **1.29×** (median 30.69 → 23.74 s);
  - PROCESS: **−5.2% / −10.1% / −4.1%** per pair (counters builds), and −3.5% for the release-binary pair (95.08 → 91.78 s);
  - kernel microbenchmark on replayed real batches: **1.45–1.49×** for the whole 8-bit batch call, both phases (Section 4.1).
- The 16-bit kernel is unchanged: L runs no 16-bit rescue lanes at all (`kswv_pairs16 = 0`).
- No VBMI dispatch build. On this kernel it would save no operation (Section 5).

## Commits

| Commit | What |
|---|---|
| 1958d9e | `kswv512_u8`: 4 DP rows per pass, signed int8 domain with an exact fallback, column-mask qe, dead-lane column masks |
| b649021 | 8-bit wrapper: SoA fill by 64×64 in-register byte transposes (`kswv_soa::fill64` in `kswv.h`) |
| 0b20624 | `test/p5/kswv8_test.cpp`, added to `run_tests.sh` |
| (follow-up) | kswv8_test: phase 0 → reversal → phase 1 flow, ceiling/threshold/exit/speculative/qe-wrap deterministic cases; report wording |

## 1. Where the time went

The p5 kernel spent about 13 vector operations per 64-lane cell. Measured on Zen 4 (EPYC 9634, 2.25 GHz without boost, `tmp/p6kswv/ubench/tp.cpp`):
- saturating add/sub, `vpshufb` and compare-into-mask each cost about 1 cycle per zmm;
- max, add, xor and blend cost about 0.5 cycles each.

The kernel is throughput-bound on the vector ALUs. It is not bound by latency: the E chain is 4 cycles per column, and rows are independent.

Experiments on the replay benchmark, against the 4-row kernel:
- With no iqe tracking at all, the kernel is 1.25× faster. The cmpgt and blend that track the query end cost about 20%.
- A version without saturating ops, with explicit floors in a biased int8 domain, was *not* faster. It has one more max per cell, which offsets the cheaper ops. Not shipped.
- Packing (H, column) into 16-bit keys for the argmax was 0.95× (unpack-bound). Not shipped.

After the DP changes, the scalar SoA fill in the wrapper was about 10% of the 8-bit batch time, and about 27% in phase 1.

## 2. What changed, and why it is exact

Stock per lane and cell (uint8, saturating; `sft` = shift):

```
m  = subs(adds(Hdiag, score + sft), sft)  = clamp(Hdiag + score, 0, 255 - sft)
H  = max(m, E, F)
E' = max(subs(H, o_ins + e_ins), subs(E, e_ins))      F' likewise with del
```

`m = 0` where the reference or query byte has its msb set. `score = 0` (adds/subs of `sft` cancel) in DUMMY5 query columns. iqe is the column of the last strict increase of the running row maximum.

### 2.1 Four rows per pass

Rows i..i+3 are computed in one sweep over the columns. Row k+1 takes H(k, j−1), H(k, j) and F(k, j) of row k from registers. H0 and F are then loaded and stored once per 4 rows instead of once per row, and the column counter and s2 load are shared.

Per lane, every value is computed by the same operations from the same inputs as in the row-by-row loop. The per-row bookkeeping (stock's Blocks I and II: rowMax store, minsc mask, gmax/te/qe, exit test, `limit = i++; break`) runs after the pass for each row in order. It is one macro, shared with the exact path.

When a row breaks the loop, or is past `nrow`, it was computed speculatively and is never processed. Nothing after the DP reads H0 or F, and rowMax rows past the break are never written. The wrapper writes `KSWV8_NR − 1` spare 0xFF rows, so the speculative rows read defined bytes inside the existing 16-row slack of the SoA buffer.

Gains: 2 rows 1.12×, 3 rows 1.15×, 4 rows 1.15× (uint8 version).

### 2.2 Signed int8 domain with an exact fallback

Values are stored as G = H − 128 (int8).
- `adds_epi8(Gdiag, score)` is `clamp(Hdiag + score, 0, 255)`. The lower clamp is stock's.
- `subs_epi8(G, o+e)` floors at G = −128, which is H = 0. This is exactly `subs_epu8(H, o+e)` for penalties in [0, 127].
- Signed max and compare on G equal unsigned max and compare on H.

This saves one saturating op per cell. The only possible difference is the upper clamp, 255 instead of 255 − sft.

The first cell whose value could differ would need `Hdiag + score > 255 − sft`. Its own H is at least that m. Hdiag comes from a processed row, or is the row −1 boundary (0). So if no processed row has a lane maximum ≥ 255 − sft, every processed value equals stock's.

The kernel tracks the maximum over processed rows. If it reaches 255 − sft, the whole block is recomputed with p5's exact uint8 kernel and the state is reset.
- With default scoring the threshold is 251, and 8-bit lanes have `l_ms·a < 250`, so the fallback never runs on real data. Zero reruns occurred on the replayed chr21 batches.
- It runs, and matches stock, in the saturating test settings: thousands of reruns in `kswv8_test`.
- Penalties that do not fit int8 (o+e > 127, or negative) disable the fast path for the object (`fast8`). Stock uses them as uint8.

Masked lanes get G = −128 through a merge-masked add. Dummy lanes get score 0 through a zero-masked shuffle. Neither needs extra operations.

### 2.3 qe without the per-cell blend

Instead of `iqe = blend(cmpgt(h, imax), iqe, j)` per cell, the kernel stores the compare mask as one uint64_t per column in a per-row slot. The store goes to the store port, not a vector ALU.

At each row end, the lanes whose gmax was updated (stock's `cmp0`) point to that row's slot. A slot with no referring lane is recycled, so at most 64 slots are live, plus 4 for the current pass.

After the DP, qe[l] is the last column whose mask has bit l, as uint8. Stock's column counter is uint8 too. Lanes that were never updated keep 0, and an empty mask gives 0xFF, as stock's iqe init. This replaces the blend and the column-counter add: about +4% on the kernel.

### 2.4 Dead lanes in the column masks

The fast column range (no masks) stopped at the first column where any lane is dummy or 0xFF. Padding lanes (len2 = 0) made every column of a padded block "general", which is about 18% of phase-0 blocks at 16T batch sizes.

Lanes whose reference byte has its msb set in every processed row (padding, empty windows) get m = 0 from the row mask whatever their query byte is. Their column-mask bits are don't-cares, and are set. This gives +3–5% at realistic batch sizes.

### 2.5 SoA fill (b649021)

`kswv_soa::fill64` builds 64 rows at a time:
1. masked loads of each lane's bytes (only bytes inside the sequence are read);
2. four in-chunk 16×16 byte transposes, by four rounds of `unpacklo/hi_epi8`, each of which rotates the (register, byte) index by one bit;
3. a 4×4 transpose of 128-bit chunks with `shuffle_i64x2`.

It writes the same bytes as the scalar fill:
- reference: copied as is (`AMBIG_ == AMBR`, enforced by `#error`), 0xFF past len1;
- query: 4 → AMBQ, DUMMY5 up to the 16-base quanta, 0xFF up to maxLen2.

`kswv8_test` compares it byte for byte with the scalar fill on 3000 random batches (exact-size sources, truncated row counts, canary bytes after the last row). On the replay benchmark it is 1.11× on top of 2.1–2.4 (phase 1: 1.28×).

### 2.6 Unchanged

- The 16-bit kernel and wrapper are byte-for-byte unchanged (diffed).
- Stock's int16 `nrow` narrowing and p5's UB guards are kept. The `rowMax[-1]` spare row still absorbs the `nrow <= 0` store, and the score2 scan still never starts below row 0.
- Score-255 lanes keep 255 without a rerun.
- No FP code or flags were touched.

## 3. Identity matrix

"STRICT_IDENTICAL" for a SAM file means byte-for-byte identity of the whole file with all `@PG` header lines removed (and only those), as checked by `bench/cmp_strict.sh`; every other header line and every record must match exactly.

| Test | Result |
|---|---|
| `test/p5/run_tests.sh` (sort, decode/clip, dedup, kswv flow plain + ASan, kswv8 plain 1.03M lanes + ASan 0.17M lanes, SoA fill) | ALL PASSED |
| kswv8: 11 settings, including 4 that reach the 8-bit ceiling (exact reruns 1.5k–2k each) and 2 with the fast path off | all kswr_t fields identical |
| kswv8 flow (follow-up, 1/3 of batches): phase 0 → real reversal → phase 1 on the phase-0 results, per setting; phase-1 tb/qb fills required (and at scores ≥ 200 for match 2 / match 5; match 127 saturates every match, so neither stock nor p6 ever fills) | identical; fills counted per setting |
| kswv8 deterministic (follow-up): fallback threshold at ceiling − 1 (no rerun) and at the ceiling (rerun) for shifts 3/4/5 at 4 row phases; phase 1 at the ceiling (match 2, mismatch −3, 126 bases, XSTOP\|252, exit rows 125–132: tb/qb filled, rerun); XSTOP exits at each position in a 4-row pass (phases 0/1, tb/qb values checked); ceiling reached only in speculative rows after the exit (no rerun); qe uint8 column wrap (end columns 250–270) | identical, expected values asserted |
| kswv_test boundary windows 32766/32767/65537/65556/98303 vs stock; 32768/65536/50000 and score2-wrap cases on p6 under ASan | OK, no ASan report |
| Replay of 401,234 real chr21 S rescue lanes (both phases, as batched and re-chunked to 370-lane batches) vs stock | identical |
| chr21 S, t = 1/8/16, default K, vs stock-z | 3/3 STRICT_IDENTICAL |
| chr21 M, t = 1/8, default K, vs stock-z | 2/2 STRICT_IDENTICAL |
| chr21 M, t = 16, `-K 1e8`, vs stock-z | STRICT_IDENTICAL |
| GRCh38 S 16T `-K 1e8` vs golden | STRICT_IDENTICAL |
| GRCh38 M 16T `-K 1e8` vs golden | STRICT_IDENTICAL |
| GRCh38 L 16T `-K 1e8` vs golden: release r1, counters r1/r2/r3 | 4/4 STRICT_IDENTICAL |
| GRCh38 L 16T default K vs `golden/defK/L.t16.sam` | STRICT_IDENTICAL |

The base binaries in the timing runs were also STRICT_IDENTICAL (4/4).

chr21 M at t = 16 with default K does not fit the 4 GB small-test cap: the cgroup kills **both** stock-z and p6 (exit 137). That configuration was therefore run with `-K 1e8`, and 16T default K is covered by the GRCh38 L defK golden.

### Test-harness note: a stock UB case

A test block whose 64 lanes all have empty windows (`nrow = 0`) makes **stock** store `rowMax[-1]`. ASan reports a heap-buffer-overflow at stock `kswv.cpp:552`, and in a plain build this corrupted the heap of an early `kswv8_test` version ("corrupted double-linked list").

This is the documented p5 UB case. `kswv8_test` now keeps empty windows next to a non-empty lane. The new code's own `nrow <= 0` handling is covered under ASan by `kswv_test`.

## 4. Timing

### 4.1 Kernel microbenchmark

`tmp/p6kswv/kb/kbench2` replays real `getScores8` calls dumped from a chr21 S run: 241 calls, 401,234 lanes, windows 1362 × 151.
- Each batch runs base and new back to back, alternating which goes first. This is an in-process rotation, so host drift cancels.
- The run is re-chunked to 370-lane batches, as at 16T on GRCh38: about 18% of blocks are padded.

| Batches | phase 0 | phase 1 | total (8-bit calls) |
|---|---:|---:|---:|
| re-chunked to 370 lanes (3 reps; per rep 1.490 / 1.488 / 1.489) | 17.21 → 11.68 s, **1.47×** | 2.14 → 1.31 s, **1.63×** | 19.35 → 13.00 s, **1.49×** |
| as dumped (1T batches, about 1660 lanes; 2 reps) | 1.43× | 1.69× | **1.45×** |

Every replayed lane is checked against stock: EXACT OK, 401,234 lanes, 0 fast-DP reruns.

Step by step, each step paired against the previous one (same harness):
- 4-row int8 DP: 1.24×;
- dead lanes: +3–5%;
- mask-slot qe: +3–5%;
- SoA fill: 1.11×.

### 4.2 GRCh38 L, 16T, `-K 1e8`, harness, interleaved

`ticks_ksw` is rdtsc summed over threads for `mem_sam_pe_batch` (both kswv phases with packing), from the `P5_COUNTERS` builds.

| Run (order) | wall | PROCESS | WORKER_SAM | ticks_ksw | identity |
|---|---:|---:|---:|---:|---|
| base-ctr r1 | 111.58 | 96.46 | 29.38 | 654.2e9 | identical |
| p6-ctr r1 | 107.64 | 91.41 | 23.15 | 428.6e9 | identical |
| base (release) | 110.08 | 95.08 | 28.62 | – | identical |
| p6 (release) | 106.88 | 91.78 | 23.16 | – | identical |
| p6-ctr r2 | 109.22 | 93.98 | 23.74 | 443.4e9 | identical |
| base-ctr r2 | 120.02 | 104.50 | 31.55 | 706.3e9 | identical |
| base-ctr r3 | 122.79 | 107.64 | 30.69 | 678.8e9 | identical |
| p6-ctr r3 | 117.81 | 103.24 | 24.99 | 467.5e9 | identical |
| p6 defK (release) | 114.37 | 99.39 | 24.50 | – | identical (defK golden) |

Host load rose during the series; each base/p6 pair ran back to back.
- Per pair, PROCESS: 1.055×, 1.112×, 1.043× (counters builds) and 1.036× (release).
- Medians of the counters builds:
  - ticks_ksw: 679e9 → 443e9 (1.53×), i.e. 302 → 197 thread-s at 2.25 GHz, which saves about 105 thread-s, or 6.5 s of wall at 16T;
  - WORKER_SAM: 30.69 → 23.74 (1.29×).
- Max RSS is unchanged (20.4–20.5 GB). The p6 object holds 287 KB more per thread for the mask slots.

## 5. Not done, and why

- **VBMI `vpermb` build.** In the mask-free columns, the score lookup is xor + `vpshufb`; `vpermb` would still need xor + permute. In dummy columns the zero-masked `vpshufb` already gives score 0 at no extra cost. VBMI would therefore save no operation in the DP, and the transposes are now under 1% of the time. A separate dispatch build is not worth it.
- **16-bit kernel.** L has 0 of 20.1M rescue lanes in 16 bits (150 bp reads). It would need ≥ 250 bp mates or large `-A`, so it is left as is.
- **Removing the per-cell compare** (the remaining ~15% of the cell cost for qe). The alternatives were measured or estimated and were slower:
  - 16-bit (H, column) keys: 0.95×;
  - recomputing from checkpoints: nearly every row updates gmax in some lane;
  - storing H rows: more stores than the compare saves.
- **Biased int8 domain without saturating ops:** measured equal (Section 1).
- **More than 4 rows per pass:** 3 and 4 rows measured equal. Register pressure grows past 4.
