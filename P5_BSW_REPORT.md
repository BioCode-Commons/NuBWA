# P5: seed extension (BSW) — B8 kernels, B6 lazy extension

Branch `p5-bsw` (based on `opt` 2bc2014). AVX-512BW, gcc/g++ 15.

## Result

**Identity.** The default build is byte-identical to stock on every test run (table in
"Identity matrix"). That covers GRCh38 S, M and L at -K 1e8, L at default K at 16T, and the
chr21 matrix (S and M, 1/8/16 threads, fixed and default K). The new AVX-512 kernels give
the same outputs **and leave the same DP-buffer state** as the stock kernels. This was checked
on every one of 9.1M dumped tasks (3.3M GRCh38, 5.8M chr21) and on 3.8M synthetic tasks.

**Speed.** Interleaved kernel-only A/B on 3.3M GRCh38 tasks: 16-bit kernel 0.705x, 8-bit
0.75x, both together 0.71x of stock time. On L at 16T (medians of 4-5 interleaved runs per
build):
- per-thread BSW time: 31.1 s for the opt base, 24.2 s with the new kernels (-22%), 21.4 s
  with the opt-in lazy extension added (-31%);
- PROCESS: 115.6 s, 109.1 s (-5.6%) and 111.7 s.

PROCESS noise on this shared host is about +-5 s (section 6).

**B6 (lazy extension)** is implemented, but only as an opt-in (`BWAOPT_BSW_LAZY=2`). The purge
decisions it makes ahead of time are exact (0 mismatches against the real purge loop). On
GRCh38 it skips 24.7% of extension tasks. It is still not bit-exact against stock in one
respect: the stock 16-bit kernel reads one uninitialised DP cell, so its result for a few
tasks in a million depends on earlier batches and on heap contents. Any change to the
batches, including lazy extension, can change those results. See "Stock kernel reads stale
memory", the main finding of this phase. That finding also matters for p1-mech (persistent
BSW buffers).

## 1. Analysis

### 1.1 Which tasks go to which kernel
Dumped from GRCh38 S at -K 1e8 (`BWAOPT_BSW_DUMP`, `test/bsw/bsw_test stats`): 3,303,017
tasks for 100k pairs, 33 per pair, as on L (131.5M / 3.98M).

| | left | right | share |
|---|---:|---:|---:|
| 8-bit (64 lanes) | 534,882 | 480,031 | 30.7% |
| 16-bit (32 lanes) | 892,697 | 1,395,407 | 69.3% |
| scalar | 0 | 0 | 0 |

There were no band retries (w=200) at all. Routing (bwamem.cpp `sortPairsLenExt`) is
8-bit iff len1 < 128 && len2 < 128 && h0 + min(len1,len2)*a < 128. The 16-bit tasks fail it
because of:
- length only: 482,385
- score bound only: 541,318
- both: 1,264,401

Right extensions carry h0 = the left-extension score (≈ read length), and the reference
window is query + max gap (≈ 2x query), so most go to the 16-bit kernel.

**Sending more tasks to the 8-bit kernel is not exact.** 125,780 of the 16-bit tasks routed
by the score bound alone finish with score and gscore < 128. The bound is still the only
proof that no cell overflows int8. Worse, the 8-bit and 16-bit kernels do not compute the
same thing at the band edges: the 8-bit head/tail update uses the row's beg/end, the 16-bit
one uses nbeg/nend (see 1.4). So rerouting could change results even without overflow.
Documented, not done.

### 1.2 Lane utilisation (16-bit kernel, opt-in counters `-DBSW_STATS`)
GRCh38 S, 71,883 groups of 32:

| counter | value |
|---|---:|
| rows computed / rows allocated (sum of nrow) | 10,877,107 / 12,068,058 (90.1%) |
| rows in which every lane had already exited | 54,088 (0.5%) |
| column iterations (vector cells) | 636,853,321 (58.5 per row) |
| live lane-cells / computed lane-cells | 56.5% |
| SIMD padding: lane rows used / allocated | 0.979 (8-bit 0.913) |
| SIMD padding: lane columns used / allocated | 0.937 (8-bit 0.833) |
| head/tail scan iterations (stock loops) | 541,859,754 |
| trimming loop iterations | 166,777,803 |

Padding is negligible, because tasks are sorted by len1 before grouping. Stopping a group
once all lanes have exited would save 0.5% of rows, so it was not pursued. The real waste
is within the band: 43.5% of computed lane-cells belong to lanes that have exited or lie
outside their own band. That is because one group covers the union of 32 bands with
different widths (myband depends on qlen). Regrouping by query length would reduce it, but
that is a change of batching (see 1.4).

Section profile of the stock-equivalent 16-bit kernel before the head/tail and wrapper
changes (rdtsc, GRCh38 S): column loop 58%, head/tail scans 19%, packing (AoS to SoA) 9%,
trimming 7%, narrowing 3%, row end 3%.

### 1.3 Purged extensions (B6)
In stock, every seed of every chain is extended (left, then right), and only afterwards
does the containment purge drop seeds whose region is already covered by an earlier kept
alignment (bwamem.cpp, the "Discard seeds" loop). A seed s is purged iff:
1. some earlier **kept** alignment p (in processing order: chain, then seeds by descending
   score) contains s and has s "around" its diagonal; this uses p's final
   qb/qe/rb/re/w/seedlen0; and
2. no earlier non-purged seed of the same chain overlaps s on a different diagonal.

So s's decision depends only on the final extensions of the earlier kept seeds and on the
decisions for earlier seeds. Alignment p always lies inside its chain's reference window
[rmax0, rmax1), which is fetched before extension. A seed outside that window cannot be
contained in p, whatever p's extension turns out to be. This gives an exact incremental
rule:
- s is purgeable now if a finished kept p contains it and the overlap test can be
  evaluated;
- s is certainly kept if no unfinished or undecided earlier seed has a window covering s;
- otherwise s is decided in a later wave.

`BWAOPT_B6_SIM=<waves>` replays this on the finished extensions of a normal run. It counts
what a lazy schedule would extend, and checks every decision against the real purge loop:

| data | seeds | purged | tasks stock | tasks lazy (2 waves) | saved | decision mismatches |
|---|---:|---:|---:|---:|---:|---:|
| GRCh38 S | 2,778,073 | 606,377 | 3,303,017 | 2,485,929 | 24.7% | 0 |
| GRCh38 S, unlimited waves | | | | 2,465,630 | 25.4% | 0 |
| chr21 S | 3,178,002 | 565,378 | 5,775,727 | 4,784,842 | 17.2% | 0 |

The waves on GRCh38 S:
- wave 0 extends the top seed of every chain (2.40M tasks);
- wave 1 decides almost everything else (37k tasks kept);
- a final speculative wave extends the 31k seeds still undecided (53k tasks).

### 1.4 Stock kernel reads stale memory (important for every BSW and buffer change)
`smithWaterman512_16` zeroes `F[0 .. ncol-1]` of each 32-lane group, but not `F[ncol]`. After
each row, the head/tail update runs over [nbeg, nend], and nend can be ncol before any row
has written column ncol. That happens when ncol > w+1, i.e. a query longer than 101 in the
group. So the per-lane tails, and from there gscore/gtle and occasionally score, depend on
whatever `F16_[ncol]` held: the value left by an earlier group in the same call, or heap
contents. The buffer is `_mm_malloc`'d per `mem_chain2aln_across_reads_V2` call. The 8-bit
kernel does its head/tail update over the row's own beg/end and has no such read.

Evidence (test/bsw, replaying dumped batches through the stock kernel):
- **chr21 S.** Replaying with any buffer state other than the original run's changes the
  outputs of 8 to 20 of 3.03M 16-bit tasks (fill 0: 8, fill 1/7/255: 20). This is gscore and
  gtle, sometimes score/qle/tle.
- **GRCh38 S.** The original run matches "F[ncol] = 0" for every task. With non-zero fills,
  9 tasks change.
- **Only this read.** With `F[ncol]` zeroed, results do not depend on the buffer fill at
  all.
- **Batch independence.** With `F[ncol]` zeroed, every one of the 3,303,017 GRCh38 S tasks
  gives exactly its original output when run alone in a group, and when run in randomly
  shuffled, randomly sized groups. That is 0 mismatches, so lane results are a function of
  the task alone.

Consequences:
- **Stock output can depend on heap history.** In principle it can change with thread
  scheduling and with allocation patterns. The goldens were reproducible, so the effect is
  rare in practice.
- **New kernels must reproduce the F state, not just the outputs.** A bit-exact kernel has
  to reproduce the stock F buffer contents after every group, because later groups read
  them. The new kernels do (verified, see 3).
- **Rebatching is not bit-exact.** Anything that changes the BSW batches cannot be bit-exact
  against stock for those rare tasks: lazy extension, regrouping by query length, rerouting
  8/16 bits, making the BSW objects or buffers persistent (p1-mech), or a different heap
  layout.
- **The fix.** `BWAOPT_BSW_FNCOL0=1` zeroes `F[ncol]` per group (one more vector store per
  group). It makes the kernel batch-independent and deterministic. It reproduced every
  golden it was run on: L at -K 1e8 alone, and as part of lazy mode L (also at default K),
  M, S and chr21 (see matrix). If the project accepts "stale F[ncol] reads as 0" as
  the reference semantics, B6 and regrouping become exactly verifiable. That is a lead
  decision; it is off by default here.

## 2. Changes (commits on p5-bsw)
1. `2ccfde8` Opt-in task dump `BWAOPT_BSW_DUMP` (bwamem.cpp) and test/bsw (see 4).
2. `5604aec` 16-bit kernel; `1ce342c` 8-bit kernel; same restructuring in both:
   - **Column loop (one DP row).** About 19 vector operations per cell instead of ~33. All
     values and all stores to H/F are identical:
     - band masks: `in(j) = head<=j<=tail` for the stores, `head<=j && j+1<=tail` for the
       row maximum. The stock loop computes these from 3 compares and 2 ORs per column; now
       the compares are masked and the values are carried from column to column.
     - h11 is zeroed outside in(j+1) when it is computed, which is exactly the value the
       stock loop stores one column later. Where the row maximum or gscore use h11,
       in(j+1) holds (for gscore: a live lane has head < tail, and j+1 = qlen = tail).
     - m11 = (h00 ? h00+sbt : 0) is replaced by max(m11, 0). This changes neither
       h11 = max(m11,e,f) nor max(m11-oe,0), because e, f >= 0. With m11, e, f >= 0 and
       < 2^15 (2^7), the gap updates are max(subs(m11,oe), subs(e,e_ext)) with unsigned
       saturation. Mismatch and ambiguity use a masked saturating subtract, match a masked
       add. Generic scoring parameters, if ever negative, fall back to the stock arithmetic
       (mode 2).
     - no ambiguity handling in rows and groups without N.
     - one open+extend subtraction when o_ins+e_ins == o_del+e_del (the default).
     - maxRS1 is updated through a masked max, which keeps the dependency chain short; the
       compare for y1 uses the previous maxRS1.
     - gscore/max_ie only in the columns j >= minq (split loop, no branch per column).
   - **Head/tail update.** Per live lane: first/last column with F|H != 0, by masked
     min/max over columns. The scan stops once every live lane has one; stock went on
     until a column where all lanes were non-zero. Results are identical. Scan iterations
     drop from 542M to 430M, and each iteration is cheaper.
   - **Trimming.** Same zero stores, through masked stores (no loads).
   - **Wrappers.** No scalar zero stores to H1/H2: every one of them was overwritten
     before use. The rows that are not overwritten (H2[maxLen1] = DUMMY1, H1[maxLen2] = 0)
     are stored as vectors.
   - Opt-in work counters `-DBSW_STATS`.
3. `8ec7280` (opt-in, default off):
   - `BWAOPT_BSW_LAZY=<waves>` lazy extension;
   - `BWAOPT_BSW_FNCOL0=1` zeroes F[ncol], and is implied by lazy;
   - `BWAOPT_B6_SIM=<waves>` simulation.

   The stock left/right extension code is wrapped in a lambda, otherwise unchanged. In
   default mode it is called once, as before; in lazy mode once per wave. After the purge
   loop, lazy mode aborts if any seed it did not extend was kept; this never triggered.

Allocations and their order are unchanged in the default path (relevant because of 1.4).
All new code sits under the existing ISA guards. `make multi` builds sse41, sse42, avx,
avx2, avx512bw and the dispatcher.

## 3. Why the kernels are exact
Every transformation above is a value-level identity under invariants of the stock kernel:
- H, E and F are >= 0 (stored H/F are masked or clamped).
- Scores are below 2^15, respectively 2^7: the routing bound guarantees it.
- head <= tail for live lanes.

Verification with test/bsw:
- **Dumped tasks.** Every batch from GRCh38 S (3,303,017 tasks) and chr21 S (5,775,727
  tasks) was run through the stock kernels (built from 97978f9) and the new ones. The same
  buffer fill was written before each call, and outputs **and the complete F buffer
  afterwards** were compared for fills 0, 85 and 255. Result: 0 differences. Without a fill,
  i.e. with each object carrying its own history across all batches, there were also 0
  output differences.
- **Synthetic tasks.** 3.8M tasks, 0 output and 0 F-buffer differences. They cover:
  - random and mutated sequences with up to 10-base indels at high rate and 20% N;
  - lengths up to 3000;
  - h0 at the 8/16-bit limits and mixed lengths per group;
  - random band widths, and random scoring and gap parameters including zero penalties and
    o_ins != o_del.

## 4. Test tools (`test/bsw`)
`build.sh` links the stock kernels (from git) next to the src/ ones. `bsw_test`:
- `verify <dump> [indep]`: replay, compare outputs and F state, re-batch;
- `bench` and `abbench`: interleaved per-batch A/B timing;
- `stats`: routing and padding statistics;
- `synth`: synthetic edge cases.

`BSW_TEST_FILL=<byte>` sets the DP buffers before every call. `BSW_TEST_INDEP=new` runs the
re-batching check with src/.

## 5. Identity matrix
Strict = `bench/cmp_strict.sh`, byte-identical after removing @PG; for GRCh38 this is the
harness's identity.json.

Default build = HEAD 992371d (`c3`). Kernel-only build = 1ce342c (`k1`).
Lazy = HEAD with `BWAOPT_BSW_LAZY=2`, which implies the F[ncol] = 0 kernel; one earlier
lazy build (`lazy2`, without F[ncol] = 0) is marked as such.

GRCh38 runs used the harness with `BWAOPT_CAP=rlimit` on CPUs 46-48,53-55,60-62,67-69,74-77.
Goldens: bench/golden/K1e8/{S,M,L}.sam and defK/L.t16.sam.

| set | K | T | default (c3) | kernel only (k1) | lazy (c3) | lazy2 | F[ncol]=0 only |
|---|---|---:|---|---|---|---|---|
| L | 1e8 | 16 | identical (2 runs) | identical (2 runs) | identical (3 runs) | identical | identical |
| L | default | 16 | identical | identical | identical | identical | |
| M | 1e8 | 16 | identical | | identical | | |
| S | 1e8 | 16 | identical | identical (2 runs) | identical | identical | |

The opt base was also identical in all 5 of its L timing runs.

chr21 (ref-small; reads data/{S,M}; compared with build/stock/bwa-mem2.avx512bw at the
same -t/-K). CPUs 158-159; 8 and 16 threads run oversubscribed.

| set | K | 1T | 8T | 16T | 2T |
|---|---|---|---|---|---|
| S default build (k1; c3 at 2T) | fixed | identical | identical | identical | identical (c3; also c2 with lazy and with F[ncol]=0) |
| S default build | default | identical | identical | identical | |
| S lazy (c3) | fixed | identical | identical | identical | |
| S lazy (c3) | default | identical | identical | identical | |
| M default build (c2 = c3 default path) | fixed / default | | | identical / identical | |
| M lazy (c3) | fixed | | | identical | |

Kernel level, at HEAD and at 8ec7280 (the kernels are the same apart from the
out-of-range parameter guard):

| test | tasks | output diffs | F-buffer diffs |
|---|---:|---:|---:|
| GRCh38 S dump, fills none / 0 / 85 / 255 | 3,303,017 each | 0 | 0 |
| chr21 S dump, fills none / 0 / 85 / 255 | 5,775,727 each | 0 | 0 |
| synthetic, 5 seeds (incl. generic/out-of-range parameters) | 3.8M | 0 | 0 |

`make multi` (sse41, sse42, avx, avx2, avx512bw, dispatcher) builds. The double-precision code
in bwamem.cpp is untouched, and so are FP flags. Checked by disassembly:
mem_approx_mapq_se is instruction-identical to the opt base; mem_pestat differs only in the
relative offset of a cold assert path. Both have the same FMA sequence as stock (5 and 8
vfmadd).


## 6. Timing
### Kernel only (`test/bsw abbench`, GRCh38 S tasks)
Per batch, stock and new kernels run interleaved; CPU 159, 2 repetitions:

| kernel | stock s | new s | new/stock |
|---|---:|---:|---:|
| 8-bit | 1.530 | 1.152 | 0.752 |
| 16-bit | 17.034 | 12.009 | 0.705 |
| total | 18.564 | 13.161 | 0.709 |

Earlier repetitions gave 0.70-0.72. The host is shared, so absolute times vary by about
+-15%.

### L, 16T, -K 1e8, GRCh38 (harness)
Runs were interleaved through the shared lock: base, k1, base, k1, lazy2, ..., base, lz,
c3, base, lz. "BSW" is the stock profile's `BSW time, avg` (per thread: setup, kernels,
post-processing and purge).

| build | runs | BSW s (median) | PROCESS s (median) | wall s (median) |
|---|---:|---:|---:|---:|
| opt base (2bc2014) | 5 | 31.13 (29.6-33.3) | 115.62 (111.2-123.0) | 130.73 |
| default: kernels (k1 x2, c3 x2) | 4 | 24.16 (22.9-25.4) | 109.05 (105.0-115.5) | 124.15 |
| lazy extension (c3 lazy x3) | 3 | 21.36 (21.3-22.1) | 111.67 (108.0-112.5) | 126.72 |
| lazy2 | 1 | 20.38 | 107.37 | 122.32 |

Default K at 16T: BSW is 24.65 (k1) and 22.56 (c3), against 21.97 (lazy2) and 19.19
(lazy, c3).

Per-thread BSW time falls 22% with the new kernels (31.1 to 24.2 s) and 31% with lazy
extension on top (to 21.4 s). PROCESS falls 5.6% for the default build (median). The
non-BSW part of PROCESS varied between 81 and 90 s across runs of the same binary on this
shared host, so PROCESS differences below about 5 s are within noise. That is also why the
lazy PROCESS median is not below the default one even though its BSW time is. The BSW
saving should carry over to wall time one for one: every thread runs BSW.

Where lazy extension spends its time on L (16 threads summed, lazy2 run):
- decisions 82.3 Gticks (36.6 thread-s), before the per-chain rewrite (f3576c4), which
  reduces them;
- extension 462 Gticks;
- tasks per wave: 95.5M, 1.5M and 2.0M (fallback), 99.0M in total against 131.5M in stock
  (-24.7%).

Small waves cost more per task, because each extension pass constructs the BSW objects and
re-sorts. With p1-mech's persistent objects that overhead should mostly go.


## 7. Not done / documented
- **Rerouting 16-bit tasks to the 8-bit kernel** (1.1): not exact.
- **Regrouping tasks by query length** to raise the 56.5% live-lane share: only possible
  with F[ncol] = 0 semantics (1.4).
- **Early exit once all lanes have exited**: 0.5% of rows, not worth it. It would also change
  the F state seen by later groups.
- **SIMD transposition for packing.** The redundant H stores are gone; packing is now ~6% of
  16-bit kernel time. A masked-load plus 32x32 byte-transpose version could save about
  two thirds of that.
- **Reducing the head/tail scans** (15%) by skipping per-lane known-zero columns: tried,
  only 7% fewer iterations, reverted. Columns before the row's beg can hold stale non-zero
  values, so per-lane skipping is not provably exact.
- **Note for p1-mech.** Persistent BandedPairWiseSW buffers change what F[ncol] holds when
  it is read (1.4). That is rare, but not bit-exact against stock in principle; zeroing
  F[ncol] (`bsw_fncol_zero`) removes the dependence.
