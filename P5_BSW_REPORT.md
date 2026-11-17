# P5: seed extension (BSW) — B8 kernels, F[ncol] = 0, B6 lazy extension, regrouping

Branch `p5-bsw`, rebased onto `opt` 4dd1d79 (includes p5-sam). AVX-512BW, gcc/g++ 15.

**Reference semantics.** The lead adopted "F[ncol] is zeroed per 16-bit group" (stock-z,
bench/FNCOL0_EVIDENCE.md). Edge cases are compared against stock-z
(build/stock-z/bwa-mem2.avx512bw, or in test/bsw the stock kernels with the same one-store
patch). On GRCh38 and chr21, stock-z output is identical to stock.

## Result

**Identity.** The final default build (02af8e6; 3762a9f only touches the -DBSW_STATS
counters) is strictly identical to the goldens (bench/cmp_strict.sh) on:
- GRCh38, -K 1e8: L at 16T (2 runs) and 32T, M and S at 16T;
- GRCh38, default K: L at 16T;
- the chr21 matrix against stock-z: S at 1/8/16T with fixed and default K, M at 16T with
  fixed and default K.

That build includes:
- the faster kernels;
- F[ncol] = 0;
- lazy extension;
- persistent per-thread BSW objects;
- the new task order.

`make multi` builds every ISA, and the AVX2 binary is identical to stock AVX2 on chr21.
Section 5 has the full matrix, and section 3 separates what is argued from what is only
measured.

**Speed (L, 16T, -K 1e8, opt 4dd1d79 base vs this branch, interleaved runs).**

| build | BSW per thread | PROCESS |
|---|---:|---:|
| opt base (2 runs) | 34.49 / 35.32 s | 104.69 / 104.93 s |
| this branch (2 runs) | 19.57 / 21.22 s | 86.31 / 89.26 s |

On the means, that is BSW −42% (34.9 to 20.4 s) and PROCESS −16% (104.8 to 87.8 s). The parts:
- kernels alone: 0.71x of stock time;
- lazy extension: skips 24.7% of the tasks;
- regrouping: kernel time 0.886x for 16-bit groups, 0.884x for all of them;
- persistent objects: no 2 x 2 MB allocation per kernel call and no 12 MB of DP buffers per
  chunk.

## Review fixes (Astra) and lead decisions
| item | status |
|---|---|
| 0 rebase onto opt (p5-sam) | done, no conflicts |
| 1 signed-wrap arithmetic | Fast paths are used per group only when no stock intermediate can wrap (3.1); otherwise the group runs the stock signed arithmetic. Both review examples are deterministic regressions: the 8-bit case gives stock score 75, reproduced. |
| 2 buffer lifetimes | Superseded by the lead decision. Objects are now persistent per thread (AVX-512); non-AVX-512 builds keep stock's construction point and lifetime (until function exit). The report no longer claims an unchanged allocation order for the earlier commits. |
| 3 F[ncol] init overrun | Original loop plus one explicit store; regression at ncol = 32767 |
| 4 experimental gate | `-DBWAOPT_EXPERIMENTAL` gates BWAOPT_BSW_DUMP, BWAOPT_B6_SIM and BWAOPT_BSW_TICKS. A default binary contains none of the names and behaves as the default with all of them set (tested: identical, no dump file). Lazy extension is default; `BWAOPT_BSW_LAZY=<n>` changes the waves, and 0 restores the stock schedule. |
| 5 tests | see 3.2 and 4 |
| 6 BSW_STATS races | per-thread counters, added up at thread exit or flush |
| 7 report | coverage vs argument separated (3) |
| FNCOL0 default | yes: AVX-512 16-bit kernel, always |
| LAZY=2 default | yes (AVX-512 builds); abort check active |
| persistent objects (replaces P1 B4's BSW part) | per tid, kept for the run; SoA buffers per object |
| regroup 16-bit tasks | 8- and 16-bit tasks ordered by (len2/4, len1) |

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
one uses nbeg/nend. So rerouting could change results even without overflow.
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
different widths (myband depends on qlen). Section 2.5 regroups the tasks to reduce this.

Section profile of the stock-equivalent 16-bit kernel before the head/tail and wrapper
changes (rdtsc, GRCh38 S): column loop 58%, head/tail scans 19%, packing (AoS to SoA) 9%,
trimming 7%, narrowing 3%, row end 3%.


### 1.3 Purged extensions (B6)
In stock, every seed of every chain is extended (left, then right), and only afterwards
does the containment purge drop seeds whose region is already covered by an earlier kept
alignment (bwamem.cpp, "Discard seeds"). A seed s is purged iff:
1. some earlier **kept** alignment p (processing order: chain, then seeds by descending
   score) contains s and has s "around" its diagonal; this uses p's final
   qb/qe/rb/re/w/seedlen0; and
2. no earlier non-purged seed of the same chain overlaps s on a different diagonal.

An alignment never leaves its chain's reference window [rmax0, rmax1), which is fetched
before extension. So s can be decided:
- as purged, as soon as a finished kept p contains it (and the overlap test can be
  evaluated);
- as kept, as soon as no unfinished or undecided earlier seed has a window covering s;
- otherwise in a later wave.

`BWAOPT_B6_SIM` (experimental) checks every decision against the real purge loop on GRCh38
S:
- 0 mismatches;
- 2 waves: 3,303,017 to 2,485,929 tasks (−24.7%); unlimited waves: −25.4%;
- wave 0: 2.40M tasks; wave 1: 37k; fallback wave: 53k.

### 1.4 The stale F[ncol] read (resolved)
The stock `smithWaterman512_16` zeroes `F[0 .. ncol-1]` of a group but can read `F[ncol]`
(head/tail update with end = nend = ncol) before writing it. Its result could therefore
depend on what earlier groups or the heap left there:
- chr21 replays: 8–20 of 3.03M tasks;
- GRCh38: 9 tasks under non-zero fills.

The lead adopted zeroing as the reference (stock-z). It reproduces every golden. With it,
every task's result is a function of the task alone, as measured below (3.2). That is what
makes lazy extension, persistent buffers and regrouping exact.

## 2. Changes (commits on p5-bsw, oldest first)
1. `20b7208` Task dump (`BWAOPT_BSW_DUMP`, now experimental) and `test/bsw`.
2. `ccef671` 16-bit kernel, `0989fd7` 8-bit kernel: about 19 instead of about 33 vector
   operations per cell, with the same values and the same H/F stores:
   - band masks carried from column to column;
   - h11 zeroed outside in(j+1) when it is computed;
   - max(m11, 0) with saturating gap updates (fast paths, 3.1);
   - no ambiguity handling in groups without N;
   - one open+extend subtraction when insertions and deletions cost the same;
   - masked-max row maximum;
   - gscore only in the columns j >= minq;
   - head/tail scans that stop once every live lane is resolved;
   - masked-store trimming;
   - no redundant scalar H stores in the wrappers.
3. `f30a230`, `f9f3ec7` Lazy extension (per-chain decisions), B6 simulation.
4. `a27f9e8`, `e841453` Fast paths only where exact (parameter guard, then a per-group
   no-wrap bound), F[ncol] init fix, experimental gate, per-thread counters, tests.
5. `9b2b893` F[ncol] = 0 always (AVX-512 16-bit kernel); lazy extension by default;
   persistent per-thread BandedPairWiseSW objects; per-object SoA buffers in the AVX-512
   wrappers.
6. `4127997` Task order (len2/4, len1) for the 8/16-bit kernels (2.5). The second band
   try uses a scratch array (2.5).
7. `02af8e6` Non-AVX-512 builds keep the stock schedule, order and object lifetimes. Their
   16-bit kernels keep the stock stale read and were not checked for batch independence.
8. `3762a9f` BSW_STATS macro fix (stats build only).

### 2.5 Regrouping
Before each 8/16-bit kernel call the tasks are sorted by (len2/4, len1); stock sorts by
len1. Lanes of a group then have similar query lengths, hence similar band widths. On the
GRCh38 S tasks (16-bit):
- column iterations: 636.9M to 596.2M;
- live share of computed lane-cells: 56.5% to 60.4%;
- interleaved kernel time: 0.886x (all tasks: 0.884x; chr21: 0.929x);
- 0 result differences.

Keys tried, as interleaved time ratios on 800k 16-bit tasks:

| key | ratio |
|---|---:|
| (len2, len1) | 0.876–0.885 |
| (len2/8, len1) | 0.873 |
| (len1/16, len2) | 0.934 |
| (len2/2, len1) | 0.867 |
| (len2/16, len1) | 0.872 |
| (len2/4, len1) | 0.859–0.869 |

The 8-bit kernel gets 0.837.

On the second band try, stock sorts the retry list in place (pairArray == tempArray). That
is harmless there only because the retries are already in len1 order. With the new order
they are not, so a scratch array is used. `lazy_test` exercises this path, and a mutation
that removes the scratch array is caught (44 differing reads).

## 3. Exactness: argument and measured coverage
### 3.1 Argued
Let T = 127 (8-bit) or 32767 (16-bit) and B = −128 or −32768.
- **Kernel transformations that do not depend on values.** Band masks, stores, head/tail
  scans, trimming, maxRS1/y1 and gscore/max_ie. They rely only on:
  - (head <= j and j+1 <= tail) implies in(j+1);
  - a live lane has head < tail <= qlen;
  - a lane's zero run ends at its first non-zero column.

  Generic mode (stock signed arithmetic for m11, E and F) is therefore stock-identical for
  any parameters.
- **Fast paths** (max(m11, 0) and unsigned saturating gap updates). Exact iff no stock
  intermediate wraps and H, E, F >= 0. A group uses them only if:
  - the parameters are in [0, T];
  - 1 − mismatch − (o+e) >= B and 1 − ambig − (o+e) >= B, for both gap types;
  - per lane, M0 + match·min(len1, len2) <= T. M0 is the largest boundary value that enters
    the arithmetic, read from memory: H_h rows 0..ncol, H_v rows 0..nrow−1.

  Every H/E/F value is at most M0 plus match times the matching steps on a path, and there
  are at most min(len1, len2) such steps (padding and N never match). The F[ncol] cell
  never enters the arithmetic.
- **Wrappers.** The H stores that were dropped were overwritten before any read. The SoA
  rows a kernel reads are written for every group, so per-object SoA buffers are
  equivalent to stock's per-call ones.
- **Lazy decisions** (1.3). These are exact given that a task's extension result does not
  depend on the other tasks.
- **Batch independence is measured, not proven.** Regrouping, lazy extension and
  persistent buffers rely on it. A full proof would have to show that the shared
  [beg, end) column range and the stale columns end+1, end+2 never change a lane's
  in-band values once F[ncol] is zero. The replays below are the evidence.

### 3.2 Measured
| test | size | result |
|---|---:|---|
| new vs reference kernels (stock-z kernels, test/bsw), GRCh38 S dump: DP buffers start equal (fill 90/0/255) and carry state across all calls, plus fill 85 refilled per call; all six outputs and the complete F, H_h, H_v buffers | 3,303,017 tasks x 4 | 0 output and 0 state differences |
| same, chr21 S dump | 5,775,727 tasks x 4 | 0 / 0 |
| batch independence, new kernel (F[ncol] = 0): each task alone, and in random shuffled groups of 1-200 | 3,303,017 + 5,775,727 | 0 differences from the in-batch result |
| regrouping (len2/4, len1) vs len1 order | 3,303,017 + 5,775,727 | 0 differences |
| synthetic tasks, carried state, complete DP state compared | 3 x ~1.14M (seeds 41-43) | 0 / 0 |
| `bsw_test regress` | 7 cases | identical outputs and state |
| `lazy_test`: mem_chain2aln on synthetic chains; stock order and schedule vs new order with 0/1/2/3/5 lazy waves | final code: 600 batches, 58,654 reads, 1.34M seeds, 471k purged, 5,746 second band tries (earlier runs: 1.13M seeds) | 0 differing reads |

Synthetic tasks cover:
- lengths up to 32767;
- h0 at the routing limit (scores 127 and 32767);
- exact and mutated copies with up to 10-base indels and 20% N;
- signed-wrap regimes (mismatch 40–139, gap open 60–199), plus 1/16 random generic
  parameter sets;
- random bands, ambiguous bases, stale-cell groups (queries > w+1, carried state).

Regressions:
- both review wrap cases;
- scores 127 and 32767;
- query length 32767;
- lengths 32767/32766;
- F[ncol] = 0 at ncol = 32767.

lazy_test chains:
- seeds on the true and on shifted diagonals;
- equal scores (ties);
- overlapping chains within ±50 bp;
- distant and reverse-strand chains;
- ALT-flagged chains;
- chains of up to 40 seeds, so that seeds are left for the fallback wave;
- reads with 60–130 bp insertions/deletions, which trigger second band tries.

Replays of the dumps (made with stock-semantics binaries) differ from the dumped outputs
for 3 (GRCh38) and 4 (chr21) tasks. All of them are in groups where the stale read is
possible (query > w+1). `verify` fails on any difference that is not of that kind.

## 4. Test tools (`test/bsw`)
- `build.sh`: builds `bsw_test`, linking the reference kernels (stock from git with the
  stock-z store) next to the src/ ones.
- `bsw_test`:
  - `verify <dump> [indep]`;
  - `synth <seed> <n>`;
  - `regress`;
  - `regroup <dump> <key> [bits]`;
  - `bench`, `abbench`, `stats`.
- `bsw_test` environment:
  - `BSW_TEST_FILL=<byte>`: initial DP buffers of both objects, default 90; state is then
    carried;
  - `BSW_TEST_REFILL=1`: refill before every call;
  - `BSW_TEST_ALLOW_STALE=1`: allow replay differences explained by the stale read;
  - `BSW_TEST_INDEP=stock`: re-batching checks with the reference kernels.
- `build_lazy.sh`: builds `lazy_test`, the scheduler test, against an experimental build.
- Dumps come from an experimental build (`BWAOPT_BSW_DUMP`). Build it with
  `make arch=avx512 CC=gcc-15 "CXX=g++-15 -DBWAOPT_EXPERIMENTAL"`.

## 5. Identity matrix (final default build; cmp_strict, @PG removed)
| set | K | T | result |
|---|---|---:|---|
| GRCh38 L | 1e8 | 16 | identical (2 runs) |
| GRCh38 L | 1e8 | 32 | identical |
| GRCh38 L | default | 16 | identical |
| GRCh38 M | 1e8 | 16 | identical |
| GRCh38 S | 1e8 | 16 | identical |
| chr21 S vs stock-z | fixed / default | 1, 8, 16 | identical (6 runs) |
| chr21 S, default binary with BWAOPT_B6_SIM, BWAOPT_BSW_TICKS, BWAOPT_BSW_DUMP set | fixed | 2 | identical, no dump file written |
| chr21 S, `BWAOPT_BSW_LAZY=0` | fixed | 2 | identical (stock schedule) |
| chr21 M vs stock-z | fixed / default | 16 | identical / identical |
| AVX2 binary (`make multi`) vs stock AVX2, chr21 tiny | fixed | 2 | identical |

Also identical on the way, rebased branch:
- e841453 build: L 16T and 32T at K1e8, L defK 16T, M;
- 9b2b893 build: L 16T.

The double-precision code is untouched and so are FP flags. mem_approx_mapq_se and
mem_pestat have the same FMA sequences as stock (checked by disassembly).

## 6. Timing
Kernel only (`abbench`, GRCh38 S tasks, interleaved per batch):

| kernel | new/stock time |
|---|---:|
| 16-bit | 0.705 |
| 8-bit | 0.752 |
| total | 0.709 |

Regrouping on top: 0.886 (16-bit).

L at 16T, -K 1e8, through the harness. The figures are BSW per thread / PROCESS / wall:

| build | run 1 | run 2 |
|---|---|---|
| opt base 4dd1d79 | 34.49 / 104.69 / 119.8 | 35.32 / 104.93 / 120.9 |
| final (f1) | 19.57 / 86.31 / 101.7 | 21.22 / 89.26 / 104.5 |
| 9b2b893 (no regrouping, e1) | 20.69 / 86.40 / 101.6 | 22.46 / 93.56 / 108.9 |

At 32T (CPUs incl. 158–159, shared with tests) the final build took PROCESS 68.04 s
(BSW 16.66 s); the e841453 build took 62.76 s (BSW 17.75 s). The host is shared; treat
differences of a few seconds in PROCESS as noise.

## 7. Not done / documented
- **Rerouting 16-bit tasks to the 8-bit kernel** (1.1): the kernels differ at band edges,
  so this is not exact.
- **Early exit once all lanes have exited:** only 0.5% of rows.
- **SIMD transposition for packing** (≈6% of 16-bit kernel time).
- **Per-lane skipping in the head/tail scans:** not provably exact; 7% fewer iterations.
- **Non-AVX-512 kernels:** stock semantics, stock schedule and order (2, item 7).
- **A formal proof of lane independence with F[ncol] = 0** (3.1).
