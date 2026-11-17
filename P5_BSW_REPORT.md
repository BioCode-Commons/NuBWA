# P5: seed extension (BSW) — B8 kernels, F[ncol] = 0, persistent BSW objects; opt-in B6 lazy extension and regrouping

Branch `p5-bsw`, rebased onto `opt` 82b720d (includes p5-sam and P1). AVX-512BW,
gcc/g++ 15.

**Reference semantics.** The lead adopted "F[ncol] is zeroed per 16-bit group" (stock-z,
bench/FNCOL0_EVIDENCE.md). Edge cases are compared against stock-z
(build/stock-z/bwa-mem2.avx512bw, or in test/bsw the stock kernels with the same one-store
patch).

## Result (final state, 7e575a4)

**Default build.** It contains:
- the new kernels;
- F[ncol] = 0;
- per-thread BSW objects owned by the run (mem_cache);
- per-object SoA buffers.

It keeps the stock schedule, task grouping and band retries. Identity:
- GRCh38: L 16T and 32T at -K 1e8, L at default K 16T, M and S at 16T, all identical to the goldens;
- chr21 against stock-z: S at 1/8/16T with fixed and default K, M at 16T with fixed and default K, and options
  `-B 100 -O 100,100` and `-A 2 -B 6 -O 8,8 -E 2,2` (each also with
  `BWAOPT_BSW_REGROUP=1`), all identical;
- `make multi`: builds every ISA. The AVX2 binary, with BWAOPT_BSW_LAZY=2 set (ignored), is identical to stock AVX2 on chr21 tiny.

**Opt-in `BWAOPT_BSW_REGROUP=1`.** It enables lazy extension (2 waves) and the
(len2/4, len1) task order, if the run's parameters exclude signed wraps (3.1). It is not
the default, because grouping can change a task's gscore/gtle in rare cases even without
wraps, in the stock(-z) kernel as well (1.5). With regrouping on by default (build
7e8d129), every test was identical:
- GRCh38: L 16T and 32T at -K 1e8, L defK 16T, M and S at 16T;
- chr21 against stock-z: S 1/8/16T fixed and default K, M 16T fixed and default K, and
  wrapping (-B 100 -O 100,100) and non-default (-A 2 -B 6 -O 8,8 -E 2,2) options.

**Speed (L, 16T, -K 1e8, harness; 3 interleaved runs per build, all strictly identical).**
Medians of BSW per thread / PROCESS / wall:

| build | BSW | PROCESS | wall |
|---|---:|---:|---:|
| opt 82b720d | 28.49 s | 90.67 s | 95.6 s |
| default (h1, 7e575a4) | 21.24 s (−25%) | 83.28 s (−8.2%) | 88.3 s |
| `BWAOPT_BSW_REGROUP=1` (2 runs) | 17.16 s (−40%) | 79.39 s (−12.4%) | 84.3 s |

The first h1 run (BSW 27.3 s, PROCESS 96.6 s) was an outlier on the shared host; the
other two were 21.2/82.9 s and 21.2/83.3 s.

The earlier comparison on opt 4dd1d79, with regrouping on, gave 34.9 s BSW for the base
and 20.4 s for this branch (means of 2 runs).

## Second review (Astra) fixes, 7e8d129 / 7e575a4
| item | status |
|---|---|
| 1 batch independence under signed wrap | The run-level decision `bsw_params_batch_independent()` (3.1) and a per-block seed-length check gate lazy waves and the task order; otherwise the stock schedule, grouping and retries are used for the whole run. The review counterexample is a regression: task A alone vs after 63 x B, with new == stock-z for both groupings and A differing between them. lazy_test asserts the decision for five parameter sets. Grouped mode also zeroes the padding lanes' h0. Further finding (1.5): regrouping is not exact even without wraps, so it is now opt-in. |
| 1b non-AVX-512 BWAOPT_BSW_LAZY | ignored, with a message (and BWAOPT_BSW_REGROUP likewise). The AVX2 binary with BWAOPT_BSW_LAZY=2 is identical to stock AVX2. |
| 2 cache ownership | `mem_cache.bsw[tid]` (bsw_cache): created on first use and freed in fastmap.cpp after the workers join. The scoring matrix is copied, and the key covers all constructor arguments plus the matrix contents. lazy_test allocates a new mem_opt_t for every batch (and frees the old one), cycling through 5 parameter sets. |
| 3 rebase onto 82b720d | done. The conflicts were P1's retained srt/srtgg scratch (kept: no free; srtgg is only read before the function returns) and tprof [0] to [tid]. |

## First review fixes (Astra) and lead decisions
| item | status |
|---|---|
| 0 rebase onto opt (p5-sam) | done |
| 1 signed-wrap arithmetic | Fast paths are used per group only when no stock intermediate can wrap (3.1); otherwise the group runs the stock signed arithmetic. Both review examples are deterministic regressions: the 8-bit case gives stock score 75, reproduced. |
| 2 buffer lifetimes | Superseded by the lead decision. Objects are now persistent per thread (AVX-512); non-AVX-512 builds keep stock's construction point and lifetime (until function exit). The report no longer claims an unchanged allocation order for the earlier commits. |
| 3 F[ncol] init overrun | Original loop plus one explicit store; regression at ncol = 32767 |
| 4 experimental gate | `-DBWAOPT_EXPERIMENTAL` gates BWAOPT_BSW_DUMP, BWAOPT_B6_SIM and BWAOPT_BSW_TICKS. A default binary contains none of the names and behaves as the default with all of them set (tested: identical, no dump file). With BWAOPT_BSW_REGROUP=1, `BWAOPT_BSW_LAZY=<n>` sets the number of waves (default 2, 0 = off). |
| 5 tests | see 3.2 and 4 |
| 6 BSW_STATS races | per-thread counters, added up at thread exit or flush |
| 7 report | coverage vs argument separated (3) |
| FNCOL0 default | yes: AVX-512 16-bit kernel, always |
| LAZY=2 default | was the default until 7e575a4; now opt-in via BWAOPT_BSW_REGROUP=1 (1.5). The abort check is active whenever lazy waves are used. |
| persistent objects (replaces P1 B4's BSW part) | per tid, kept for the run; SoA buffers per object |
| regroup 16-bit tasks | 8- and 16-bit tasks ordered by (len2/4, len1); opt-in (1.5) |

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

The lead adopted zeroing as the reference (stock-z). It reproduces every golden. Persistent
buffers are then exact: no state crosses groups. Regrouping still depends on 1.5.

### 1.5 Grouping can change results even with F[ncol] = 0
Two mechanisms make a task's result depend on the other tasks in its SIMD group. In both,
the stock kernel computes a group's union column range [beg, end), and each lane keeps its
own head and tail.

1. **Signed wraps** (review counterexample). Example parameters: mismatch 100, gap opens
   100. m11 − 101 can wrap to a positive value. It survives in F only in a column that
   exists because another lane of the group has a longer query. Task A, alone, gives
   gscore 72 / gtle 1; after 63 B tasks it gives 126 / 5. The run-level decision (3.1)
   excludes this.
2. **Tail update, without wraps.** The new tail is the lane's last non-zero column + 2,
   but it stays at tail + 2 when the group's end column itself is non-zero for the lane.
   Whether that happens depends on the group's end. So column qlen (the gscore column)
   can be reached in one grouping and not in another.

Synthetic tasks with wrap-free parameters, each run alone and in shuffled regroupings
(`BSW_TEST_SYNTH_INDEP=1`), show this with the stock-z kernel as well as the new one:
- 8 differences in 958,116 task runs (seed 61) and 14 in 935,322 (seed 62);
- mostly gscore −1 vs 0, which bwamem treats alike (`gscore <= 0`);
- one is a gtle difference at equal gscore (w = 7);
- one is at w = 200, the others at small synthetic band widths.

On real data no task differed: 9.1M dumped tasks, run alone and in shuffled groups, and
every GRCh38/chr21 run with regrouping on. Still, results are not provably
group-independent, so regrouping and lazy extension are opt-in.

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
- **Persistent objects and buffers.** No state crosses groups: F[0..ncol] and the H rows
  that are read are written for each group.
- **Lazy decisions** (1.3). These are exact given that a task's extension result does not
  depend on the other tasks.
- **Batch independence is false in general** (1.5). The default build does not rely on it.
  `BWAOPT_BSW_REGROUP=1` relies on it, guarded by the run-level decision
  `bsw_params_batch_independent()`. That decision allows regrouping only if, for
  T = 127 / 32767 and B = −128 / −32768:
  - a, b, o >= 0 and e >= 1;
  - a, b and o+e are at most T;
  - 1 − b − (o+e) >= B and 1 − 1 − (o+e) >= B, for both gap types;
  - min_seed_len·a − o_del − (T−1)·e_del >= B. These are the stock wrappers' unclamped
    first-column values. Every seed is at least min_seed_len long; this is checked per
    block.

  Together with routing, these exclude every signed wrap of a routable task. They do not
  exclude mechanism 2.

### 3.2 Measured
| test | size | result |
|---|---:|---|
| new vs reference kernels (stock-z kernels, test/bsw), GRCh38 S dump: DP buffers start equal (fill 90/0/255) and carry state across all calls, plus fill 85 refilled per call; all six outputs and the complete F, H_h, H_v buffers | 3,303,017 tasks x 4 | 0 output and 0 state differences |
| same, chr21 S dump | 5,775,727 tasks x 4 | 0 / 0 |
| batch independence, new kernel (F[ncol] = 0): each task alone, and in random shuffled groups of 1-200 | 3,303,017 + 5,775,727 | 0 differences from the in-batch result |
| regrouping (len2/4, len1) vs len1 order | 3,303,017 + 5,775,727 | 0 differences |
| synthetic tasks, carried state, complete DP state compared | 3 x ~1.14M (seeds 41-43) | 0 / 0 |
| `bsw_test regress` | 7 cases | identical outputs and state |
| `lazy_test`: mem_chain2aln on synthetic chains, stock order and schedule vs regrouping with 0/1/2/3/5 lazy waves; a fresh mem_opt_t per batch from 5 parameter sets (2 wrap-free, 3 wrapping); the run-level decision asserted | 600 batches, 1.37M seeds, 476k purged, 9,528 second band tries (seed 12); 300 more with the opt-in switch (seed 13) | 0 differing reads |
| synthetic batch independence with wrap-free parameters (`BSW_TEST_SYNTH_INDEP`) | 1.89M task runs | 22 differences, the same with the stock-z kernel (1.5) |
| review counterexample (`regress`) | 2 groupings | new == stock-z for both; the groupings differ |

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

## 5. Identity matrix (cmp_strict, @PG removed)
Final default build 7e575a4 (h1):

| set | K | T | result |
|---|---|---:|---|
| GRCh38 L | 1e8 | 16 | identical |
| GRCh38 L | 1e8 | 32 | identical |
| GRCh38 L | default | 16 | identical |
| GRCh38 M | 1e8 | 16 | identical |
| GRCh38 S | 1e8 | 16 | identical |
| chr21 S vs stock-z | fixed / default | 1, 8, 16 | identical (6 runs) |
| chr21 M vs stock-z | fixed / default | 16 | identical / identical |
| chr21 S vs stock-z, `BWAOPT_BSW_REGROUP=1` | fixed | 16 | identical |
| chr21 S vs stock-z, `-B 100 -O 100,100` (wrapping), default and REGROUP=1 | fixed | 4 | identical / identical |
| chr21 S vs stock-z, `-A 2 -B 6 -O 8,8 -E 2,2`, default and REGROUP=1 | fixed | 4 | identical / identical |
| chr21 S, default binary with BWAOPT_B6_SIM, BWAOPT_BSW_TICKS, BWAOPT_BSW_DUMP set | fixed | 2 | identical, no dump file |
| AVX2 (`make multi`) with BWAOPT_BSW_LAZY=2 vs stock AVX2, chr21 tiny | fixed | 2 | identical |

Regrouping on by default (build 7e8d129, g1; now `BWAOPT_BSW_REGROUP=1`): GRCh38 L 16T
and 32T at -K 1e8, L defK 16T, M and S at 16T; chr21 against stock-z: S 1/8/16T fixed and
default K, M 16T fixed and default K, `-B 100 -O 100,100`, `-A 2 -B 6 -O 8,8 -E 2,2`.
All identical.

Earlier builds on 4dd1d79 (f1, regrouping on):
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
