# Full-index validation

The comparison baseline is original NuBWA commit
`fa985dbf6de39488be223b00eaa6e42dc0332219`, not stock BWA-MEM2.
The frozen production source is local commit `063ade1`; the GitHub publication
contains its production files and updated English documentation, without the
local test or benchmark files.

**The requested performance condition is not yet met.** Final local simulation
achieved a median paired **3.448x SA-lookup speedup**, with all six pairs above
3x, but SMEM was slower in every pair. End-to-end time was essentially unchanged.
Startup is reported separately and is not a no-regression acceptance gate.
These are ARM64/SIMDe simulation results, not native AVX-512 or human-reference
performance measurements.

## Frozen implementation

- Full, unsampled SA with width computed from the actual indexed reference:
  `max(1, bit_width(N - 1))`. Human-scale 33-bit storage is an example, not a
  format constant. The final tiny and timing fixtures use 17 and 24 bits.
- Two-base rank storage with aligned directories and inline hot accessors.
  P1/P3 retain the original SIMD population-count selection and BW fallback;
  P2 uses base-specialized scalar calls. The original P1 singleton shortcut
  remains. The SIMD route shares endpoint work within a tile.
- The SMEM driver uses single-step calls at the original state-machine events.
  Speculative second-step caches and their slot maintenance were removed.
  The two-base storage/API remains available; its theoretical paired-access
  saving is not a measured benefit of the selected single-step driver.
- Full-SA locate uses a bounded 32-request prefetch queue and direct packed
  loads. Witness reuse, legacy coordinate projection, duplicate output slots,
  and occurrence order remain intact. This backend avoids the old hash/dedup
  work; the legacy locate backend retains its existing behavior.
- Every K8 through K14 query encoder uses block encoding, including partial
  tails. K1 through K7 are specialized too. K remains configurable, default 14;
  small references should use a smaller table, such as K10.
- New v2 sidecars store the selected prefix table, internal K10, and complete
  terminal rank metadata offline. K10 shares the selected table when K=10;
  other K values add a 16 MiB internal table. The v2 header is 1,024 bytes.
  Rank masks are compile-time constants.
- The reader accepts v1 sidecars with their 808-byte header. A v1 K10 table is
  reused directly; v1 with another K retains the explicitly logged runtime
  K10 compatibility build. Re-preparing the bundle removes that work.
- Reference identity, geometry, CRC, and semantic verification remain at load.
  Large payload validation uses at most eight workers with bounded state and
  a serial fallback. It does not reconstruct acceleration tables. Reference
  annotation decoding and optional editable `.alt` handling remain compatible.

The full backend allocates no legacy checkpoint, sampled-SA, or `TextSamples`
payload. Chaining decisions, DP, scoring/ties, shared SMEM and SeqPair layouts,
and floating-point options were not changed. No global LTO was introduced.

## Final correctness results

| Check | Result |
| --- | --- |
| Production Linux x86-64 SSE4.1 build, GCC 15.3 under emulation | Passed |
| Production AVX-512 seeding object compilation, GCC 15.3 | Passed; compilation, not native execution |
| Linux complete SAM, original vs candidate legacy/full v2 K8; 14 cases and two I/O/thread configurations | 56/56 comparisons passed |
| Adapted AVX-512 route, full v2 K8 | 20/20 comparisons passed |
| Adapted AVX-512 route, full v2 K10 | 12/12 comparisons passed |
| Adapted AVX-512 route, v1 K8 runtime-K10 compatibility | 8/8 comparisons passed |
| Adapted AVX-512 route, v1 K10 shared-table compatibility | 4/4 comparisons passed |
| Adapted AVX-512 route, actual v2 K14 | 4/4 comparisons passed |
| Existing sidecar prepare/load/profile smoke recipe | Passed |
| Final counter-free timing outputs, including warmups | All 14 complete SAM outputs identical |

The final production revision passed **104 complete-SAM comparisons**, in
addition to the timing-output checks. Comparisons include headers and record
order, with no field normalization. Fixtures cover valid short reads, SE/PE,
repeats, reverse complements, substitutions, indels, Ns, clipping, seeding and
occurrence thresholds, non-default scoring, narrow bands, and pairing/rescue
options. Identical argv, thread count, batch size, and I/O settings are used
within each comparison. Backend activation and zero legacy payload allocation
are required. Offline/shared K10 markers are checked where K10 is applicable;
`mem -k1` correctly does not use the internal K10 shortcut.

The actual final K14 sidecar is **4,311,986,368 bytes**. Its fifth section starts
at byte 4,295,209,152, beyond 4 GiB, and contains the 16,777,216-byte internal K10
payload. Construction, loading, and complete SAM were exercised. This is a
small reference with a real 4 GiB prefix table, not a human-reference build.

Focused final-v2 backend checks passed natively and under ASan/UBSan: every-row
SA/rank on K1/K8/K10 fixtures; all 1,048,576 internal K10 states, including empty
insertion states; move construction/assignment; v1 compatibility; and 29
malformed-v2 cases covering geometry, CRC, and section seams. Packed-width
helpers cover widths 1 through 57. Earlier retained-kernel checks include
8,730,192 SIMD same-tile differential intervals and 39,988 K1-through-K14 encoder
checks, including N/255 at every position and exact-K guard-page buffers.
The actual queue class passed sanitizer tests for wraparound, duplicates,
and witness gaps; a coordinate trace matched 805,417 values and their order.
These component checks do not replace complete mapper comparisons.

Test sources, runners, fixtures, logs, binaries, and manifests are retained
locally and excluded from the PR. The runtime container lacks `make`, so the
existing smoke recipe was invoked directly as
`python3 -B test/smoke.py ./bwa-mem2.sse41` after the successful production build.
Strict sidecar file binding was preserved; successful Linux runs built and
consumed their indexes on the container-local filesystem.

## Final K10 A/B timing

Configuration: macOS ARM64, Clang 21 `-O3`, SIMDe AVX-512 seeding with identical
platform adaptations in both arms, and unchanged SSE DP algorithms lowered
for ARM. The synthetic reference has 5,131,072 bases; input is 30,000 PE150 pairs
including repeats, exact reads, mismatches, indels, Ns, and clipping. Both arms
use K10, one mapping thread, and fixed `-K 1000000`, with identical auxiliary
sidecars and argv. The full arm uses the final v2 index. Index construction is
excluded. No diagnostic atomics or witness tracing are present in timed loops.

Each arm has one warmup, followed by six alternating AB/BA pairs. A sleep
inhibitor and internal/external clock plausibility guards are active; all
final rounds passed. Shared stage counters print nine decimal places, but
that precision does not remove timer/scheduling noise. External wall time
includes startup, validation, mapping, SAM output, and teardown.

| Metric | Original median | Full v2 median | Median paired full minus original |
| --- | ---: | ---: | ---: |
| P1 SMEM | 57.438 ms | 67.659 ms | +8.924 ms |
| P2 SMEM | 15.335 ms | 16.215 ms | +0.708 ms |
| P3 SMEM | 11.994 ms | 13.797 ms | +1.823 ms |
| Total SMEM | 91.706 ms | 104.420 ms | **+12.072 ms** |
| SA lookup, nested in SAL | 9.436 ms | 2.746 ms | **-6.831 ms** |
| SAL including chaining | 23.861 ms | 16.741 ms | -7.119 ms |
| Alignment extension | 2469.685 ms | 2463.360 ms | -1.161 ms |
| Worker SAM processing | 65.279 ms | 66.173 ms | +0.652 ms |
| Index loading/verification | 14.127 ms | 17.407 ms | +3.603 ms |
| External wall time | 2.696106 s | 2.697846 s | +0.357 ms |

Arm medians, paired differences, and paired ratios are different statistics.
SA is nested inside SAL; do not add it again. The SMEM substage counters are
not an exhaustive decomposition of total SMEM, and nested counters should
not be summed to reconstruct wall time.

SA speedup is the median of the six original/full pairs: **3.448x**, range
**3.393–3.838x**. Chaining with lookup subtracted has a paired median reduction
of 0.347 ms, with five of six pairs lower. Extension has three positive and
three negative differences, so no stable improvement or regression is
established. Worker SAM time is modestly higher in all six pairs; that result
also remains an unresolved observation rather than a no-regression claim.

SMEM is slower in every pair, including each of P1/P2/P3. It remains the main
blocking regression despite the SA saving. The paired wall-time ratio median
is **1.000152**, effectively unchanged in this experiment. The requested
combination of at least 3x SA lookup and no other regressions is **not met**.

## Experiments informing the selection

Earlier results describe intermediate candidates, not additional final-source
qualification. All original artifacts, including unsuccessful experiments,
are retained locally.

- Porting original SMEM kernel techniques reduced intermediate full-backend
  SMEM from 129.233 to 117.785 ms in one balanced three-arm window; original
  NuBWA was 92.136 ms. This established a stage improvement, not overall parity.
- Removing speculative second-step caches reduced SMEM by a paired median
  10.622 ms in four isolated pairs, with every pair improving. This was selected.
- SIMD-only same-tile rank was selected after combination testing. Applying
  the same idea to scalar P2 increased P2 time in all four isolated pairs
  (median +1.225 ms); the scalar experiment was removed.
- The direct-load queue without hash/dedup reduced SA medians from 3.256 to
  2.382 ms in four isolated pairs, all improving. Duplicate output semantics
  are unchanged. Final original-baseline results are the table above.
- Restricted prediction gates, pairing only across tiles, and compile-time
  backend specialization did not establish useful gains and were not retained.
- A pre-v2 combined candidate measured 3.730x SA speedup with SMEM +11.705 ms.
  The final v2 result, **3.448x and +12.072 ms**, supersedes those headline figures.

K14 was also timed on the same small synthetic reference using the preceding
combined candidate. In six pairs, original K10 versus candidate K14 gave SMEM
medians 91.315 versus 285.776 ms and a paired +194.149 ms; SA speedup was only
1.721x. Startup added about 3.872 s separately. The 4 GiB table is therefore
not a good choice for this measured small-reference configuration. Memory,
cache, and TLB pressure are plausible explanations, not isolated causes.
This does not establish the best K for a human reference. Final v2 K14 was
validated for correctness, not retimed for performance.

One earlier experimental timing window had an implausible internal duration
consistent with host sleep/clock differences. That entire window was rejected
and rerun with sleep inhibition and clock guards; it was not selectively
trimmed. A separate K14 harness attempt failed a witness-activation check
because of auxiliary path binding; no timing was accepted until the complete
window passed with the correct bindings. Neither issue changed production
identity checks or alignment decisions.

## Limits and remaining work

The ARM functional adaptations exercise the AVX-512 seeding route but do not
execute native AVX-512 instructions. SIMDe may lower the old and new vector and
scalar instruction patterns differently. These results cannot predict human
reference speedups, DRAM traffic, or behavior at 16/32 threads. Human-reference
construction, complete SAM equivalence, native throughput, and peak RSS remain
unmeasured. The design's RAM figures are payload/capacity estimates, not
observed peaks.

Further work must resolve the SMEM regression and investigate the small SAM
processing increase, then repeat native, end-to-end A/B with fixed inputs,
argv, ISA, threads, and batch boundaries. Index loading remains separate.
A rank layout closer to the original single-base kernel is a possible future
experiment, not an implemented optimization or a promised speedup. Code is
frozen for this publication; no performance qualification or merge is implied.

See [the design and memory estimates](UNCOMPRESSED_SUFFIX_ARRAY.md) for the
storage layout, dynamic-width calculation, offline construction, and usage.
