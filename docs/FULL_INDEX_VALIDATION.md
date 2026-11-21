# Full-index validation

This report covers the implementation of the packed full SA, two-base rank,
and configurable prefix table in **Uncompressed Suffix Array**. The comparison
baseline is NuBWA commit `fa985dbf6de39488be223b00eaa6e42dc0332219`.
The production checks establish bounded correctness results. A separate local simulation timing experiment is reported below; it is not a native x86 throughput or human-reference RAM benchmark.

## Completed checks

| Check | Environment | Result |
| --- | --- | --- |
| Full backend differential tests | ARM64 macOS, Apple Clang 21.0.0 | Passed |
| Full backend ASan + UBSan | Same host, production backend with test ABI adapter | Passed |
| Production SSE4.1 build | Linux x86-64 container under emulation, GCC 15.3.0 | Passed |
| AVX-512 seeding translation unit | GCC 15.3.0, production Native8 feature macros, syntax check | Passed |
| Complete SAM, original vs candidate legacy vs candidate full, K=8 | Production Linux SSE4.1 executables; 14 cases, two I/O/thread configurations | 56/56 comparisons passed |
| Complete SAM with repeat/witness sidecars, K=8 | ARM64 functional simulation of the AVX-512 seeding route; 14 cases, two configurations | 56/56 comparisons passed |
| Complete SAM and mandatory witness activity, K=1, K=10, and K=11 | Same functional simulation; normal-seeding SE/PE cases | 8/8 comparisons per K passed |
| Complete SAM, K=1 table with `mem -k1` | Same functional simulation; first-base stopping special case | 4/4 comparisons passed |
| A/B orchestration self-tests | Python; deliberate output mismatch and missing-marker rejection | 4/4 passed |
| Complete sidecar prepare/load/profile smoke | Production Linux SSE4.1, K=8 | 64 alignments; complete SAM equal |
| Launcher argument/environment/publication checks | Stub builders; no large allocation | 21/21 checks passed |

The backend differential suite uses 36 double-stranded reference fixtures,
including 65,535/65,537/65,539 rows around a rank-directory boundary. It compares
full SA coordinates, the legacy locate projection, every single-base and pair
rank, and both intermediate/final intervals of two-base extension in both
directions. It exhaustively checks K=1 through K=8 table entries, including
empty intervals. Packing tests cover widths 1 through 57 and tail padding.
Serialization checks include round trips, truncation, CRC failures, foreign
reference stamps, and structurally invalid payloads with recomputed CRCs.

The SAM fixture covers valid reads shorter than 250 bases, single/paired-end
input, ambiguous bases, repeats, reverse complements, substitutions, indels,
clipping, altered seeding/occurrence thresholds, non-default alignment scores,
a narrow band, and pairing/rescue switches. Both arms use identical arguments,
thread count, batch size, and I/O settings. No header or alignment field is
removed or normalized. The full arm must report that no legacy checkpoint or
sampled-SA payload is allocated; missing backend activation fails the runner.

## Architecture-gated seeding coverage

The ARM host cannot execute native AVX-512. A separate functional build used
SIMDe 0.8.2 for the AVX-512 seeding translation unit while retaining the
unchanged SSE DP/chaining algorithms in both original and candidate. Test-only
platform adapters supplied Darwin timestamp names, CPU/timer substitutes, and
consistent cross-witness capability gates in all consumers. The original and
candidate received the same adaptations; candidate-only atomic counters
observed new prefix and paired-extension activity without changing decisions.
These adapted binaries are validation artifacts, not production releases.

The K=8 suite recorded 5,610 P1 prefix initializations, 9,422 pass-3 prefix
initializations, 306,772 paired-extension calls, and 277,306 cached second-step
hits. Cross-witness recorded 2,904 witnesses, 2,004 probes, and 19,400 direct
SA-locate reuses. These nonzero counts show that the tested new and retained
fast paths ran; they are not performance measurements. K=1 and the shared K=10
configuration also passed SE/PE comparisons requiring verified binding and
nonzero witness/probe counts in every arm. K=11 exercised a configured prefix
longer than the internal K10 table, with 1,198 P1 prefix initializations and
1,288 pass-3 initializations. A separate K=1 table plus `mem -k1` run covered
the initial-single-base stopping special case. The functional simulation
passed 84 comparisons; combined with the 56 production Linux comparisons,
this gives 140 complete-SAM comparisons.

## Validation setup

The test runners and generated fixtures were retained locally and are not
included in this repository change. Original and candidate were built with
the same compiler, flags, and ISA within each comparison. The existing
`make check` command remains available for ordinary indexing/profile smoke
coverage. Full-backend results above came from the separate local tools.

A native follow-up should use AVX-512 executables to cover the full
seeding/witness route; SSE checks alone do not exercise those
architecture-gated paths. Use identical reference/input files, argv, thread
count, batch size, and runtime settings; compare every SAM byte without
header normalization. Require explicit full-index activation and actual
prefix, paired-extension, and witness activity when checking those routes.

The local Docker bind mount changed source ctime shortly after creating the
reference, despite unchanged bytes and CRCs. The strict binding correctly
rejected that run. The successful Linux run built the index, sidecars, and
results on the container's local filesystem, and copied results out only
after all comparisons completed. No production binding check was relaxed.

## Local simulation timing

The new backend did **not show an end-to-end speedup** in this experiment.
The median paired full/original wall-time ratio was **1.0174**, a 1.7% higher
point estimate for the full backend. The effect is small relative to the
observed run-to-run variation; it does not establish a stable native-hardware
regression or improvement.

Configuration: macOS ARM64; Apple Clang 21 with `-O3`; the same hybrid SIMDe
AVX-512 seeding and SSE DP adaptations in both arms; K=10; one mapping thread;
`-K 1000000`; a 5,131,072-base synthetic reference and 30,000 PE150 read pairs.
The data include repeat-derived pairs, exact reads, mismatches, short indels,
Ns, and clipping. Candidate-only diagnostic atomics and cross-witness tracing
were removed before timing. Both arms used the same launcher, command line,
reference, reads, and repeat/witness sidecars.

Each arm had one warmup, followed by six alternating AB/BA paired rounds.
External wall time includes startup, index loading/validation, table setup,
mapping, SAM output, and teardown. Index construction is excluded. All 14
complete SAM outputs, including headers and record order, were identical.

| Metric | Original NuBWA | Full backend |
| --- | ---: | ---: |
| External wall-time median | 2.6152 s | 2.6791 s |
| External wall-time range | 2.6063–2.7091 s | 2.6582–2.8264 s |
| Index-read median | 0.010 s | 0.030 s |
| Processing median | 2.590 s | 2.635 s |
| SMEM median | 0.090 s | 0.130 s |
| SAL including chaining median | 0.020 s | 0.020 s |
| Alignment-extension median | 2.395 s | 2.410 s |

Stage medians are calculated from logs rounded to 0.01 seconds. Stages can
be nested and must not be summed. The nested SA-lookup timer changed from a
0.01-second median to a displayed 0.00 seconds; that is below the display
resolution, not zero lookup cost. Extension remains the dominant work in
this fixture. Increased SMEM and index-loading time offset any visible locate
savings in the complete run.

| Pair | Run order | Original wall | Full wall | Full / original |
| --- | --- | ---: | ---: | ---: |
| 1 | Original, full | 2.6218 s | 2.6582 s | 1.0139 |
| 2 | Full, original | 2.6063 s | 2.8264 s | 1.0844 |
| 3 | Original, full | 2.6085 s | 2.7265 s | 1.0452 |
| 4 | Full, original | 2.7091 s | 2.6921 s | 0.9937 |
| 5 | Original, full | 2.6563 s | 2.6662 s | 1.0037 |
| 6 | Full, original | 2.6081 s | 2.6627 s | 1.0209 |

The ratio of the two arm medians is 1.0245; the median of the six paired
ratios is 1.0174. These are different summaries, not conflicting measurements.
The reference uses 24-bit SA coordinates and K10. Human-reference coordinates
would use 33 bits in the design example, with a much larger working set and
K14 table. The original vector-popcount route is simulated while the new rank
route is scalar code; SIMDe can bias their relative costs in either direction.
No native AVX-512 or human-reference performance conclusion follows from
these local timings. Benchmark scripts, fixtures, logs, and binary hashes
are retained locally and are excluded from this PR.

## Follow-up: SMEM cost versus SA-locate savings

A second run changed only the shared profiler's output precision to nine
decimal places in both local binaries. It added no inner-loop counters and
used the same fixture, indexes, runtime settings, and compiler options.
Four alternating paired rounds followed one warmup per arm; all ten complete
SAM outputs matched.

| Stage median | Original | Full backend | Difference of medians |
| --- | ---: | ---: | ---: |
| SMEM | 93.485 ms | 128.302 ms | +34.817 ms |
| P1 SMEM | 59.211 ms | 86.288 ms | +27.077 ms |
| P2 SMEM | 15.866 ms | 17.985 ms | +2.119 ms |
| P3 SMEM | 11.622 ms | 17.174 ms | +5.552 ms |
| SA lookup (`MEM_SA`) | 9.229 ms | 3.229 ms | −6.000 ms |
| SAL including chaining | 23.687 ms | 17.227 ms | −6.460 ms |

The median paired differences were −5.950 ms for MEM_SA, −6.218 ms for SAL,
and +35.787 ms for SMEM. The paired SMEM-plus-SAL difference was +29.693 ms.
MEM_SA is nested inside SAL and must not be added to it. It times
`get_sa_entries_prefetch`, including request enumeration, witness reuse,
row deduplication, internal request scratch, prefetching, locate, and duplicate
scatter. The outer coordinate-buffer allocation is outside that timer. SAL
also includes chain construction and materialization; it is not pure lookup.

SA location therefore improved by about 65%, or 2.9x, in this local experiment.
Its original nine milliseconds were only about 0.35% of the roughly 2.6-second
whole run; saving six milliseconds is about 0.23% of that total. A separate
untimed coordinate trace showed 805,417 coordinate requests in each arm, of
which 420,726 (52.2%) were already answered directly by witness reuse. Only
the remaining 384,691 pre-deduplication requests can need ordinary row
location, and deduplication reduces that work further. The trace does not
measure the number of unique locate calls or LF steps. Coordinate traces and
complete SAM outputs were identical across the two arms.

### Controlled local ablations

1. **Disable new paired extension/cache reuse.** Keep the new full SA, rank
   storage, K10 table, witness path, scratch allocation, and every state-machine
   event. Use single-base `extend` and disallow cached second-step matches.
   Four clean alternating paired rounds plus warmups produced identical SAM.
   SMEM medians fell from 127.863 to 115.842 ms; the median paired reduction was
   12.130 ms. P1 medians fell from 86.231 to 76.891 ms. This measures the combined
   paired-computation/cache/prefetch path, not a separate cost for each part.
   A preliminary run overlapping a diagnostic trace was discarded. External
   wall time did not demonstrate an improvement: the paired single/paired
   ratio was 1.0033, with variation in the much larger extension stage.
2. **Disable only the original P1 singleton shortcut.** Route that original
   case through its existing general rank fallback. Three paired rounds plus
   warmups produced identical SAM. Median paired increases were only 1.316 ms
   for P1 and 1.268 ms for total SMEM. Losing this shortcut is therefore not the
   main explanation for the original/full SMEM difference in this fixture.

The measured paired-path cost explains part of the SMEM increase. The
remaining difference has not been causally divided among the other changes,
and the independent ablation deltas should not be treated as an additive
cost model. Source inspection identifies further candidates:

- The full backend uses scalar bit-plane decoding and local-count reductions,
  plus a rank directory, instead of the old inlined SIMD/base-specialized rank.
- Object inspection confirms cross-translation-unit calls for full extension,
  prefetching, and table access. The original hot helpers are inlined.
- At K10, the new generic prefix encoder loops over bases, whereas the old
  specialized encoder validates and packs eight bases together plus a tail.
- `prefetch_rank` prefetches the beginning of a directory entry, but the always
  used `first` and `first_greater` arrays begin at offsets 256 and 288. The entry
  has no guaranteed 64-byte alignment. Better field placement/alignment or
  targeted prefetching is a concrete improvement candidate; its contribution
  was not measured here, and the directory is only about 50 KB in this fixture.

These observations support improving the new rank implementation before
claiming a pipeline speedup. They do not show that two-base rank is inherently
slower for a human-reference, native AVX-512 workload. All ablations and
precision/trace changes were local only; production code was not changed by
this investigation, and no test or benchmark files were added to the PR.

## Limits

- No human-reference SAM comparison or representative native AVX-512 timing
  has been run for this new backend.
- Default K=14 allocates a 4 GiB prefix table. Its full allocation/loading path
  and human-scale construction have not been exercised on this 16 GiB host.
- The 55 GB / 16-thread and 60 GB / 32-thread budgets remain capacity estimates,
  not measured peak RSS guarantees. Loading and construction peaks need
  separate measurement on the intended machine and reference.
- Existing benchmark speedups in this repository refer to the previous
  qualified Native8 binary, not this backend. No speedup is inferred from
  emulated execution or from fewer logical rank/locate operations.
- These tests provide bounded evidence of unchanged output. They do not prove
  equivalence for every possible reference, read set, and option combination.
