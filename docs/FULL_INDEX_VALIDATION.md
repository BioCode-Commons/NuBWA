# Full-index validation

This report covers the implementation of the packed full SA, two-base rank,
and configurable prefix table in **Uncompressed Suffix Array**. The comparison
baseline is NuBWA commit `fa985dbf6de39488be223b00eaa6e42dc0332219`.
These are correctness results, not a throughput or human-reference RAM benchmark.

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
