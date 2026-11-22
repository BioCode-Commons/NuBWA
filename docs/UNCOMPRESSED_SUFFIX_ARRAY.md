# Uncompressed Suffix Array

Status: implemented as an opt-in Native8 backend. The full index, two-base rank layout, configurable prefix table, and internal K10 table are stored in one versioned sidecar. The current SMEM driver uses single-step rank calls; speculative second-step caches were removed after local A/B testing. Small-reference correctness validation is recorded in [the validation report](FULL_INDEX_VALIDATION.md); human-reference throughput and peak RSS have not been measured for this backend.

The backend replaces sampled suffix-array location with a full, bit-packed suffix array, replaces the current single-base rank backend with two-base rank, and adds a user-configurable K-mer interval table. K defaults to 14 for human-scale references; users can select a smaller value, such as 10, for smaller genomes. It targets CPU mapping of short reads shorter than 250 bases while preserving the original SAM bytes and record order.

Here, **uncompressed** means **unsampled**: every suffix-array row has a stored coordinate. Coordinates are still packed to the width required by the indexed reference. For the human-reference example below, each coordinate uses 33 bits rather than 64 bits.

The mapping-process memory budgets are **55 GB with 16 threads** and **60 GB with 32 threads**. All GB figures below are decimal (`10^9` bytes); GiB is used only where explicitly stated.

## Baseline and implementation status

The source baseline is NuBWA commit [`fa985dbf6de39488be223b00eaa6e42dc0332219`](https://github.com/BioCode-Commons/NuBWA/commit/fa985dbf6de39488be223b00eaa6e42dc0332219), using the Native8 runtime profile with valid text-SA, repeat-prefix, and cross-witness sidecars.

| Component | Baseline | Implemented state |
| --- | --- | --- |
| SA location | Text-coordinate stride-8 `TextSamples`; at most seven LF steps | Full SA with reference-dependent bit width |
| Rank | Production `CP_OCC` single-base backend | Independent `paired_fm::FullIndex` using the prototype's two-base rank layout |
| Prefix table | K10 by default; K11 supported | Independent configurable K-mer table; default K14 and retained internal K10 |
| Repeat-prefix, witness, row reuse | Already implemented | Preserve their existing semantics and useful fast paths |
| Reference representation | Expanded `.0123` plus `.pac` | Retain both |

The Native8 build includes the new backend. `BWAOPT_FULL_INDEX=/path/reference.full-index` selects it, and newly prepared `NUBWA_SIDECARS` bundles select it automatically. Standard indexes and older text-SA bundles remain supported for migration and A/B comparison. The new loader reads only the small legacy header and sentinel; it does not allocate legacy `CP_OCC`, sampled SA, or `TextSamples`. The conversion builder and compatibility path retain the old format reader. Existing performance results in the repository do not measure this backend.

This remains a BWT/rank-based search architecture. Full SA replaces the **locate** operation; it does not eliminate the rank operations used to discover SMEM intervals. Chaining, alignment-extension DP, and `SeqPair` layout are outside this change.

## 1. Full, bit-packed suffix array

Let `G` be the length of the indexed forward reference and `N` the number of suffix-array rows, including the sentinel. For the existing forward-plus-reverse-complement text, `N = 2G + 1`.

Store the true coordinate `SA[row]` for every row, with:

```text
b = max(1, bit_width(N - 1))
payload_bytes = ceil(N * b / 8)
```

The bit width is chosen automatically once per reference, not separately for each element. **33 bits is an example for the stated human reference, not a hard-coded storage width.** The index header records the width, row count, format version, and reference binding. Offset arithmetic and returned coordinates remain wide integers; packing does not narrow the mapper's reference-coordinate interfaces.

For `G ~= 3.1e9` and `N ~= 6.2e9`, `b = 33` and the payload is **25.575 GB**. A full `uint64_t` array would instead occupy 49.6 GB. There is no requirement to reserve a sign bit in the packed coordinate: true coordinates are in `[0, N - 1]`, and exceptional metadata is stored separately.

The accessor extracts one coordinate from the packed byte stream. A wide unaligned read can cover a 33-bit value, but its implementation must handle byte order, aliasing, and the final element correctly. Readable tail padding permits a branch-free hot accessor; format and size checks belong in index construction/loading. A wide load can cross a cache-line boundary, so one logical lookup is not necessarily one cache-line fetch or one DRAM read.

### Replacement and compatibility

- Replace the current sampled-coordinate payload, sample-membership information, and sample-rank directory. Do not keep a second full copy of `TextSamples` solely to satisfy existing capability checks.
- Preserve sentinel metadata and the distinction between a true coordinate and the legacy locate result. In the current text-SA path, the latter applies `p < legacy_cutoff ? 0 : p`.
- Preserve which SA rows are selected from repetitive intervals, their output slots, and ordering. Full SA must not change `max_occ` sampling.
- Adapt witness and repeat-prefix lookup interfaces so they can use the full-SA backend. Existing checks tied to a `TextSamples` object or stride 8 must not silently disable those fast paths.
- Keep requests already answered by witness reuse off the SA path. The full backend now uses a fixed 32-request prefetch queue and direct packed loads, without the legacy per-read hash/deduplication or full-batch request/scatter arrays. Duplicate occurrences retain their original slots and values; the legacy locate backend keeps its existing deduplication.

### Expected access reduction

For each remaining locate request, direct SA access eliminates the zero-to-seven-step LF walk and the sampled-SA metadata queries. The new cost is a packed-coordinate read. This is a reduction in dependent lookup work, not a claim that every locate saves seven DRAM reads: some baseline requests already need zero LF steps or are answered from caches/witnesses.

## 2. Two-base rank

Use the existing prototype's layout as the starting point:

| Structure | Contents | Granularity |
| --- | --- | --- |
| 64-byte aligned tile | Sixteen `uint16_t` local pair counts and four `uint64_t` bit planes | 64 BWT rows |
| 64-byte aligned, 320-byte rank directory | Global pair counts, pair-greater counts, first-base counts, and first-base-greater counts | 65,536 BWT rows |

The four bit planes encode the two predecessor bases. Local counters are relative to the directory's superblock; their bounded range is what permits 16-bit storage. The directory provides the wide cumulative counts. Sentinel-related exceptional positions remain explicit.

Ignoring the small final-block rounding and metadata:

```text
tile_bytes      = N / 64 * 64 = N
directory_bytes = N / 65536 * 320
rank_bytes      = N + 320N / 65536
```

At `N ~= 6.2e9`, tiles use **6.200 GB** and the directory uses **0.030273 GB**, totaling **6.230273 GB**. Current `CP_OCC` uses about **6.200 GB**, so the replacement adds only about **30.3 MB**. This is the two-base prototype, not the separate compact-rank proposal.

### Search behavior

`extend_two` returns both the first and second interval. The SMEM driver must consume the first result exactly as it would consume a single-base extension: record width changes, apply thresholds, update the frontier, and honor stopping and output rules. Only then may it consume the second result. Query ambiguity, the end of a query, or a phase transition may require a single-base operation.

The new backend must therefore also provide single-base rank/extension. That fallback uses the new tiles; it must not require a resident copy of the old `CP_OCC`. The rank storage must also be separated from the prototype's inherited sampled-SA storage when combined with full SA.

The full backend carries over the original SMEM kernel optimizations: P1/P3 use AVX-512 lane-wise rank population counts with the existing VPOPCNTDQ selection and AVX-512BW fallback; P2 uses base-specialized scalar single steps. P1 retains the matching-singleton shortcut. Rank, extension, prefetch, and table accessors are inlined, and rank prefetch targets the directory's final cache line containing `first` and `first_greater`. The SIMD path shares endpoint work within one tile. The scalar same-tile experiment was rejected because P2 regressed.

The selected driver computes one rank result per existing SMEM event and no longer maintains speculative two-step caches. The two-base storage and `extend_two` API remain available, but are not used to speculate in the selected SMEM driver. This choice improved local simulation time; it is not a native AVX-512 qualification. [The validation report](FULL_INDEX_VALIDATION.md) records the remaining SMEM regression.

### Expected access reduction

Two ordinary extensions first access the initial interval's endpoints and then access the next interval's endpoints, whose addresses depend on the first result. Two-base rank computes both results from the initial endpoints, removing one round of that address dependency.

Two steps can therefore replace up to four endpoint-tile references with two endpoint-tile references **plus directory accesses**. The directory may require multiple cache lines. Original endpoints may also share a line or hit cache. Neither a 50% reduction in DRAM traffic nor a 2x speedup is assumed.

## 3. Configurable K-mer interval table

Index the table by a two-bit encoding of a canonical K-base query word. Initially reuse the existing 16-byte `Pass3Entry` format, which packs a 40-bit forward start, a 40-bit opposite start, and a 48-bit interval width:

```text
entry = (forward_start k, opposite_start l, width s)
entries(K) = 4^K
bytes(K) = 16 * 4^K
entries(14) = 268,435,456
bytes(14) = 4,294,967,296 = 4 GiB
```

At K=14, the table uses **4.294967 GB**. Sixteen-byte-aligned 16-byte entries keep each entry within one cache line. It stores exact interval states, including empty intervals; it does not cap repetitive counts or select different occurrences. K controls an acceleration structure, not the minimum seed length or the mapper's sensitivity.

### User parameter and genome-size guidance

Both `tools/nubwa-full-index` and `tools/nubwa prepare` accept `--seed-table-k K`, with default 14 and supported range 1 through 14. Mapping uses the K recorded in the sidecar. This parameter is independent of `mem -k`, which controls the minimum seed length.

Every K from 8 through 14 uses block query encoding, including the intermediate widths:

| K | Query bytes packed per block | Prefix-table payload |
| --- | --- | ---: |
| 8 | 8 | 1 MiB |
| 9 | 8 + 1 | 4 MiB |
| 10 | 8 + 2 | 16 MiB |
| 11 | 8 + 3 | 64 MiB |
| 12 | 8 + 4 | 256 MiB |
| 13 | 8 + 5 | 1 GiB |
| 14 | 8 + 6 | 4 GiB |

The encoder combines canonical-base validation with packing and reads exactly K bytes, including the partial tail. It preserves N-triggered fallback and the existing prefix eligibility/stopping rules. K1 through K7 also use a specialized partial block. This changes query encoding, not the table format or allocation size. The table lists one configurable table; the separate internal K10 table is retained when the configured K differs from 10.

The header records K, format version, byte order, section geometry, reference binding, and CRCs. The builder reports prefix-table capacity before allocation. The current tool rebuilds the combined sidecar when K changes; a future converter could reuse its full SA and rank sections. Allocation and format checks run at construction/loading, without per-coordinate bounds checks in the hot accessor. An invalid explicitly requested full sidecar is rejected, rather than silently falling back to the sampled index.

STAR similarly exposes `genomeSAindexNbases`, defaults it to 14, and recommends reducing it for small genomes according to `min(14, log2(GenomeLength)/2 - 1)` ([STAR parameter documentation](https://github.com/alexdobin/STAR/blob/master/source/parametersDefault#L59-L60)). For this design, a corresponding integer starting heuristic is:

```text
K_suggested = max(1, min(14, floor(log2(G) / 2 - 1)))
```

Use the forward-reference length G. This is a tuning heuristic, not a proof of the fastest K and not a blanket recommendation that every small genome should use 10. For example, about 5 million bases suggests K=10; about 1 million bases suggests K=8. Human-scale references suggest K=14. The explicit parameter lets users choose another supported K based on workload and memory measurements.

| K | Entries | 16-byte table (GB) | Binary size |
| --- | ---: | ---: | ---: |
| 8 | 65,536 | 0.001049 | 1 MiB |
| 10 | 1,048,576 | 0.016777 | 16 MiB |
| 11 | 4,194,304 | 0.067109 | 64 MiB |
| 12 | 16,777,216 | 0.268435 | 256 MiB |
| 13 | 67,108,864 | 1.073742 | 1 GiB |
| 14 | 268,435,456 | 4.294967 | 4 GiB |

Each increment of K multiplies table size by four, independently of genome size. This is why the human K14 setting should not be carried blindly to small genomes.

Retain the existing internal K10 table (**16 MiB / 0.016777 GB**). Current short-parent and cross-witness paths include K10-specific conditions. Simply replacing the existing global table width would disable or invalidate some of those paths. The configurable table needs independent capability routing, plus updated construction, verification, and dispatch support. When the selected K is 10, share the matching K10 payload rather than allocate a duplicate.

The size table above describes the selected table alone. With internal K10 retained, K=8 uses 1 MiB plus 16 MiB, or 17 MiB of total prefix-table payload; K=10 shares one 16 MiB table. Smaller K can reduce the selected lookup working set without reducing total resident prefix memory below the shared K10 configuration.

### Safe initial uses

- Pass-3 initialization when the configured minimum seed length is at least K and the query word is canonical. Preserve the existing empty-interval and `nextX` behavior.
- Selected first-position P1 paths where nonempty K-mer lookup and the existing stopping rules prove that skipping intermediate work preserves the emitted result.
- Other P1/P2 positions only after intermediate frontier states are reconstructed or an appropriate equal-width certificate proves the jump equivalent.

A unique K-mer alone does not prove that earlier interval-width changes can be discarded. Ambiguous query bases, fewer than K remaining query bases, and unsupported search states use the exact existing step-by-step behavior through the new rank backend. Correctness checks must cover the supported K settings, including values below and above the internal K10 width.

### Expected access reduction

Relative to a path already initialized by K10, K14 can avoid at most **four additional character-extension steps** per eligible initialization; for K greater than 10, that comparison is K minus 10. It does not newly remove fourteen steps everywhere. Smaller K trades a shorter jump for a smaller cache footprint. K10, K12, K13, and K14 are useful human-reference experimental controls, with smaller choices included for small references.

Savings overlap with two-base rank. The four characters following K10 require four ordinary rounds or two two-base rounds; an eligible K14 lookup skips that same work. These benefits must not be added as independent reductions.

## Retained auxiliary structures

| Structure | Human-reference estimate | Reason to retain |
| --- | ---: | --- |
| Expanded forward and reverse-complement `.0123` reference | 6.200 GB | Direct text comparison, witness verification, and extension sequence access |
| Forward `.pac` reference | 0.775 GB | Existing reference access and CIGAR-related paths |
| Compressed repeat-prefix annotation | 1.646875 GB | Existing exact repeat-handling shortcuts |
| K10 interval table | 0.016777 GB | Existing short-prefix and witness paths |
| Cross-witness spans, read-local row cache, prefetch queues | Thread workspace, not another genome copy | Reuse known coordinates/intervals and overlap independent requests |

Repeat-prefix stores capped repeat information derived from adjacent LCP values and is addressed by text position. Its payload is approximately `2N` bits plus one directory byte per 64 positions, or `0.265625N` bytes. It is already compressed and is not a conventional full SA-order LCP array.

## Memory budget

These estimates use `G = 3.1e9`, `N ~= 6.2e9`, and the human-reference default K=14; the single sentinel row, headers, and allocation rounding are omitted. Recalculate from the actual reference, including ALT/decoy sequences, and the selected K before building an index.

| Resident component | Current baseline (GB) | Proposed design (GB) |
| --- | ---: | ---: |
| SA location structures | 4.262500 | 25.575000 |
| BWT/rank structures | 6.200000 | 6.230273 |
| Additional K14 table | 0 | 4.294967 |
| Expanded reference | 6.200000 | 6.200000 |
| PAC reference | 0.775000 | 0.775000 |
| Repeat-prefix annotation | 1.646875 | 1.646875 |
| K10 table | 0.016777 | 0.016777 |
| **Fixed payload total** | **19.101152** | **44.738893** |

At K=14, the fixed payload increases by approximately **25.637741 GB**. For another K, replace the 4.294967 GB row by `16 * 4^K` bytes; when K=10, reuse the internal K10 table and omit the additional-table row entirely. These totals count each replacement once. Retaining the old `CP_OCC` alongside two-base rank would add another 6.2 GB and invalidate the budget below.

Using LP64, AVX-512, the baseline's 40-byte SMEM and 56-byte SeqPair layouts, and default batch sizing gives the following approximate known workspace capacities. The code's `READ_LEN=151` preallocation model estimates batch read counts; 151 is not a required input read length.

| Threads | Fixed payload (GB) | Known workspace capacity (GB) | Combined estimate (GB) | Process budget (GB) | Remaining allowance (GB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 16 | 44.739 | 4.968 | **49.707** | **55** | **5.293** |
| 32 | 44.739 | 9.937 | **54.676** | **60** | **5.324** |

The known per-thread capacity is derived from the allocation statements in `fastmap.cpp` and the two cached BSW objects in `bwamem.cpp`:

| Per-thread allocation group | Bytes |
| --- | ---: |
| SMEM, three int32 arrays, encoded reads, and limits | 81,952,896 |
| Three SeqPair arrays | 43,051,008 |
| Left/right reference and query copy buffers | 25,166,848 |
| Two BSW objects' DP/SoA buffers | 21,020,672 |
| **Per-thread subtotal** | **171,191,424** |

The shared initial chaining/region capacity also grows with the default batch size:

```text
T = thread count
R(T) = floor(10,000,000 * T / 151) + 10
chaining_bytes(T) = R(T) * (24 + 32 + 64 * 32) = 2104 * R(T)
known_workspace_bytes(T) = 171,191,424 * T + chaining_bytes(T)
```

These are capacity estimates, **not measured peak RSS**. They do not fully account for reads/SAM buffers, mate rescue, dynamically growing candidates/arenas, allocator overhead, or loading transients. Read length, repeat content, thread count, and batch settings affect the working set. Independent structure-layout experiments are not assumed as budget savings.

The mapping loader must avoid temporarily expanding the full SA into a `uint64_t[N]` array or holding both complete rank representations. Index construction needs a separate peak-memory and disk-scratch plan; the resident payload estimate is not a construction-memory bound. Measure startup/loading and steady-state peaks separately.

Do not silently reduce `-K` to meet a memory target: batch boundaries affect paired-end insert-size estimation and can change SAM. Compare configurations with identical thread and batch settings.

## Compatibility requirements

1. Preserve true coordinates, sentinel behavior, legacy locate projection, interval widths, and occurrence selection/order.
2. Preserve every observable first-step SMEM event when using two-base extension, including backward-frontier coalescing and output order.
3. Preserve K10, repeat-prefix, and witness fast paths when changing backends. A full-SA backend must not masquerade as a missing stride-8 capability.
4. Retain query-N and reference-boundary semantics. Valid input formats do not make biological ambiguity or algorithmic stopping conditions removable.
5. Validate index identity, format, and payload sizes when building/loading. Avoid adding redundant per-lookup bounds checks to the hot path; layout invariants and padding must make legal accesses safe.
6. Keep chaining, extension scoring, tie-breaking, ISA selection, floating-point settings, thread count, and batch boundaries unchanged within each A/B pair.

## Implementation and validation

The full backend is independent of `TextSamples`. Bulk locate preserves duplicate output slots, witness projection, and occurrence order, then performs prefetched packed loads through a bounded queue. It avoids hash/deduplication overhead for this direct-load backend; the legacy backend is unchanged. SMEM uses one exact rank result at each original state-machine event. The configurable table initializes eligible pass-3 and first-position pass-1 states, with the internal K10 table retained and shared when K=10.

```sh
make -j4 CC=gcc CXX=g++ BWAOPT_NATIVE8=1
make -j4 CC=gcc CXX=g++ sidecars
# A small genome; omit the option to select K=14 for a large reference.
./tools/nubwa prepare reference.fa reference-sidecars scratch 60000000000 8 --seed-table-k 10
NUBWA_SIDECARS=reference-sidecars ./tools/nubwa mem -t 16 reference.fa reads.fq > reads.sam

# Build only the new index, without the optional repeat/witness bundle.
./tools/nubwa-full-index reference.fa reference.full-index --seed-table-k 10
BWAOPT_FULL_INDEX=reference.full-index ./tools/nubwa mem -t 16 reference.fa reads.fq > reads.sam
```

New builds write **sidecar version 2** with a 1024-byte header. Index-only preprocessing runs in the offline builder: reference-dependent SA bit width, all packed coordinates, rank tiles/directories and terminal summary, the selected K-mer table, and the internal K10 table. The K10 table shares the selected payload when K=10; otherwise it adds 16 MiB on disk and replaces the same 16 MiB formerly built at startup. `tools/nubwa prepare` also builds the existing repeat-prefix annotation and witness binding in the same offline preparation step. The 64 fixed rank masks are compile-time constants.

Mapping loads these prepared structures and retains reference identity, geometry, CRC, and semantic verification. Large SA/seed validation can use at most eight workers, with bounded temporary state and a serial fallback. These checks protect loaded artifacts; they do not reconstruct acceleration tables. Reference annotation decoding, including the optional editable `.alt` input, retains the existing behavior. Read-dependent statistics, query profiles, and scoring-option-dependent data stay in the mapper.

The reader still accepts version 1 (808-byte header). A v1 K10 index already shares its saved K10 table. A v1 index with another K lacks that payload and retains its explicitly logged compatibility construction at startup. Re-run the offline builder or `prepare` to obtain a v2 bundle and remove that legacy construction. A malformed v2 internal table is rejected; the reader does not silently disable its fast paths.

The offline converter reads the legacy checkpoints and samples, writes packed coordinates directly during an LF traversal, and never creates a temporary `uint64_t[N]` SA or ISA. Its peak memory includes both the source index and the new sections; the mapping budgets above are not builder-memory limits.

Local validation executes the production backend directly, including ASan/UBSan, and compares original NuBWA, the candidate compatibility path, and the full backend using identical argv and complete SAM bytes. The local runner checks the full-backend marker, zero legacy checkpoint/sample allocation, primary-record completeness, and binary/fixture hashes. These test files are intentionally excluded from the repository change; [the validation report](FULL_INDEX_VALIDATION.md) records the results and their limits.

Validation should include direct differential checks of packed coordinates, rank at relevant boundaries, and both intermediate intervals from two-base extension. Exercise sentinel-adjacent states, tile/superblock transitions, empty and repetitive K-mer intervals, query ambiguity, and lengths around each selected K's fast-path boundary. Compare different K settings against the same output oracle on human and small references. These are implementation-validation cases, not new hot-path input checks.

Compare complete SAM output byte for byte, including `@PG` and record order, using the repository's [comparison workflow](../bench/README.md). Keep the original BWA-MEM2 compatibility oracle and also compare against the current NuBWA baseline. Hold inputs, reference, command line, compiler/ISA, CPU affinity, threads, and batch settings fixed within each pair.

Report:

- SMEM time by pass, SA locate time, and end-to-end wall time.
- Locate requests remaining after reuse, LF steps avoided, and K-mer-table eligibility/steps skipped, reporting the selected K.
- Two-base opportunities, first-step stops, and single-base fallbacks.
- Logical endpoint/cache-line references separately from actual cache misses and DRAM reads.
- Hardware-supported LLC-miss, DRAM read-byte, load-stall, and DTLB/page-walk counters, with the CPU and event definitions recorded.
- Peak RSS during loading and mapping at both 16 and 32 threads.

Use repeated alternating A/B runs; separate startup/index loading from mapping and distinguish warm from cold-cache conditions. Existing logical counters such as `bwd_distinct_lines` are not DRAM-miss measurements. Profiling instrumentation must be excluded from final timing comparisons or applied equally to both arms.

The design does not claim minimum possible RAM accesses, a 2x rank speedup, or a particular end-to-end improvement. Prefetching may hide latency without reducing traffic. Extension DP work is unchanged, so its share of total time limits the end-to-end benefit of faster indexing.

## Deferred alternatives

- Compact rank: not part of the selected design; two-base rank has nearly the current rank footprint and targets dependency reduction.
- Packed K14 entries smaller than 16 bytes: potentially save space, but introduce decoding or extra reverse-complement lookups and require separate semantic validation.
- Global ISA, explicit LF/Psi arrays, or full LCP/RMQ: substantial additional memory, with overlapping or unproven benefit for this workload.
- Pure-SA seeding or a single-strand SA: broader algorithm changes that would require reproducing the current double-strand interval ordering and occurrence sampling.
- Hot-bucket longer-prefix tables or local capped LCP: consider only if profiles show repeated work after the core design is integrated.

## Source map

- [`full_fm_index.h`](../src/full_fm_index.h), [`full_fm_index_inline.h`](../src/full_fm_index_inline.h), and [`full_fm_index.cpp`](../src/full_fm_index.cpp): packed full SA, inline scalar rank/extension, configurable prefix table, and sidecar validation.
- [`full_fm_simd.h`](../src/full_fm_simd.h): full-index SIMD rank and specialized K1 through K14 query encoding.
- [`tools/full_index.cpp`](../tools/full_index.cpp): offline legacy-index converter.
- [`full_sa_queue.h`](../src/full_sa_queue.h): bounded direct-locate prefetch queue.
- [`FMI_search.h`](../src/FMI_search.h): backend ownership, SMEM, and prefix-entry declarations.
- [`FMI_search.cpp`](../src/FMI_search.cpp): full/legacy loading, coordinate lookup, legacy projection, and row reuse.
- [`paired_fm_index.h`](../src/paired_fm_index.h) and [`paired_fm_index.cpp`](../src/paired_fm_index.cpp): `TextSamples`, two-base tiles/directories, and one-/two-step extension prototype.
- [`FMI_smem_batch.cpp`](../src/FMI_smem_batch.cpp): offline-prefix dispatch, single-step SMEM event processing, legacy SIMD rank, and witness gates.
- [`repeat_prefix.h`](../src/repeat_prefix.h) and [`cross_witness.h`](../src/cross_witness.h): retained repeat annotation and reuse structures.
- [`fastmap.cpp`](../src/fastmap.cpp) and [`bwamem.cpp`](../src/bwamem.cpp): batch/workspace allocation, reference lifetime, and cached alignment buffers.
- [`OPTIMIZATIONS.md`](OPTIMIZATIONS.md): current runtime profile, sidecars, and SAM compatibility contract.
