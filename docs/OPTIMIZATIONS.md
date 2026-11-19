# Optimized BWA-MEM2

This build of BWA-MEM2 produces the same SAM output as stock bwa-mem2 2.2.1
(upstream commit 97978f9) while running substantially faster on x86-64
servers. The index format is unchanged, so existing indexes work as they are.

The speedup comes from constant-factor work: hiding memory latency, removing
allocation and redundant computation, and making the I/O path parallel. No
algorithmic shortcut changes which alignments are reported.

Contents: [What changed](#what-changed-and-why) |
[Output guarantee](#output-guarantee) | [Validation](#validation-method) |
[Options](#options) | [Memory](#memory) | [Build](#build) |
[Performance](#performance) | [Known limits](#known-limits)

## What changed and why

### Interleaved SMEM search

Seeding (SMEM search) walks the FM-index one base at a time. Every step reads
two random 64-byte lines of the 6.2 GB `cp_occ` table, and the next step
depends on the result, so a single read spends most of its time waiting for
DRAM and for TLB walks. Stock processes one read at a time and issues its
prefetch immediately before the data is used, which hides almost none of that
latency.

The optimized build keeps a set of independent searches in flight per thread
(16 by default). Each search is a small state machine. After issuing the
prefetch for its next FM-index lines it yields, and the thread advances another
search while the memory request completes. The three seeding passes (SMEM,
re-seeding, last-like seeds) use the same mechanism. Each state machine
performs the stock arithmetic step by step, so the resulting seeds and their
order are the same.

The occurrence count used by backward extension has two implementations:

| ISA | Implementation |
|---|---|
| AVX-512 | Vectorized occurrence count |
| other (SSE, AVX, AVX2) | Scalar path with the same interleaving |

The SMEM sort that follows seeding is a counting sort by read id plus a
per-read sort, replacing the global `qsort` and per-read introsort. The sort
verifies that every pair of equal sort keys carries identical interval values.
If it ever finds a mismatch, it falls back to the stock sort for that block, so
output order is preserved.

### Pipelined input and output

Stock uses one thread for reading, parsing and writing. At high thread counts
that thread limits throughput. The optimized pipeline has:

- one parser thread per input file (decompression and FASTQ parsing for each
  mate in parallel),
- a batcher thread that applies the same batch-boundary rules as stock, so
  batch composition, read ids and per-batch insert-size estimation are
  unchanged,
- the unchanged compute step on the calling threads,
- one writer thread that copies SAM text into a large buffer, writes it in
  order, and frees the batch off the compute path.

At most three batches are live at once, plus a bounded read-ahead per input
file. Non-regular inputs (pipes, FIFOs, process substitution), `-1`, and
`BWA_IO_STOCK=1` use the original pipeline. If a pipeline thread cannot be
created, the run falls back to the original pipeline.

### Parallel index loading

The index arrays are loaded by several threads to reduce startup latency.

### Suffix-array lookup

Independent LF walks are interleaved so index and sampled-coordinate prefetches
can complete before use. One-hot BWT bits select the next symbol directly;
sampled rows and the sentinel retain the scalar lookup's exact semantics.

A thread-local row cache reuses coordinates for repeated rows within one call.
It has 4,096 slots and records at most 4,096 duplicate coordinate pairs. Hash
collisions and requests beyond that bound perform the normal walk. Each call
starts a new cache epoch, including calls using another index, and coordinate
order is preserved.

### Mate rescue and SAM stage

| Change | Effect |
|---|---|
| Reference fetched once per pair | Removes a second fetch of the same window; only clipping happens after |
| Reverse complement built once per pair | Removes repeated work |
| Allocation-free exact sorting | Region sorts use proxy keys and a comparison-for-comparison copy of stock's introsort, so ties land in the same order |
| Incremental duplicate removal | After a rescue inserts one region, only pairs involving the new region are compared; scans stop early; provably no-op passes are skipped |
| Fixed-point guard | The skip logic is applied only when it is provably equivalent to the full pass. It is disabled for configurations where that proof does not hold (for example a negative `-G`) |
| Faster 8-bit rescue kernel | Processes four DP rows per pass in a signed 8-bit domain. Lanes that could leave the exact range are recomputed by the original path, so results are identical |
| Faster batch packing | Query/target data is transposed into SIMD layout with in-register 64x64 byte transposes |
| Persistent kernel objects | Rescue buffers are reused across batches |

### Banded Smith-Waterman kernels

The seed-extension kernels (8-bit and 16-bit, SSE through AVX-512) are
restructured to do less work per cell while keeping exact H, E, F and band
state, so scores, end positions and band-retry decisions match stock. Kernel
objects and their structure-of-arrays buffers are owned per worker thread and
reused for the whole run.

### Chaining, filtering and contig lookup

- `mem_chain_flt` uses thread-local scratch and an exact introsort copy so
  chain ties retain stock order. Cached endpoints, weights and ALT flags
  reduce repeated work. Overlaps are checked against the stopping prefix and
  relevant unshadowed chains while preserving the stock loop's first-overlap,
  `kept` and `first` decisions. Parameters or intervals outside the fast path's
  representable range use the stock pairwise loop.
- The k-b tree used for chaining is reused per thread rather than created and
  destroyed per read.
- Contig lookup (`bns_intv2rid`) first checks the contig from the preceding
  lookup; the check is the exact bracket condition the binary search satisfies.

### Compute worker availability

Logical worker slots and the work-queue stride stay fixed when compute threads
cannot start. Available workers steal the remaining work; if no compute worker
starts, the caller completes the queue. Only successfully created threads are
joined. Reduced worker availability emits a warning and preserves chunk
boundaries and ordered output.

### Per-thread scratch reuse

Large per-batch buffers (suffix-array coordinates, sort scratch, SMEM state,
alignment objects) are kept per thread and reused across batches instead of
being allocated and freed for every 512-read block. This removes allocator
contention at high thread counts.

## Output guarantee

For a successful run, the SAM output is byte-identical to stock bwa-mem2 at the
same `-t` and `-K`: every line except the `@PG` header is the same, in the same
order.

Compare at matching `-t` and `-K`. Stock output itself depends on both: the
default batch size is proportional to the thread count, and the insert-size
distribution is estimated per batch. Use a fixed `-K` (for example
`-K 100000000`) to compare across thread counts.

### Exception 1: uninitialized read in stock

The 16-bit banded Smith-Waterman kernel in stock reads one DP cell, `F[ncol]`,
that it never initializes. Its value is whatever was previously on the heap.
The optimized build defines this cell as 0 on every ISA. This reproduces stock
output on all reference data: stock built with the same one-line
zero-initialization matches every compared output, and stock itself showed no
dependence on heap contents (checked with `MALLOC_PERTURB_`) on those inputs.

### Exception 2: undefined behavior in stock

Stock has out-of-bounds accesses and integer overflows in these cases:

- very long reads or mate-rescue windows beyond the int16 limits of the
  rescue kernel,
- read positions that overflow int16,
- buffer-capacity bugs in SMEM reallocation and query encoding.

Stock crashes or produces undefined output there; the optimized build
behaves safely. Where stock's behavior is defined, even if unusual, it is
reproduced exactly. For example, stock narrows rescue window lengths to int16,
and the optimized build applies the same narrowing.

### Error runs

If a run ends with an error (malformed FASTQ, truncated input, mismatched
mates), the exit status and error message are the same as stock. The content
written to stdout before the failure is unspecified, as in stock: stock's own
partial output depends on thread scheduling.

## Validation method

Identity is checked with strict byte comparison of the full SAM, ordered,
with only `@PG` lines removed.

- Read sets: HG002 NovaSeq 150 bp paired-end, subsets of 100k, 1M and 3.98M
  pairs, and an 11.5M-pair set focused on chromosome 20, all aligned to
  GRCh38.
- Configurations: default `-K` and fixed `-K`, with 1 to 32 threads.
- Differential kernel tests compare each optimized kernel (SMEM interleaving,
  sorts, 8-bit and 16-bit rescue, banded Smith-Waterman, contig lookup, chain
  filter) against verbatim stock code on random and boundary inputs, including
  non-default scoring parameters.
- Sanitizer builds (AddressSanitizer, LeakSanitizer) run the kernel tests and
  the long-read and long-rescue-window cases.
- Regression suites cover input handling: single-end, paired, interleaved
  input, comment passthrough, gzip, empty and unequal-length mate files,
  malformed records, and different `-K` and `-t`.

## Options

All options are environment variables and are optional.

| Variable | Default | Effect |
|---|---|---|
| `BWAOPT_THP=1` | off | Request transparent huge pages for the index arrays. May reduce TLB misses on hosts with THP enabled; the effect depends on the system |
| `BWA_IO_STOCK=1` | off | Use the original single-threaded I/O pipeline |
| `BWAOPT_BSW_REGROUP=1` | off | Faster seed extension; see below. Not guaranteed byte-identical |

### `BWAOPT_BSW_REGROUP=1`

This option groups extension tasks differently from stock and defers some
extensions until it is known that they are needed.

It is **not** guaranteed to give byte-identical output. The result of a banded
extension can depend on which other tasks share its SIMD group, and changing
the grouping can change a task's result in rare cases. Output was identical to
stock on every real data set tested, but synthetic inputs produced rare
differences (22 differing tasks in 1.89M).

It applies only when all of these hold:

- the CPU supports AVX-512,
- the scoring parameters are wrap-free (the kernel's 8-bit and 16-bit arithmetic cannot
  wrap with the chosen scoring options).

Otherwise the option is ignored and the stock schedule is used. Use it when
speed matters more than a strict identity guarantee.

### Diagnostic builds

Developers can enable diagnostics at compile time, for example
`-DBWAOPT_EXPERIMENTAL`, `-DBWAOPT_MEASURE`, `-DP5_COUNTERS=1`,
`-DSMEM_STATS` and `-DBSW_STATS`. They add environment switches for SMEM
implementation and width, SMEM and chain dumps, allocation-failure injection,
and BSW dumps and simulation. They are for testing only:

- Never benchmark or deploy a diagnostic binary.
- The Makefile does not track compiler options, so build each configuration
  in a separate source and object tree, or run `make clean` before and after
  changing flags.
- `-DDEBUG` does not change the SMEM layout or select the scalar oracle; those
  use `BWAOPT_SCALAR_ORACLE` and `BWAOPT_SMEM_DEBUG_LAYOUT`.

## Memory

| Item | Size |
|---|---|
| Resident index (GRCh38), unchanged format | about 17 GB (`cp_occ` 6.2, suffix array 3.9, `.0123` 6.2, packed reference 0.8) |
| Typical peak RSS, 8 to 32 threads, default `-K` | about 19-26 GB |

Per-batch memory scales with threads x `-K`. Scratch buffers are retained per
thread at their high-water size until the run ends. SMEM scratch above 4 MiB is
trimmed after each call. The pipeline holds up to three live batches plus
bounded read-ahead (at most about 320 MiB per input file); a single record
larger than the read-ahead bound is still admitted into an empty queue.
`BWAOPT_THP=1` does not change the index format or results; resident memory changes only by alignment padding (a few MB).

Alignment sequence byte buffers begin with capacity for 64 seed slots per
read in each block; pair metadata has its own capacity. Reference and query
storage grow as needed, with each left/right buffer pair growing together.
Growth preserves existing bytes, 64-byte alignment and 256 bytes of padding,
checks signed 32-bit sequence extents and allocation sizes, and reports failure
before publishing replacement pointers. Initial reservation and peak resident
memory are distinct; large inputs or batch sizes can require additional address
space as these buffers grow.

There is no fixed upper bound on RSS; with very long reads or very large `-K`
it grows accordingly.

## Build

Requirements: gcc/g++ with C++17. gcc 15 is the tested compiler. The bundled
safestringlib is compiled with `-std=gnu17 -fpermissive`.

```sh
git clone --recursive <repository>
cd bwa-mem2
make arch=avx512 CC=gcc-15 CXX=g++-15     # single ISA
make multi CC=gcc-15 CXX=g++-15           # SSE4.1, SSE4.2, AVX, AVX2 and AVX-512BW,
                                          # with runtime dispatch
```

Do not change floating-point or architecture-specific code generation flags
(for example `-ffp-contract=off`, `-march=znver4`, `-ffast-math`). MAPQ
estimation and insert-size estimation depend on the compiler's default
fused-multiply-add contraction, and output matches stock only when that is
unchanged.

## Performance

Measured on an AMD EPYC 9634 (Zen 4) host with GRCh38 (no-ALT analysis
set) and 3,975,198 HG002 NovaSeq 2x151 bp read pairs, default `-K`,
gzip FASTQ input, and SAM written to a file. Wall times are medians
of three optimized-build runs at each thread count. Peak RSS is the
maximum observed across those three runs.

The stock comparison uses two stock runs and three optimized-build
runs at 16 threads on the same CPU set. Stock was measured only at
16 threads in this measurement set; other rows report optimized-build
throughput and memory. All compared SAM outputs were byte-identical
after excluding only `@PG`. Every run used the same 50 ms child-process
monitor; external wall time includes monitoring, hashing and startup,
while aligner stage timers cover only the aligner.

| CPUs (`-t`) | stock wall (s) | optimized wall (s) | speedup | peak RSS (GB) |
|---|---:|---:|---:|---:|
| 8 physical cores (8) | — | 147.28 | — | 19.4 |
| 16 physical cores (16) | 165.10 | 77.55 | 2.13x | 21.7 |
| 18 physical cores (18) | — | 69.85 | — | 22.2 |
| 18 cores + 14 SMT threads (32) | — | 57.83 | — | 26.3 |

The table speedup is the ratio of the raw stock and optimized wall medians
(2.13x at 16 threads). The median of the two matched stock/optimized
run ratios is 2.12x; these are distinct summary statistics.

## Known limits

- **The exact-output constraint bounds the speedup.** The gains come from
  constant factors. Remaining time is concentrated in the hard minority of
  reads (repeats, broken pairs, mate rescue), where the work itself is required
  to reproduce stock output.
- **Index memory is not reduced.** The index is about 17 GB resident, and the
  format is unchanged.
- **`BWAOPT_BSW_REGROUP=1` is not exact in principle** (see above).
- **Relaxed stock options can change alignments.** Options such as `-y`,
  `-c`, `-r` and `-m` limit work on difficult reads. They can change read
  placements and variant calls, and are outside the default-output guarantee.
  Use them only when per-read identity with stock is not required.
