# Performance and identity

NuBWA speeds up every stage of BWA-MEM2, from reading the input to writing a
sorted BAM and its index, without changing the output. This page lists every
optimization in NuBWA 1.0.0, in the order a read pair meets them: input
decoding, index loading, seeding, suffix-array lookup, chaining, banded
extension, the exact-read table, mate rescue and pairing, CIGAR and MD, SAM and
BAM output, sorting, and the worker pool. For each it says what it does, why the
output stays the same, whether it is on by default and how to turn it off, and
what was measured.

## How to read the measurements

* **Host.** AMD EPYC 9634 (Zen 4), GRCh38 without ALT contigs, HG002 NovaSeq
  PCR-free 2x151 bp read pairs, one thread per physical core unless stated.
* **Workloads.**

  | Name | Reads |
  | --- | --- |
  | M | 1,000,000 pairs |
  | L | 3,975,198 pairs |
  | XL | 16,000,000 pairs |
  | chr1+2 | a subset of 68.5 million reads named for chromosomes 1 and 2 |
  | 30x | the full sample, 415,086,209 pairs |

  For M and L the batch size is `-K 100000000` unless "default batch size"
  is stated.
* **Each number was measured when the item was added**, against the build of
  that time. The gains are **not additive**: later items were measured on top
  of earlier ones, and some items were measured only together with others.
  Early timings are single runs or medians of 2 or 3 runs on a shared host with
  about ±10% run-to-run noise.
* **"Per thread"** times come from BWA-MEM2's built-in stage timers, which
  report each stage's time per worker thread. **Process time** is user plus
  system CPU time of the whole process.
* **"Not separately measured"** means no measurement of that item alone was
  recorded. No estimate is given in its place.
* **Defaults.** "On" means on in every build and run unless the item names a
  build option, a sidecar or an instruction set. Setting the named variable to
  `0` turns that one item off. The output is identical either way; the
  switches are for diagnosis, not tuning.

## 1. Input decoding

**Pipelined FASTQ reader and writer.** One parser thread per input file, a
batcher and one writer thread replace stock's read-then-align loop.
*Exact:* the batcher uses stock's batch rules, so batch boundaries are the
same, and the writer emits records in input order; malformed input is batched
as stock batches it. *Default:* on for regular files; pipes and standard input
use stock's pipeline. `BWA_IO_STOCK=1` restores stock's I/O.
*Measured:* L, 16 threads: wall 165.87 s against a stock median of 169.69 s;
32 threads: 108.05 s against 107.97 s. Wall time did not change because
alignment dominated then. With a test build that skipped the alignment work,
the pipeline sustained about 7.6 times stock's throughput at 32 threads
(process time 12.34 s against 93.78 s), so I/O no longer limits the faster
aligner.

**gzip and BGZF decoding with libdeflate.** Compressed FASTQ is decoded with
libdeflate on a decode thread. BGZF inputs use bounded block read-ahead and
ordered decompression, with one helper thread per input at 32 to 63 workers
and two at 64 or more. *Exact:* the decoder in `ext/libdeflate-inflate` is a
modified copy of libdeflate's that accepts exactly the DEFLATE streams zlib
accepts; anything it rejects is read again by zlib, which reports the error.
`make check` compares it with zlib on 300,000 generated cases. *Default:* in
builds with `WITH_LIBDEFLATE` (the default when libdeflate is found); streams
and other inputs use zlib. Build with `WITH_LIBDEFLATE=0` for zlib throughout.
*Measured:* not separately measured.

**FASTQ record parsing.** Lines are found with `memchr`, records are built
straight from the read buffer, and validation is streamlined. *Exact:* the
same records; `make check` compares the record scanner with stock's
`kseq_read` on generated FASTQ streams. *Default:* on. *Measured:* not separately
measured.

**Packed FASTQ records** (AVX-512BW). Reads stay in packed form between parsing
and alignment. *Exact:* a storage change only. *Default:* on;
`BWAOPT_PACKED_FASTQ=0`. *Measured:* not separately measured.

**Direct SRA decoding.** `nubwa run --sra` decodes a local `.sra` file with
ordered parallel ncbi-vdb cursors straight into the aligner, without FASTQ
files. The number of cursors follows `-t`. *Exact:* reads keep spot order and
the two nonempty biological reads of each spot, as in the two paired files of
`fasterq-dump --split-3`; singletons are reported and dropped. *Default:* in
builds with `WITH_SRA`. *Measured:* ERR4277893 (31,459,115 pairs), 16
threads, SRA to sorted BAM and BAI: 299.35 s, against 1,289.93 s for stock
`fasterq-dump`, BWA-MEM2, `samtools sort` and `samtools index`. This compares
whole pipelines with every NuBWA optimization of that build, which ran without
huge pages and without the full suffix-array image; SRA decoding alone was not
separately measured. The same sample took 192.4 s at 32 threads (no
stock run at 32 threads was recorded).

## 2. Index loading and memory

**Parallel index loading.** Index arrays are read by several threads, and their
pages are touched in parallel before the checked reads fill them. *Exact:*
the same bytes are loaded. *Default:* on. *Measured:* L, 16 threads: index load
11.08 s (stock median) to 3.09 s, wall 169.69 s to 140.78 s (−17.04%, single
run). A controlled comparison of 3 runs: load 11.87 s to 1.82 s, wall 141.13 s
to 130.48 s.

**Transparent huge pages for the index.** Index arrays that are copied into
memory are allocated 2 MiB-aligned and advised for huge pages before their
first touch. Huge-page faults during loading are limited by a time budget per
GiB; chunks loaded after the budget is spent use small pages, and a background
thread promotes them with `MADV_COLLAPSE` while alignment runs. The executable
chooses the structures: the FM checkpoints and the text-SA sidecar, or, with
the full suffix-array image, the checkpoints, the reference and the pass-3
seed table. *Exact:* the bytes are the same; only the page size differs.
*Default:* on when the kernel's transparent huge pages are `always` or
`madvise`; `BWAOPT_THP=0` turns it off. *Measured:* L, 16 threads, single runs:
huge pages without the fault budget took 202.82 s (+19.52% against the stock
median) with 259.5 s of system time; with the budget, 150.86 s (−11.10%). Huge
pages for the FM checkpoints cut seeding by about 12% on top of interleaving
(55.3 k against 62.8 k cycles per read; M, 8 threads).

**Prepared index files.** `nubwa prepare` builds a stride-8 suffix-array
sample file (text-SA), a repeat-prefix annotation of capped repeat lengths,
and a cross-witness file that binds the verified reference text to its FM
index. The executable also builds a pass-3 seed start table at startup, maps
the expanded reference (`.0123`) read-only instead of copying it, uses a bound
packed reference for extension and repeat checks, and verifies the text-SA
samples in parallel with their checksums. *Exact:* each file holds data that
stock computes itself; each is bound to the index files by identity, or else
by size and CRC-32, and is not used if the binding fails (see
[Index and sidecars](04_Index_and_sidecars.md#binding-to-the-index-files)). *Default:* the three files are
used when `NUBWA_SIDECARS` names a prepared directory. The rest is on:
`BWAOPT_PASS3_TABLE=0`, `BWAOPT_REF0123_MMAP=0`, `BWAOPT_PAC_ALN_CAPACITY=0`
and `BWAOPT_TEXT_SA_PARALLEL_VERIFY=0` turn the parts off. *Measured:* not
separately measured.

**FM core sidecar and shared index files.** The FM core sidecar stores the FM
checkpoints and the packed reference at 2 MiB-aligned offsets, so they are
mapped from the shared page cache instead of copied (6.5 GiB per process for
GRCh38). The full suffix-array image, the exact-read table, the repeat-prefix
annotation and the text-SA file are mapped the same way. Each mapping is
advised for huge pages before the first touch, and `nubwa warm` moves cached
parts of these files to 2 MiB pages. On hosts with several NUMA nodes, the
threads that first touch the index interleave its pages over the nodes.
*Exact:* the same bytes; the sidecar is checked against the index files (see
[Index and sidecars](04_Index_and_sidecars.md#fm-core-sidecar)). *Default:*
the FM core sidecar is used if present (`NUBWA_FM_CORE=0`); the shared
mappings are on; NUMA interleaving is on (`BWAOPT_INDEX_INTERLEAVE=0`).
*Measured:* chr1+2, 32 threads, release candidate against the earlier internal
build: private memory per sample 31.5 GiB to 8.3 GiB, shared index pages
30.7 GiB to 37.2 GiB, end-to-end memory for one sample 62.1 GiB to 45.4 GiB.
For N samples on one host, the memory needed went from 30.7 + 31.5·N to
37.2 + 8.3·N GiB. That comparison also includes the sort and merge changes and
the sharded table store (below). Before the shared mapping was built, a test
of the huge-page-mapped image on XL at 32 threads (one clean run against three
default runs) showed suffix-array lookup 4.52–4.57 s to 4.32 s per thread
(−5%), seeding pass 1 3.95 s to 3.75 s (−5%) and the whole aligner 68.1 s to
67.4 s (−1.0%), with extension and the SAM stage unchanged. Building the FM
core sidecar takes about 5 s for GRCh38 from the page cache. NUMA
interleaving has not been measured on a two-socket host.

**Allocator settings.** jemalloc is linked when found (`WITH_JEMALLOC`).
Pipeline threads keep freed pages for 60 s before returning them to the kernel,
address retention is bounded at high thread counts, and under a finite soft
address-space limit the launcher chooses jemalloc settings that fit it.
*Exact:* memory placement only. *Default:* on; `BWAOPT_ARENA_DECAY_MS` sets
the time and `off` keeps the allocator default. *Measured:* not separately
measured. About 8 million of the 15 million minor page faults of an XL run
were reallocation faults, which the 60 s decay targets.

**Fewer page faults from per-batch arrays.** Region, chain and seed arrays that
one worker allocates and another frees bypass the allocator's thread cache;
per-read region entries are built in per-thread scratch and only the survivors
are kept; region arrays shrink after extension; batch entry arrays are
recycled; mate-rescue arrays and the extension sort histogram use per-thread
scratch. *Exact:* memory placement only. *Default:* on;
`BWAOPT_REGION_ARENA=0` turns off the thread-cache bypass. *Measured:* minor
page faults of the extension tasks 1.80 million to 0.75 million (XL, 16
threads) for the bypass, and about 1 million fewer faults per XL run for the
recycled arrays. The effect on wall time was not separately measured.

**Bounded scratch buffers.** Seeding scratch is bounded per thread and sequence
and seed buffers grow from modest initial sizes. *Exact:* capacity only.
*Default:* on. *Measured:* not separately measured.

**Index release overlapped with the last batch.** The index is released while
the last batch is being finished. *Exact:* teardown order only. *Default:* on;
`BWAOPT_TEARDOWN_OVERLAP=0`. *Measured:* not separately measured.

## 3. Seeding

**Interleaved SMEM search.** Each worker runs 16 independent FM-index searches
at once as small state machines. Each search prefetches the next checkpoint it
needs and yields to the next search instead of waiting for memory. This hides
memory latency in all three seeding passes. *Exact:* each search does the same
arithmetic as stock's and the seeds are emitted in stock's order. *Default:*
on in every executable (the occurrence count is scalar below AVX-512BW).
*Measured:* M, three interleaved runs, median: at 16 threads seeding compute
13.86 s to 3.74 s (3.71x), process time 39.63 s to 29.78 s (1.33x), wall
54.18 s to 44.07 s; at 8 threads seeding 27.02 s to 7.67 s (3.52x). Seeding
fell from about 35% to about 13% of process time.

**Vectorized occurrence counting** (AVX-512BW). The interleaved kernels count
base occurrences in a checkpoint with AVX-512 instructions, and with
`VPOPCNTDQ` when the CPU has it (checked at run time). *Exact:* the same
counts. *Default:* on; `BWAOPT_FM_VPOPCNTDQ=0` turns off the `VPOPCNTDQ`
variant. *Measured:* about 9% of seeding time (62.8 k against 69.0 k cycles per
read).

**Counting sort of seeds.** SMEMs are sorted by a counting sort on the read
index plus a small per-read sort. *Exact:* if two equal keys ever differ in
content, the block falls back to stock's sort; a test of 3,000 random arrays
and 596 planted tie mismatches fell back correctly. *Default:* on.
*Measured:* L, 16 threads, 7 interleaved pairs: sort time 0.84 s to 0.25 s per
worker.

**Fewer rank queries.** The first pass contracts its controller and initial
frontier, the first batch hands its BWT prefix forward, backward reseeding
uses base-specific ranks, a matching singleton forward extension needs one
rank, a short-parent table keeps recent parents, and pass 2 recovers intervals
from the longest qualifying pivot. *Exact:* these change how intervals are
computed, not which intervals result. *Default:* on (the contraction steps
need AVX-512BW); `BWAOPT_PASS1_CONTRACTION=0`,
`BWAOPT_PASS1_INITIAL_FRONTIER=0`, `BWAOPT_FIRST_BWT=0`,
`BWAOPT_SHORT_PARENT=0`, `BWAOPT_PASS2_PIVOT=0`. *Measured:* not separately
measured.

**Seed reuse across passes.** Verified singleton prefixes are reused in pass
1, seed occurrences are reused across passes through the cross-witness file
(AVX-512BW), and repeat reseeding uses the repeat-prefix annotation.
*Exact:* the reused values are those the later pass would compute, checked
against the bound reference text. *Default:* with prepared sidecars;
`BWAOPT_CROSS_WITNESS_PARTIAL=0`. *Measured:* not separately measured.

**Seed memo.** A read equal to an earlier read whose second seeding pass
produced at least 100 intervals reuses that read's recorded seeds and chains,
within a fixed memory bound. The `[SEED-MEMO]` line on stderr reports the
reuse. *Exact:* the seeds and chains depend only on the read's sequence; its
interaction with stock's one-SMEM-block rule is tested but not formally proven
(see the [limits](#identity-guarantee-and-its-limits)). *Default:* on;
`BWAOPT_SEED_MEMO=0`. *Measured:* not separately measured.

## 4. Suffix-array lookup

**Working prefetch of sampled suffix-array rows.** Stock's prefetch condition
`pos & SA_COMPX_MASK == 0` is always false because of operator precedence, so
it never prefetches. NuBWA prefetches as intended. *Exact:* a prefetch has no
effect on results. *Default:* on. *Measured:* not separately measured.

**Interleaved suffix-array walks.** Independent LF walks from adjacent reads
are interleaved, index and sample rows are prefetched, the BWT symbol is
selected without branches, and a 4,096-entry cache per call reuses repeated
row coordinates. *Exact:* the same walk for every row. *Default:* on.
*Measured:* L, 16 threads, default batch size, 5 alternating pairs against the
previous build: suffix-array lookup time −17.53% (median), wall 81.63 s to
80.45 s (−1.40%).

**Stride-8 text suffix-array samples.** With the text-SA sidecar, a coordinate
is reached in at most 7 walk steps, with the rank computed inline. *Exact:*
the samples are bound to the index and verified at load. *Default:* with
prepared sidecars; `BWAOPT_TEXT_SA_INLINE_RANK=0` turns off the inline rank.
*Measured:* not separately measured.

**Full suffix-array image.** With the image, a coordinate is read directly
with no walk. *Exact:* the image is built from the index and bound to it; an
image that does not bind is not used. *Default:* if present and memory allows;
`NUBWA_FULL_SA=0`. *Measured:* XL, 32 threads: the image together with huge
pages for the FM checkpoints and the text-SA file took 59.8 s (mean), against
67.5 s for the default configuration of that time. Without the image, runs
needed about 25 GiB less memory and were about 3% slower.

## 5. Chaining

**Chaining bookkeeping.** A last-hit cache speeds up contig lookup, the chain
tree is reused per thread, and the chain filter uses proxy sort keys without
allocating. *Exact:* the proxy keys give the same permutation as stock's sort.
*Default:* on. *Measured:* L, 16 threads: the non-lookup part of that stage
4.79 s to 4.49 s per thread (about −6%); about 1% of process time.

**Fewer chain-filter comparisons.** Repeated overlap comparisons in the chain
filter use compact per-thread arrays, with guarded arithmetic. *Exact:* the
same comparisons, in a cheaper form. *Default:* on. *Measured:* L, 16 threads,
3 interleaved pairs: the filter's time 4.93–5.08 s to 2.33–2.36 s per thread,
process time 76.27 s to 74.28 s (wall ratio 0.975–0.986).

**Compact chain structures** (AVX-512BW executable). A compact chain tree, a
coordinate directory, routing of seeds through their contig, and a scan that
purges retained regions. *Exact:* each yields stock's chains; the compact tree
falls back to stock's tree when its bound is exceeded. *Default:* on;
`BWAOPT_COMPACT_CHAIN=0`, `BWAOPT_CHAIN_DIRECTORY=0`,
`BWAOPT_CONTIG_ROUTING=0`, `BWAOPT_RETAINED_PURGE=0`. *Measured:* not
separately measured.

## 6. Banded extension

**AVX-512 extension kernels** (AVX-512BW). New 16-bit and 8-bit banded
Smith-Waterman kernels with fewer operations per cell, per-thread kernel
objects and structure-of-arrays buffers. *Exact:* each cell gets the same
value; the boundary cell and padding lanes are initialized (see the
[limits](#identity-guarantee-and-its-limits)). *Default:* on; lower
instruction sets use stock's kernels. *Measured:* kernel time 0.709 of stock's
on GRCh38 tasks (0.705 for the 16-bit kernel, 0.752 for the 8-bit one). L, 16
threads, 3 interleaved runs: extension 28.49 s to 21.24 s per thread (−25%),
process time 90.67 s to 83.28 s (−8.2%), wall 95.6 s to 88.3 s.

**Kernel geometry** (AVX-512BW). Row-endpoint reduction, fused fresh
extensions, paired byte and word group geometry, band trimming fused into
prefix loads, retirement of finished groups, single-half columns at 256-bit
width, a reference window staged once per chain and a per-worker table of
maximal gap lengths. *Exact:* the same cell values in fewer instructions.
*Default:* on; `BWAOPT_BSW_GEOMETRY=0`, `BWAOPT_BSW_ROW_ENDPOINTS=0`,
`BWAOPT_BSW_FRESH_FUSION=0`, `BWAOPT_BSW8_GEOMETRY=0`. *Measured:* not
separately measured.

**Lane compaction** (AVX-512BW). When lanes of a SIMD group finish early
(ungapped extensions, or extensions with up to two mismatches), the remaining
lanes are regrouped. *Exact:* stock's grouped kernels can give a lane a result
that depends on its group. A call is compacted only if every regrouped lane
passes the lane-independence certificate; otherwise the call keeps stock's
schedule. *Default:* on; `BWAOPT_BSW_COMPACT_UNGAPPED=0`,
`BWAOPT_BSW_COMPACT_TWO_MISMATCH=0`. *Measured:* not separately measured.

**Chain-head schedule** (AVX-512BW). Every seed of single-seed and
mixed-diagonal chains and the first seed of each one-diagonal chain are
extended first. Each remaining seed of such a chain is then extended unless it
lies inside the first seed's finished alignment, where stock purges it
whenever stock keeps the first seed. Tasks are ordered by query length / 4
and then reference length, so that the lanes of a group have similar bands. *Exact:* if the purge loop is
about to keep a seed that was not extended, the block is restored and extended
again with stock's schedule; regrouped calls pass the lane certificate; the
schedule keeps stock's for non-default scoring and for bands outside 1–16383.
It works with the exact-read table. *Default:* on; `BWAOPT_BSW_CHAIN_HEAD=0`.
*Measured:* XL, 16 threads: −4.3 s wall and −3.8% CPU time. XL, 32 threads:
−1.2 s wall, −2.0% to −2.4% CPU time, extension −1.9 s. The task order alone
cut kernel time on GRCh38 tasks by about 14%.

## 7. Exact-read table

A read that equals the reference exactly, maps uniquely with mapping quality
60 and has no other record needs no seeding beyond the first pass and no
extension, if its result is known. The exact-read table stores that result, one
byte per reference position and strand for one read length: stock's runner-up
score for that read, or 255 when the read does not qualify. See
[Index and sidecars](04_Index_and_sidecars.md#exact-read-table) to build one.

**Table lookup.** A pair whose two reads have usable entries stops seeding after
the first pass and gets one region per read without extension. *Exact:* an entry
exists only if stock's own single-end alignment of that read is its
full-length exact match with mapping quality 60 and no other record, and every
extension lane of the read passed the lane-independence certificate when the
table was built. The SAM stage keeps the table's regions only when stock's
pairing decisions on the real region lists are fixed by them; otherwise it
aligns the pair in the ordinary way. When skipped reads change how other
reads' extension lanes are grouped, every regrouped lane is checked again and
the block is aligned again with stock's schedule if one fails. A table that
does not match the index, the reference bases or the run's options is not
used. *Default:* if present for the first read's length and memory allows;
`NUBWA_EXACT_TABLE=0`. *Measured:* XL, 16 threads: −11.7 s wall; −8.8 s when
the full suffix-array image was also in use and warm.

**Sharded read store.** The table's read store is spread over 1,024
address-keyed locks instead of one mutex. *Exact:* locking only. *Default:* on.
*Measured:* at 80 threads the single mutex held 57% of CPU samples in the
kernel's lock slow path. On 12 whole-genome samples at 80 threads, a build with
this change and the lower sort-arena ceiling (section 11) against the earlier
build: total wall 15,003 s to 11,049 s (1.36x; 1.04–1.81x per sample), system
time per sample 14,271–50,266 s to 2,096–5,734 s.

**Fast table builder.** One long-lived aligner process per job generates the
reads from the FASTA itself and computes each byte in the SAM stage without
writing SAM. *Exact:* the table was byte-identical to one built the earlier
way. *Default:* `tools/exact_table/build_table.sh`. *Measured:* chr21 105.7 s
to 51.9 s; all of GRCh38 in about 1 h on 16 cores (about 15 min on 80) instead
of 7–12 h.

## 8. Mate rescue and pairing

**Mate rescue bookkeeping.** The reference window is fetched once per pair and
decoded 4 bases per byte, the mate's reverse complement is built once,
duplicate-removal passes that provably change nothing are skipped, only pairs
that can change are evaluated, end order is cached, region sorts are exact and
allocation-free, and buffers are reused. *Exact:* each skipped step is shown to
leave its input unchanged. *Default:* on. *Measured:* together with the next
item, on the build of that time, L, 16 threads, 3 interleaved runs: SAM stage
47.34 s to 28.40 s (1.67x), process time 1.146x, wall 1.131x faster. On a
chr21 test set, 59% of rescue duplicate-removal passes were no-ops.

**Faster 8-bit rescue kernel** (AVX-512BW). The 8-bit mate-rescue kernel
computes 4 dynamic-programming rows per pass in a signed 8-bit domain with an
exact fallback, uses mask-free columns, packs rows with 64x64 register
transposes and keeps the H row in place. *Exact:* a lane that could overflow
the 8-bit domain is recomputed exactly. *Default:* on. *Measured:* L, 16
threads: kernel time 1.53x faster, SAM stage 30.69 s to 23.74 s (1.29x),
process time −4.1% to −10.1% per pair, a release-binary pair 95.08 s to
91.78 s (−3.5%).

**Rescue scheduling** (AVX-512BW). Fixed points are scanned in reference-end
order, a gap-free kernel handles lanes without gaps, the packed reference is
decoded from its mapping (with AVX-512 VBMI when the CPU has it), tiles with no
vertical gap are skipped, reverse-band and orientation scans are gated,
reverse byte lanes are linked with an exact end-point band, substitution
profiles are kept per quarter, reads of one family share work, and survivors
are committed before insertion. *Exact:* each step skips work whose result is
known or recomputes it exactly. *Default:* on; `BWAOPT_RESCUE_INSERT=0`,
`BWAOPT_RESCUE_GAPFREE=0`, `BWAOPT_RESCUE_QUERY_FAMILY=0`,
`BWAOPT_RESCUE_REVERSE_BAND=0`, `BWAOPT_RESCUE_ORIENTATION_SCAN=0`,
`BWAOPT_PACKED_PAC_DECODE=0`. *Measured:* not separately measured.

**Pair selection.** The highest-scoring paired candidates are selected without
sorting the rest, and preordered runs are merged when primary alignments are
ranked. *Exact:* the same selection and order. *Default:* on;
`BWAOPT_PAIR_CANDIDATE_SELECT=0`. *Measured:* not separately measured.

**Insert-size likelihood table.** The insert-size likelihood term of pair
scoring is cached per orientation and distance in a per-thread table, cleared
whenever the insert-size estimate changes. *Exact:* the cached value is the
value stock computes. *Default:* on; `BWAOPT_PAIR_LIKELIHOOD_TABLE=0`.
*Measured:* together with the exact-CIGAR shortcut (section 9): 30x, 16
threads, 3,257 s to 3,239 s; XL, 32 threads, 52.23 s to 51.28 s.

**Insert-size statistics from a histogram.** Insert sizes are collected in a
bounded histogram, and collection is separate from the final estimate so blocks
can be collected in any order. *Exact:* the same statistics. *Default:* on;
`BWAOPT_PESTAT_HIST=0`. *Measured:* not separately measured.

## 9. CIGAR and MD

**Exact full-length alignments.** When a vector compare shows that every query
base equals the reference and none is N, the MD tag is the length, NM is 0
and the score is the length times the match score, so the score and MD loops
are skipped. *Exact:* this holds only if the four diagonal scores are equal,
which is checked. *Default:* on (scalar compare below AVX-512BW);
`BWAOPT_CIGAR_EXACT=0`. *Measured:* see the insert-size likelihood table
(section 8).

**Faster global alignment for the CIGAR.** An AVX-512BW traceback kernel on
anti-diagonals, and a narrower band than stock's, certified for default
scoring. *Exact:* the narrower band is proven to contain stock's alignment
under default scoring; other scoring uses stock's band. *Default:* on (the
anti-diagonal kernel needs AVX-512BW); `BWAOPT_CIGAR_BAND=0`,
`BWAOPT_CIGAR_ANTIDIAGONAL=0`. *Measured:* not separately measured.

## 10. SAM and BAM output

**Vectorized SAM fields** (AVX-512BW). The sequence and quality fields are
rendered with vector instructions. *Exact:* the same bytes. *Default:* on;
`BWAOPT_SAM_VECTOR_FIELDS=0`. *Measured:* not separately measured.

**Direct BAM encoding.** BAM records are encoded directly instead of formatting
and parsing SAM, and compressed as ordered BGZF with libdeflate. Write, flush
and close failures are reported. *Exact:* the decoded records equal the SAM
records. *Default:* `mem --bam` and `nubwa run`, in builds with `WITH_BAM`.
*Measured:* not separately measured.

## 11. Sorting, merging and BAI

**Integrated sorter and BAI.** `nubwa run` sorts the BAM records in the same
process while it aligns, merges with an indexed BGZF merge, and writes a BAI
that matches `samtools index` byte for byte. *Exact:* records with equal sort
keys keep their input order, and BAI bins are compacted and ordered as in
HTSlib. *Default:* `nubwa run` in builds with `WITH_SORT`; `--samtools-sort`
uses `samtools sort` instead. *Measured:* not separately measured against
`samtools sort` alone; it is part of the pipeline results below.

**Bounded sort arenas with disk spill.** Workers sort into arenas and write
balanced ranges in parallel. The arena budget comes from the measured memory
and cgroup headroom, with an automatic ceiling of 8 GiB. When an arena reaches
half its budget, background workers drain it into spill runs while alignment
fills a fresh arena; spill runs are written in parallel slices, and cached
slabs count against the budget. *Exact:* the order of records is the same
however they are split. *Default:* in `nubwa run`; `--arena-memory` sets the
budget. *Measured:* lowering the ceiling from 24 GiB to 8 GiB left run time
unchanged at 16 and 32 threads and lowered peak memory by about 13.6 GiB.
chr1+2, 32 threads, 8 GiB arena, two runs in each order, for the background
drain together with the ordered final writer below: wall 5:41 to 5:18–5:21,
system time 258–269 s to 90 s, the same records.

**Parallel final merge.** The final merge splits the sorted order into
coordinate ranges, 8 per merge worker, and uses every thread when many runs
spilled. Workers merge ranges in order into scratch files, and one writer
appends each finished range to the BAM with `copy_file_range` while later
ranges are still merging. Spill runs are also merged in parallel ranges, and
sorted runs are shorter at high thread counts. *Exact:* ranges are
concatenated in coordinate order. *Default:* on. *Measured:* 30x, 32 threads:
32 ranges at 25.8 busy cores instead of 15 ranges at about 14, merge 325 s to
175 s, whole pipeline 1,845 s to 1,693 s.

## 12. Worker pool and threading

**Persistent worker pool.** A pool of `-t` threads aligns each batch in blocks
of 512 reads as the batch is read, and overlaps the SAM stage of one batch
with seeding and extension of the next. Finished blocks go to the writer in
order. *Exact:* blocks are processed with the batch's own statistics and
written in input order. *Default:* on for regular FASTQ files and SRA input;
pipes use the ordinary pipeline. `BWAOPT_POOL=0` restores per-stage threads,
`BWAOPT_POOL_STREAM=0` waits for the whole batch before starting it, and
`BWAOPT_POOL_OVERLAP=0` keeps one batch in compute at a time. *Measured:* not
separately measured.

**Hand-on of seeded blocks.** A worker that finishes seeding a block aligns
that block itself when no other alignment task is ready, instead of waking an
idle worker. *Exact:* scheduling only. *Default:* on. *Measured:* at 32
threads, voluntary context switches 312–397 thousand to 93–101 thousand and
system time 25–27 to 18 CPU seconds per 2 million pairs. XL, 32 threads: the
build with this change and the page-fault changes of section 2 took 51.79 s
against 58.28 s, with system time 33 s against 144 s.

## SIMD kernels by instruction set

`make` builds one executable per instruction set, and the dispatcher runs the
widest one the CPU supports. Every executable gives the same output. Most of
NuBWA's kernels need AVX-512BW; the other executables use stock BWA-MEM2's
kernels for those steps.

| Step | AVX-512BW executable | SSE4.1, SSE4.2, AVX and AVX2 executables |
| --- | --- | --- |
| Interleaved SMEM search | vector occurrence count; `VPOPCNTDQ` when the CPU has it | the same interleaved search with a scalar count |
| First-pass contraction, cross-pass seed reuse | yes | stock's search |
| Suffix-array walks, text-SA and full-SA lookup | yes | yes |
| Chaining bookkeeping and chain filter | yes | yes |
| Compact chain tree and coordinate directory | yes | stock's tree |
| Banded extension kernels | NuBWA's 16-bit and 8-bit kernels with the geometry changes | stock's AVX2 or SSE kernels, with the initialized boundary cell and padding lanes |
| Lane compaction, chain-head schedule, lane certificate | yes | stock's schedule |
| Mate-rescue kernels | NuBWA's 8-bit and 16-bit kernels and rescue scheduling | stock's rescue path |
| Exact full-length CIGAR check | 64-byte vector compare | scalar compare |
| Global alignment for the CIGAR | anti-diagonal kernel and narrower band | narrower band |
| SAM sequence and quality fields | vector | stock's code |
| Packed FASTQ records | yes | stock's records |
| Packed reference decode in rescue | with AVX-512 VBMI when the CPU has it | |
| gzip and BGZF decoding | libdeflate (selects its own instructions at run time) | the same |

The exact-read table is read by every executable. It can only be built with the
AVX-512BW executable, because the builder needs the lane certificate. ARM is
not supported.

## Identity guarantee and its limits

For every input on which stock BWA-MEM2 2.3 has defined behavior, NuBWA
writes the same SAM bytes except `@PG`, and `nubwa run` writes the same BAM
records in the same order and a BAI equal to `samtools index` on its BAM. See
[Output and identity](05_Output_and_identity.md) for how this was checked. The
limits are:

1. **`@PG`.** The `@PG` header line records the program and command line and
   always differs.
2. **BAM file bytes.** Compression level and BGZF block boundaries may differ
   from another tool's, so BAM file bytes and the BAI's virtual offsets differ;
   the decoded records do not.
3. **Same settings.** Both programs need the same reference, reads,
   instruction set, scoring, threads and batch size (`-K`). Insert-size
   statistics are estimated per batch, and the default batch size depends on
   `-t`.
4. **Uninitialized memory in stock.** Stock leaves the 16-bit extension
   boundary cell `F[ncol]` uninitialized and reuses stale descriptors in the
   padding lanes of the last SIMD group. NuBWA zeroes the cell and gives
   padding lanes canonical descriptors. The comparisons use stock with these two
   fixes, which reproduces every stock golden output.
5. **Stock's `realloc` defect.** When a per-block seed-order buffer grows in
   the middle of a read, stock writes through the old pointer into freed memory;
   its output then depends on the allocator. NuBWA writes through the new
   pointer, as stock does when `realloc` grows in place. Only very small blocks
   of long, highly repetitive reads reach this state, and identity comparisons
   exclude them.
6. **Default scoring.** Lane compaction, the chain-head schedule, task
   regrouping and the narrower CIGAR band are certified for BWA-MEM2's default
   scoring. With other scoring options NuBWA uses stock's paths for them.
7. **Lane certificate.** Regrouped extension lanes are used only if they pass
   the lane-independence certificate at that call's band; otherwise the call or
   block is extended again with stock's schedule.
8. **Seed memo.** Reusing the seeds and chains of an identical earlier read is
   tested against stock's one-SMEM-block rule on the difference corpus,
   block-layout and fuzz cases and all real-data runs, but not formally proven.
   `BWAOPT_SEED_MEMO=0` turns it off.
9. **Index files are immutable.** The sidecars and the shortcut that skips
   re-reading `INDEX.0123` accept an index file without reading it when it has
   the identity (device, inode, size, modification and change times) recorded
   at build time or in the binding cache. An in-place edit that keeps all of
   them is not detected. A file with another identity is checked by size and
   CRC-32.
10. **Compiler flags.** Keep the Makefile's flags. `-march=native`,
    `-ffast-math` or fused multiply-add contraction change mapping qualities
    and insert-size estimates.
11. **Relaxed options.** Stock options that limit work on difficult reads
    (`-y`, `-c`, `-r`, `-m`) are outside the guarantee.
12. **Errors.** For input and data errors, NuBWA matches stock's exit status
    and message. Partial output before the error is unspecified beyond ending at
    a batch boundary.
13. **SRA input.** `--sra` gives the reads `fasterq-dump --split-3` writes to
    its two paired files, in spot order. Singleton reads are dropped and
    reported.

## Resource controls

**Threads.** `-t` sets the alignment workers. Helper threads for input
decoding, SRA cursors, arena drains and the final merge are additional and
share the same CPUs; their sizes are in [Usage](03_Usage.md#threads).
`nubwa run --thread-budget adaptive` lowers the alignment workers by the
helpers' measured CPU use.

**Sort memory.** `nubwa run` sizes its sort arena from the memory available
(at most 8 GiB) and spills to `--tmp` when it fills. `--arena-memory` sets the
budget and `--sort-memory` the spill buffer (1 GiB by default). The details
are in [Usage](03_Usage.md#memory). This is not a limit on the process's total
memory: the index, worker buffers and batches in flight are separate.

**Index memory.** The launcher uses the full suffix-array image and the
exact-read table only when its estimate of the run plus the file fits the
address-space limit, `MemAvailable` and the memory cgroup's headroom. Mapped
index files are shared by all NuBWA processes on a host and count once.
[Index and sidecars](04_Index_and_sidecars.md#low-memory-route) describes a
run without them.

**Huge pages.** `BWAOPT_THP` selects the copied index structures to back with
transparent huge pages: a comma-separated list of `cp` (FM checkpoints),
`tsa` (text-SA samples), `rp` (repeat-prefix annotation), `ref` (packed or
expanded reference) and `p3` (pass-3 seed table), or `index` for all, or `0`
for none. When it is unset, the executable chooses as described in section 2.
`BWAOPT_THP_BUDGET_MS` sets the fault budget in milliseconds per GiB per
loader (default 250; `0` loads small pages only); `BWAOPT_THP_COLLAPSE=0`
turns off the background promotion and `BWAOPT_THP_ORDER` sets its region
order; `BWAOPT_THP_LOAD_COLLAPSE=0` turns off the retry of a chunk whose
huge-page fault fell back; `BWAOPT_THP_LOADERS` sets the loader threads (1 to
64, default 16). `[THP]` lines on stderr report coverage per structure;
`BWAOPT_THP_SMAPS=1` adds a slower cross-check against `/proc/self/smaps`.
`BWAOPT_TEXT_SA_IO=stream` or `pread` reads the text-SA file instead of
mapping it, with `BWAOPT_TEXT_SA_IO_THREADS` (1 to 8) workers.

**Allocator.** With jemalloc and a finite soft address-space limit at or below
the launcher's footprint estimate, the launcher sets
`MALLOC_CONF=retain:false,narenas:16`. An explicit `MALLOC_CONF` takes
precedence, and a decay setting in it overrides `BWAOPT_ARENA_DECAY_MS`.

**Diagnostics.** `BWAOPT_THREAD_CPU=1` reports CPU time, phase times and minor
page faults per pipeline thread on stderr. `nubwa run --trace` reports stage
timings. Variables whose names end in `_TEST` or contain `_TEST_`, and
`BWAOPT_BSW_PATH_REPORT` and `BWAOPT_SEED_MEMO_VERIFY`, are hooks for the
scripts in `test/`; they force rare paths and report the path taken.

## Benchmarks

On a full 30x HG002 sample (415,086,209 pairs) at 32 threads, an earlier
internal build went from compressed FASTQ to a sorted, indexed BAM in
1,693 s, against 11,345 s for stock BWA-MEM2 with `samtools sort` and
`samtools index` on the same cores (6.70x), with all 835,260,581 records
identical in order. The code of NuBWA 1.0.0 was compared with that build on
smaller sets at 32 threads: 11% faster on a small set and 7.6% faster on
chr1+2, with 16.7 GiB less end-to-end memory for one sample. It was not
re-timed on the 30x sample. The 1.0.0 release adds cleanup, built-in
defaults and portability fixes to the timed code (see
[the benchmark builds](08_Benchmark.md#builds)); its output is identical and it
was not re-timed.

<!-- BEGIN GENERATED: headline -->
At 32 threads, on 95 whole-genome samples, the NuBWA 1.0.0 code was **5.21x faster than stock BWA-MEM2** by geometric mean (3.58-6.77x) and **1.81x faster than BWA-MEM3** (1.29-3.04x), from paired FASTQ.gz to a sorted, indexed BAM. All 105 NuBWA BAMs (10 samples were run twice) had the same records, in the same order, as stock's. Median peak memory was 78.4 GiB for stock, 69.8 GiB for BWA-MEM3 and 84.5 GiB for NuBWA, whose figure includes about 37 GiB of shared index pages. An earlier build was 4.22x faster than stock and 1.87x faster than BWA-MEM3 on 74 samples at 80 threads.
<!-- END GENERATED: headline -->

See the [benchmark report](08_Benchmark.md) for methods, per-sample results
and memory.
