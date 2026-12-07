# Output and identity

NuBWA's output is meant to be identical to stock BWA-MEM2 2.3's. This page
says what "identical" means, how it was checked, and where the guarantee
stops.

## What is compared

| Output | Comparison |
| --- | --- |
| SAM (`nubwa mem`) | every byte, after removing the `@PG` header line |
| Sorted BAM (`nubwa run`) | the decoded BAM records in file order, including tag encoding and the order of records with equal coordinates, and the header after removing `@PG` |
| BAI (`nubwa run`) | byte for byte against `samtools index` run on the same NuBWA BAM |
| Unsorted BAM (`mem --bam`) | the decoded records, as for SAM |

The `@PG` line records the program name, version and command line, so it
always differs. BAM file bytes can also differ: NuBWA may use another
compression level and other BGZF block boundaries, which change the file bytes
and the BAI's virtual offsets but not the records. That is why the BAI is
compared with `samtools index` on NuBWA's own BAM.

For the comparison to apply, both programs must get the same reference, reads,
instruction set, scoring options, thread count and batch size. As in BWA-MEM2,
the default batch size depends on `-t`, and insert-size statistics are
estimated per batch. Set the same `-K` on both sides, or the same `-t` when
`-K` is not given.

## How it was checked

* **Stock goldens and suites.** The release verification suite runs
  `make check`, the BAM and pipeline failure tests, every launcher default and
  every opt-out, strict SAM comparison on three GRCh38 read sets at 1 to 36
  threads, a 150 bp slice with forced fallbacks (the SAM-stage realignment and
  block reruns with the exact-read table), exact-read-table and chain-head
  checks (100 coverage cases), and a 16,000,000-pair digest at 16 threads. It
  passes on the release code.
* **Whole genomes.** A full 30x HG002 sample (415,086,209 pairs) was compared
  at 16 and 32 threads: all 835,260,581 sorted records matched stock in order,
  and the BAI matched `samtools index`. Every BAM of the multi-node benchmark
  (74 samples at 80 threads with an earlier build, and the 32-thread samples of
  the release code) had the same records in the same order as stock's. See the
  [benchmark report](08_Benchmark.md).
* **A stock oracle must be confirmed.** One early 30x comparison reported a
  difference that came from the stock run itself: a second stock run matched
  NuBWA byte for byte. Large comparisons therefore confirm the stock result by
  a second stock run or a per-read check.
* **Difference corpus.** The BWA-MEM3 project's 4,624 difference cases were
  replayed against stock and NuBWA. NuBWA equals stock in every case where
  stock exits normally, except three cases where stock's own output depends on
  the memory allocator (below). In another 92 corpus runs stock itself aborts
  or times out.
* **Each instruction set.** The SSE4.1, SSE4.2, AVX, AVX2 and AVX-512BW
  executables, and the dispatcher, were each compared with stock on small
  fixtures, with and without the launcher.

[Comparing with stock](06_Comparing_with_stock.md) shows how to run the same
comparison on your data.

## The reference build: stock with two fixes

Stock BWA-MEM2 reads two kinds of uninitialized memory in banded extension:

1. The 16-bit kernel's boundary cell `F[ncol]` is never initialized.
2. The padding lanes of the last SIMD group keep descriptors left by earlier
   calls.

Both can, in principle, make stock's own output depend on what was in memory
before. NuBWA zeroes `F[ncol]` and gives padding lanes canonical descriptors
(start score 0, the last live task's sequence offsets). The comparisons use
stock with these two deterministic fixes. That build reproduces every stock
golden output.

## Known stock defect: allocator-dependent output

In `mem_chain2aln_across_reads_V2`, when the per-block seed-order buffer grows
while a read is being processed, stock keeps writing that read's entries
through the pointer it held before `realloc`, into freed memory, and later
reads uninitialized entries from the new buffer. NuBWA writes through the new
pointer, which is what stock does whenever `realloc` grows the buffer in place.

Reaching this state needs more than 4,000 seeds per read on average in a
512-read block, which only very small blocks of long, highly repetitive reads
do. Three corpus cases reach it; under jemalloc, stock aborts on two of them.
Identity comparisons exclude inputs that reach this state.

## Limits of the guarantee

1. **Successful runs on defined input.** The guarantee covers runs that succeed
   and for which stock has defined behavior. For input or data errors, NuBWA
   must match stock's exit status and error message; partial output before the
   error is unspecified beyond ending at a batch boundary.
2. **Relaxed options.** Stock options that limit work on difficult reads
   (`-y`, `-c`, `-r`, `-m`) are outside the guarantee.
3. **Scoring.** Some optimizations are certified for BWA-MEM2's default scoring
   only (extension regrouping, the chain-head schedule, the narrower CIGAR
   band). With other scoring options NuBWA uses stock's code path for them.
4. **The seed memo.** A read equal to an earlier read with many second-pass
   intervals reuses that read's seeds and chains. Its interaction with stock's
   rule for one-SMEM blocks is covered by the corpus, block-layout and fuzz
   cases and every real-data run, but is not formally proven.
   `BWAOPT_SEED_MEMO=0` turns it off.
5. **Sidecar immutability.** The FM core sidecar and the shortcut that skips
   re-reading `INDEX.0123` trust the identity (device, inode, size and times)
   of the index files. An in-place edit that keeps all of these is not
   detected. See [Index and sidecars](04_Index_and_sidecars.md#fm-core-sidecar).
6. **Floating point.** Keep the Makefile's compiler flags. `-march=native`,
   `-ffast-math` or fused multiply-add contraction change mapping qualities and
   insert-size estimates in stock and NuBWA alike.
7. **SRA input.** `--sra` reads the two nonempty biological reads of each spot
   in spot order, as `fasterq-dump --split-3` writes them to its two paired
   files. Compare it with stock run on those files. Singleton reads are dropped
   and reported.

The [performance documentation](07_Performance.md#identity-guarantee-and-its-limits)
explains, item by item, why each optimization keeps the output.
