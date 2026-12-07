# Changes

## NuBWA 1.0.0

First public release. NuBWA 1.0.0 is based on BWA-MEM2 2.3: the upstream
source at commit 97978f9, one commit after the upstream `v2.3` tag. (Upstream
v2.3 did not update its version string, so stock `bwa-mem2 version` still
prints 2.2.1.) For the same inputs and
settings it writes the same SAM bytes as BWA-MEM2 2.3 except the `@PG` line,
and its sorted BAM has the same records in the same order as BWA-MEM2 followed
by `samtools sort`. See [Output and identity](05_Output_and_identity.md).

### Compared with BWA-MEM2 2.3

Faster alignment, with the same output:

* Interleaved FM-index seeding, cheaper rank queries, a counting sort of seeds
  and reuse of seeds across passes and across identical reads.
* Faster suffix-array lookup: a working prefetch, interleaved walks, optional
  stride-8 samples and an optional packed full suffix-array image.
* Cheaper chaining and chain filtering.
* New AVX-512BW banded-extension kernels, lane compaction and a chain-head
  extension schedule, both guarded by a lane-independence certificate.
* An optional exact-read table that skips seeding and extension for reads that
  match the reference exactly and uniquely.
* Faster mate rescue and pairing, an insert-size likelihood cache, and
  shortcuts for exact full-length CIGARs.
* A pipelined reader and writer, libdeflate gzip decoding, a persistent worker
  pool that overlaps batches, parallel index loading and huge-page index
  memory.

New output paths:

* `mem --bam` writes unsorted BAM.
* `nubwa run` aligns paired FASTQ or a local SRA archive and writes a
  coordinate-sorted BAM and BAI in one process, with bounded sort memory and
  disk spill.
* Direct decoding of local SRA archives with ncbi-vdb.

New tools:

* The `tools/nubwa` launcher (`mem`, `run`, `index`, `prepare`, `warm`,
  `version`).
* Builders for the sidecars, the full suffix-array image and the exact-read
  table. The sidecars stay usable after the index is copied and on every node
  of a shared file system. See [Index and sidecars](04_Index_and_sidecars.md).
* `bench/compare.py` and `bench/cmp_strict.sh` to compare with stock. See
  [Comparing with stock](06_Comparing_with_stock.md).
* `example/` with a small reference, reads and stock's output.

Fixes that keep stock's output well defined:

* The 16-bit banded-extension boundary cell, which stock leaves
  uninitialized, is zeroed, and the padding lanes of the last SIMD group get
  canonical descriptors.
* The per-block seed-order buffer is written through the pointer `realloc`
  returns.
* Thread-creation and allocation failures are reported, and errors end the
  output at a batch boundary.

Build:

* `make` builds the SSE4.1, SSE4.2, AVX, AVX2 and AVX-512BW executables and the
  dispatcher, as before. `make arch=...` accepts only those five names;
  `native` and raw compiler flags are refused, because fused multiply-add
  contraction would change the output.
* Optional features `WITH_JEMALLOC`, `WITH_LIBDEFLATE`, `WITH_BAM`,
  `WITH_SORT` and `WITH_SRA`, each `auto`, `1` or `0`; `make deps` reports what
  was found.
* x86-64 only; the build stops on other targets. C++17 is required; built and
  tested with GCC 8 to 15 and Clang on Ubuntu, Debian and Rocky Linux (see
  [Installation](02_Installation.md#tested-environments)). Support for the
  Intel compiler was removed.
* Version strings: `bwa-mem2 version` prints `1.0.0`, `@PG` has `VN:1.0.0`, and
  `tools/nubwa version` prints `NuBWA 1.0.0 (based on BWA-MEM2 2.3)`.

[Installation](02_Installation.md) · [Performance](07_Performance.md) ·
[Benchmark report](08_Benchmark.md) ·
[BWA-MEM2 releases](https://github.com/bwa-mem2/bwa-mem2/releases)
