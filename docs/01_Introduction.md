# A guide to NuBWA

NuBWA aligns short DNA reads to a reference genome. It is a faster version of
[BWA-MEM2](https://github.com/bwa-mem2/bwa-mem2) 2.3 and writes the same
output: the same SAM bytes except the `@PG` header line, and, when it sorts,
the same BAM records in the same order. It reads existing BWA-MEM2 indexes.

NuBWA is distributed as source (see [Installation](02_Installation.md)). To use
it you need to (1) build the program, (2) have a reference FASTA with a
BWA-MEM2 index, or build one with `nubwa index`, and (3) have paired or single
reads as FASTQ (plain or gzip) or, for `nubwa run`, a local SRA archive.

NuBWA has two main commands (see [Usage](03_Usage.md)):

* `nubwa mem` takes the same options as `bwa-mem2 mem` and writes SAM, or
  unsorted BAM with `--bam`.
* `nubwa run` aligns paired reads from two FASTQ files or an SRA archive and
  writes a coordinate-sorted BAM and its BAI index in one process. It replaces
  the usual `bwa-mem2 mem | samtools sort` and `samtools index` steps.

The standard BWA-MEM2 index is enough. Optional files built once per reference
(the "sidecars": a full suffix-array image, an exact-read table and others)
make alignment faster on large genomes. They never change the output. See
[Index and sidecars](04_Index_and_sidecars.md).

Every optimization keeps the output identical to stock BWA-MEM2. The
[identity guarantee](05_Output_and_identity.md) says exactly what is compared
and where its limits are. [Comparing with stock](06_Comparing_with_stock.md)
shows how to check it on your own data.

The following sections will help you to get started.

* [Installation](02_Installation.md)
* [Usage](03_Usage.md)
* [Index and sidecars](04_Index_and_sidecars.md)
* [Output and identity](05_Output_and_identity.md)
* [Comparing with stock](06_Comparing_with_stock.md)
* [Performance and identity](07_Performance.md)
* [Benchmark report](08_Benchmark.md)
* [Changes from BWA-MEM2 2.3](CHANGELOG.md)
