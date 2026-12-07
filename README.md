# NuBWA 1.0.0

NuBWA aligns short DNA sequencing reads to a reference genome. It is a faster
version of [BWA-MEM2](https://github.com/bwa-mem2/bwa-mem2) 2.3 for Linux on
x86-64, and it reads existing BWA-MEM2 indexes. `nubwa mem` is a drop-in
replacement for `bwa-mem2 mem`. `nubwa run` goes from paired FASTQ files or a
local SRA archive to a coordinate-sorted BAM and its BAI index in one process.

For the same reference, reads and settings, NuBWA writes the same SAM bytes as
stock BWA-MEM2 2.3 except the `@PG` header line, and `nubwa run` writes the
same BAM records in the same order as stock BWA-MEM2 followed by
`samtools sort`, with a BAI equal to `samtools index` on the same BAM. Every
optimization keeps this, including the optional precomputed index files; the
exact limits are listed in [Output and identity](docs/05_Output_and_identity.md).

On a full 30x HG002 sample (415 million read pairs) and 32 cores of an AMD
EPYC 9634, an earlier internal build went from compressed FASTQ to a sorted,
indexed BAM in **1,693 s**, against **11,345 s** for stock BWA-MEM2 with
`samtools sort` and `samtools index` on the same cores (**6.70x**), with every
BAM record identical. [Benchmark results](BENCHMARK.md)

<!-- BEGIN GENERATED: headline -->
At 32 threads, on 95 whole-genome samples, the NuBWA 1.0.0 code was **5.21x faster than stock BWA-MEM2** by geometric mean (3.58-6.77x) and **1.81x faster than BWA-MEM3** (1.29-3.04x), from paired FASTQ.gz to a sorted, indexed BAM. All 105 NuBWA BAMs (10 samples were run twice) had the same records, in the same order, as stock's. Median peak memory was 78.4 GiB for stock, 69.8 GiB for BWA-MEM3 and 84.5 GiB for NuBWA, whose figure includes about 37 GiB of shared index pages. An earlier build was 4.22x faster than stock and 1.87x faster than BWA-MEM3 on 74 samples at 80 threads.
<!-- END GENERATED: headline -->

## Quick start

On Ubuntu, install the build packages (`apt install build-essential zlib1g-dev`,
plus `libjemalloc2 libdeflate-dev libhts-dev` for speed, BAM output and the
integrated sorter, and [ncbi-vdb](https://github.com/ncbi/ncbi-vdb) for SRA
input), then:

```bash
git clone https://github.com/BioCode-Commons/NuBWA.git && cd NuBWA
make -j4         # SSE4.1 to AVX-512BW executables and the bwa-mem2 dispatcher
make deps        # which optional libraries were found, and how to add the others
example/run.sh   # aligns the example data and compares with stock BWA-MEM2's output
```

Index a reference (an existing BWA-MEM2 index also works) and align:

```bash
tools/nubwa index reference.fa
tools/nubwa mem -t 16 reference.fa reads_R1.fq.gz reads_R2.fq.gz > alignments.sam
```

From paired FASTQ or a local SRA archive to a sorted, indexed BAM:

```bash
mkdir -p scratch
tools/nubwa run -t 32 --ref reference.fa --fq reads_R1.fq.gz reads_R2.fq.gz \
    --sort coordinate -o alignments.bam --tmp scratch

prefetch ERR4277893 --output-directory sra-cache    # SRA Toolkit
tools/nubwa run -t 32 --ref reference.fa --sra sra-cache/ERR4277893/ERR4277893.sra \
    --sort coordinate -o sample.bam --tmp scratch
```

Each writes the BAM and `.bam.bai`. This works with the standard index alone.
For the fastest runs on a human genome, follow the setup below once.

## Fastest setup for human whole genomes

The benchmark numbers above use this setup. Every step is optional and none
changes the output; together they give the fastest runs.

**What you need**

| | Recommended | Why |
| --- | --- | --- |
| CPU | x86-64 with AVX-512BW (for example AMD Zen 4 or newer, Intel Ice Lake server or newer) | most of NuBWA's kernels are AVX-512BW; other x86-64 CPUs run with fewer optimizations ([instruction sets](docs/02_Installation.md#instruction-sets)) |
| Memory | 128 GB for one 32-thread run | at 32 threads, measured peaks were 46-105 GiB including about 37 GiB of shared index files; with less memory the launcher leaves out the files that do not fit ([memory](docs/04_Index_and_sidecars.md#disk-and-memory)) |
| Disk | about 80 GB for the GRCh38 index and sidecars, plus 60 GB of temporary space for step 3 | sizes are listed in [Disk and memory](docs/04_Index_and_sidecars.md#disk-and-memory) |
| Kernel | transparent huge pages set to `madvise` or `always` (`cat /sys/kernel/mm/transparent_hugepage/enabled`) | the index is mapped in 2 MiB pages |

**1. Build with every feature.** Install the optional libraries, then build.
`make deps` should report every feature as found. For SRA input, also build
ncbi-vdb and install SRA Toolkit as shown in
[ncbi-vdb for SRA input](docs/02_Installation.md#ncbi-vdb-for-sra-input), and
add `NCBI_VDB_ROOT=...` to the `make` command.

```bash
sudo apt install build-essential zlib1g-dev libjemalloc2 libdeflate-dev libhts-dev samtools
make -j"$(nproc)" && make deps
make -j4 sidecars exact-table tools/nubwa-full-index
example/run.sh
```

**2. Index the reference** (skip if you already have a BWA-MEM2 index of it).

```bash
tools/nubwa index GRCh38.fa
```

**3. Build the sidecars once.** All files go into one directory.

```bash
mkdir -p GRCh38-sidecars-tmp
tools/nubwa prepare GRCh38.fa GRCh38-sidecars GRCh38-sidecars-tmp 60000000000 8
tools/nubwa-full-index GRCh38.fa GRCh38-sidecars/reference.full-sa --seed-table-k 14
chmod a-w GRCh38-sidecars/reference.full-sa
for len in 150 151; do   # one exact-read table per read length you align
  NUBWA_SIDECARS=GRCh38-sidecars tools/exact_table/build_table.sh -t "$(nproc)" \
      GRCh38.fa GRCh38.fa $len GRCh38-sidecars/reference.exact-$len table-work-$len
done
```

`prepare` writes the FM core, text suffix-array and repeat-prefix sidecars.
The full suffix-array image is 33.6 GiB, and an exact-read table takes about
1 hour on 16 cores (about 15 minutes on 80). The table builder needs an
AVX-512BW CPU. See [Index and sidecars](docs/04_Index_and_sidecars.md).

**4. Align.** Point `NUBWA_SIDECARS` at the directory. The index and the
sidecars can be copied or kept on shared storage: the first run after a copy,
or on another node, checks the index files' contents once
([binding](docs/04_Index_and_sidecars.md#binding-to-the-index-files)). After
the files were copied or first read with ordinary reads, `nubwa warm` loads
them in 2 MiB pages; it is quick when they are already cached. Then start from paired
FASTQ or straight from an SRA run; both write `sample.bam` and its BAI.

```bash
export NUBWA_SIDECARS=$PWD/GRCh38-sidecars
tools/nubwa warm GRCh38.fa
mkdir -p scratch

# From paired FASTQ
tools/nubwa run -t 32 --ref GRCh38.fa --fq sample_R1.fq.gz sample_R2.fq.gz \
    --sort coordinate -o sample.bam --tmp scratch

# From SRA: no FASTQ files are written; NuBWA decodes the archive itself
prefetch ERR4277893 --output-directory sra-cache
tools/nubwa run -t 32 --ref GRCh38.fa --sra sra-cache/ERR4277893/ERR4277893.sra \
    --sort coordinate -o ERR4277893.bam --tmp scratch
```

SRA input needs a build with ncbi-vdb and an unaligned `.sra` or `.sralite`
run (for aligned cSRA runs, extract FASTQ with `fasterq-dump --split-3`). On
ERR4277893 (31.5 million pairs, 16 threads), an earlier NuBWA build went
straight from SRA to a sorted, indexed BAM in 299 s, against 1,290 s for
stock BWA-MEM2 with `fasterq-dump`, `samtools sort` and `samtools index`,
with identical records ([SRA input](docs/07_Performance.md#1-input-decoding)).

The first line on stderr shows what the launcher used, for example
`[nubwa] full-sa=.../reference.full-sa exact-table=.../reference.exact-150 fm-core=.../reference.fm-core thp=auto`.
A file shows `off` when it is missing, still writable, too large for the
memory available, or (for the table) built for another read length; see
[What the launcher chooses](docs/04_Index_and_sidecars.md#what-the-launcher-chooses). Several runs on one host share the
mapped files; each additional run costs only its own working memory. See
[Running efficiently](docs/03_Usage.md#running-efficiently).

## Documentation

* [Introduction](docs/01_Introduction.md)
* [Installation](docs/02_Installation.md)
* [Usage](docs/03_Usage.md)
* [Index and sidecars](docs/04_Index_and_sidecars.md)
* [Output and identity](docs/05_Output_and_identity.md)
* [Comparing with stock](docs/06_Comparing_with_stock.md)
* [Performance and identity](docs/07_Performance.md): every optimization, why
  it is exact, and what it gained
* [Benchmark report](docs/08_Benchmark.md) and [summary](BENCHMARK.md)
* [Changes from BWA-MEM2 2.3](docs/CHANGELOG.md)

## Repository layout

| Path | Contents |
| --- | --- |
| `src/` | aligner, FM index, alignment kernels, BAM writer and sorter, SRA reader, ISA dispatcher |
| `tools/` | the `nubwa` launcher and the builders of the sidecars, the full suffix-array image and the exact-read table |
| `example/` | a small reference, 1,024 read pairs, stock BWA-MEM2's SAM for them, and `run.sh` |
| `test/` | smoke and regression tests run by the `make check*` targets |
| `bench/` | scripts to compare NuBWA with stock BWA-MEM2 ([guide](bench/README.md)) |
| `docs/` | documentation |
| `benchmarks/` | benchmark data published on the BioCode Commons website |
| `ext/` | vendored safestringlib and modified libdeflate decoder, and dependency notices |

## License

NuBWA is distributed under the [MIT license](LICENSE), as BWA-MEM2 is. The BAI
writer includes code adapted from HTSlib ([notice](ext/LICENSE.htslib-bai)).
BWA-MEM3 is a reference for ungapped extension and SIMD lane compaction
([notice](ext/LICENSE.bwa-mem3)). Binaries that link libdeflate or ncbi-vdb
must include their notices; see
[Installation](docs/02_Installation.md#dependency-licenses). NuBWA is not
affiliated with or endorsed by the BWA-MEM2 authors.

## Citation

NuBWA produces the output of BWA-MEM2. For the method, cite:

- Md. Vasimuddin, Sanchit Misra, Heng Li and Srinivas Aluru,
  [Efficient Architecture-Aware Acceleration of BWA-MEM for Multicore Systems](https://doi.org/10.1109/IPDPS.2019.00041),
  IEEE International Parallel and Distributed Processing Symposium (IPDPS) 2019.
- Heng Li, [Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM](https://arxiv.org/abs/1303.3997),
  arXiv:1303.3997, 2013.
