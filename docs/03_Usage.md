# Usage

NuBWA is run through the launcher `tools/nubwa`. It needs a reference FASTA
with a BWA-MEM2 index next to it and reads as FASTQ (plain or gzip) or a local
SRA archive.

```bash
tools/nubwa index [-p PREFIX] REFERENCE.fa
tools/nubwa mem [OPTIONS] INDEX_PREFIX READS.fq[.gz] [MATES.fq[.gz]]
tools/nubwa run -t N --ref INDEX_PREFIX (--sra RUN.sra | --fq R1 R2) \
                [-R READ_GROUP] --sort coordinate -o OUT.bam --tmp DIR
tools/nubwa prepare INDEX_PREFIX SIDECAR_DIR SCRATCH_DIR SCRATCH_BYTES [WORKERS]
tools/nubwa warm INDEX_PREFIX
tools/nubwa version
```

`tools/nubwa` with no arguments prints this list. `prepare` and `warm` are
described in [Index and sidecars](04_Index_and_sidecars.md).

The launcher runs the `bwa-mem2` executable next to it; set `NUBWA_BIN` to use
another build. The executable has every optimization on by default, so
`bwa-mem2 mem` gives the same output and takes the same code paths. The
launcher adds the choices that depend on files next to the index, on the read
length and on free memory: the sidecars, the full suffix-array image, the
exact-read table and the FM core sidecar. Without them the output is the same,
only slower on large references.

## Index

`tools/nubwa index reference.fa` runs `bwa-mem2 index`. An index built by
stock BWA-MEM2 works as it is.

## nubwa mem

```bash
tools/nubwa mem -t 16 reference.fa reads_R1.fq.gz reads_R2.fq.gz > alignments.sam
```

`nubwa mem` takes every option of `bwa-mem2 mem`; `tools/nubwa mem` with no
other arguments lists them (and `--bam` in a build with `WITH_BAM`). Omit the second FASTQ for single-end reads, or use
`-p` for interleaved pairs. The output is SAM on standard output.

* `--bam[=LEVEL]` writes unsorted BAM instead, with BGZF compression level 0
  to 12 (default 1). It needs a build with `WITH_BAM`. Native BAM requires
  printable Phred+33 quality bytes. Custom `-H` reference dictionaries support
  unique names with lengths from 1 to 4,294,967,295 bases. Alignment
  coordinates and template lengths must fit the signed BAM record fields.
* A local unaligned SRA archive (`.sra` or `.sralite`) can be given in place of
  the FASTQ files in a build with `WITH_SRA`; its paired spots are aligned as
  pairs.
* `tools/nubwa mem-sra RUN.sra SCRATCH_DIR [MEM_OPTIONS] INDEX_PREFIX` uses SRA
  Toolkit's `fasterq-dump` instead of the built-in reader.

## nubwa run

`nubwa run` aligns paired reads and writes a coordinate-sorted BAM and its
index in one process. It needs a build with `WITH_BAM`; the integrated sorter
needs `WITH_SORT`, and `--sra` needs `WITH_SRA`.

From paired FASTQ:

```bash
mkdir -p scratch
tools/nubwa run -t 32 --ref reference.fa \
    --fq reads_R1.fq.gz reads_R2.fq.gz \
    --sort coordinate -o alignments.bam --tmp scratch
```

From SRA: download the accession with SRA Toolkit's `prefetch` and pass the
local archive.

```bash
prefetch ERR4277893 --output-directory sra-cache
mkdir -p scratch
tools/nubwa run -t 32 --ref reference.fa \
    --sra sra-cache/ERR4277893/ERR4277893.sra \
    --sort coordinate -o alignments.bam --tmp scratch
```

Both write `alignments.bam` and `alignments.bam.bai`. The BAM and BAI appear
only after sorting and indexing have succeeded.

| Option | Meaning | Default |
| --- | --- | --- |
| `-t N` | alignment worker threads; also sizes the helper threads | 1 |
| `--ref INDEX_PREFIX` | the BWA-MEM2 index prefix | required |
| `--fq R1 R2` | two paired FASTQ files, plain or gzip | one of `--fq`, `--sra` |
| `--sra RUN.sra` | a local unaligned `.sra` or `.sralite` archive | |
| `--sort coordinate` | coordinate sort; the only sort order | required |
| `-o OUT.bam` | output BAM; must not exist. The index is `OUT.bam.bai` (or `.csi`) | required |
| `--tmp DIR` | existing directory for private scratch files | required |
| `-R READ_GROUP` | read group header line, as `bwa-mem2 mem -R`, for example `'@RG\tID:s1\tSM:s1'` | none |
| `-K BASES` | bases per batch, as `bwa-mem2 mem -K` | as `mem -t N` |
| `--level 0..9` | BGZF compression level of the final BAM | 6 |
| `--csi` | write a CSI index instead of a BAI, for references that need it | BAI |
| `--sort-memory SIZE` | spill buffer of the integrated sorter; per sort thread with `--samtools-sort` | `1G` |
| `--arena-memory SIZE` | in-memory sort budget; `0` spills from the start | automatic, at most 8 GiB |
| `--thread-budget shared\|adaptive` | how helper threads share CPUs (see below) | `shared` |
| `--samtools-sort` | pipe into `samtools sort` instead of the integrated sorter | off |
| `--trace` | stage timings on stderr as `[run-trace]` lines | off |

`SIZE` is bytes or an integer with a `K`, `M` or `G` suffix.

**SRA input.** The built-in reader decodes the archive with ordered ncbi-vdb
cursors. It keeps spot order and the two nonempty biological reads of each
spot, as the two FASTQ files of `fasterq-dump --split-3` do. It reports and
drops singleton reads. For aligned cSRA archives, extract the two mate FASTQs
with `fasterq-dump --split-3` and use `--fq`. To choose the exact-read table for
the run's read length, the launcher reads the first spot with SRA Toolkit's
`vdb-dump` when it is on the `PATH`; set `NUBWA_EXACT_TABLE=TABLE` to name the
table yourself.

**Read groups.** `-R` is passed to the aligner as with `bwa-mem2 mem -R`; the
`@RG` line goes into the BAM header and every record gets its `RG` tag.

**Compression.** The final BAM uses level 6 unless `--level` says otherwise.
Spill runs use level 1. The level changes the file bytes but not the records.

**Scratch.** `--tmp` must exist. Allow space there for the spill runs and the
merge pieces, and space for the final BAM at `-o`.

## Threads

`-t N` sets the number of alignment workers. Helper threads are additional and
share the same CPUs:

* **FASTQ input.** With libdeflate, each gzip or BGZF input is decoded on its
  own thread, with one more inflate helper per input at 32 to 63 workers and two
  at 64 or more.
* **SRA input.** The reader uses `N - 5` ordered ncbi-vdb cursors, at least one
  and at most the larger of three and `floor(3N / 16)`: three at 16 threads,
  six at 32 and twelve at 64. Each read-ahead chunk holds up to 16 MiB of
  decoded reads.
* **Sorting.** Background arena drains use up to `max(1, floor(N / 4))`
  workers. The final merge uses up to `N` threads, with 8 coordinate ranges
  per merge worker.

`--thread-budget adaptive` lowers the number of alignment workers in each batch
by the CPU time the helpers used in the previous batch, and uses the ordinary
per-stage pipeline instead of the persistent worker pool. The default,
`shared`, keeps `N` alignment workers. The benchmarks used the default.

Run NuBWA with `-t` equal to the CPUs it may use. To compare with stock, give
both programs the same `-t` and the same CPUs (for example with `taskset`).

## Batch size (`-K`)

Reads are aligned in batches. As in BWA-MEM2, the default batch size grows with
`-t`, and insert-size statistics are estimated per batch, so the output depends
on the batch size. `-K BASES` fixes it. Use the same `-K` (and the same `-t`
when `-K` is not given) when you compare NuBWA with stock. The benchmarks used
`-K 160000000`.

## Memory

NuBWA needs memory for the index, the worker buffers, the batches in flight
and, in `nubwa run`, the sort arena.

* **Index.** The optional sidecars add memory for the files they map; their
  sizes for GRCh38 are in [Index and sidecars](04_Index_and_sidecars.md#disk-and-memory).
  Files that are mapped, not copied, are shared by every NuBWA process on the
  host and count once per host, although `ps` and `/usr/bin/time` include them
  in each process's resident size.
* **Sort arena.** Before encoding the first batch, the integrated sorter
  measures the memory left for sorting: the smallest of `MemAvailable`, finite
  cgroup limits minus current usage (cgroup v2 `memory.max` and `memory.high`,
  or the cgroup v1 `memory.limit_in_bytes`, including ancestors), and a finite
  `RLIMIT_RSS` minus the process's resident size.
  Cgroup usage leaves out clean page cache that no process maps (for example
  FASTQ pages already read), which the kernel reclaims before the limit; mapped
  index pages stay counted. Without a resident
  cap, a finite `RLIMIT_AS` further bounds the budget using the measured
  `VmPeak`. The sorter reserves 4 KiB per read of the first batch plus 1 GiB for
  the next batch in flight, applies a 15/16 margin and an 8 GiB ceiling.
  `--arena-memory SIZE` overrides this, and `--arena-memory 0` spills from the
  start.
* **Spilling.** When an arena reaches half its budget between batches,
  background workers sort it and write it to scratch as spill runs while
  alignment fills a fresh arena. If an arena still fills, the sorter handles
  the rejected batch through the spill buffer (`--sort-memory`). The run
  continues with less memory and more scratch I/O.
* **Allocator.** With jemalloc linked and a finite soft address-space limit
  (`ulimit -v`) at or below the launcher's estimate of the run's footprint,
  the launcher sets `MALLOC_CONF=retain:false,narenas:16`. An explicit
  `MALLOC_CONF`, even an empty one, takes precedence.
* **Launcher fit check.** The launcher uses the full suffix-array image and the
  exact-read table only when they fit in memory together with the run; see
  [Index and sidecars](04_Index_and_sidecars.md#what-the-launcher-chooses).

The [benchmark report](08_Benchmark.md) gives the measured peak memory of
whole-genome runs at 32 and 80 threads. With every sidecar on GRCh38, about
37 GiB of NuBWA's peak are the shared index pages. With less memory, use
[the low-memory route](04_Index_and_sidecars.md#low-memory-route).

## Environment variables

| Variable | Effect |
| --- | --- |
| `NUBWA_SIDECARS=DIR` | use the sidecars prepared in `DIR` by `nubwa prepare` |
| `NUBWA_FULL_SA=0` / `=IMAGE` | do not use / use this full suffix-array image |
| `NUBWA_EXACT_TABLE=0` / `=TABLE` | do not use / use this exact-read table |
| `NUBWA_FM_CORE=0` / `=FILE` | do not use / use this FM core sidecar |
| `NUBWA_BINDING_CACHE=DIR` / `=0` | where to cache the index content checks done after a copy or on another node / no cache ([binding](04_Index_and_sidecars.md#binding-to-the-index-files)) |
| `BWAOPT_THP=0` | do not back the index with transparent huge pages |
| `NUBWA_BIN=PATH` | run another `bwa-mem2` executable |
| `MALLOC_CONF` | jemalloc settings; overrides the launcher's choice |

Each optimization in the executable also has a variable that turns it off,
for diagnosis only; see [Performance](07_Performance.md). None of these
variables changes the output.

The launcher prints one line to stderr that records its choices, for example
`[nubwa] full-sa=off exact-table=off fm-core=DIR/reference.fm-core thp=auto`.

## Running efficiently

* Use `nubwa run` for FASTQ or SRA to sorted BAM. It sorts while it aligns and
  writes the BAI itself, so the time after alignment is short (see the
  [time breakdown](08_Benchmark.md#time-breakdown)).
* Prepare the sidecars, the full suffix-array image and the exact-read table
  once per reference, and point `NUBWA_SIDECARS` at them.
* Build an exact-read table for each read length you align (for example 150
  and 151). A table serves only reads of its length.
* Keep the index and sidecars on local disk. Run `tools/nubwa warm` after
  anything copied or read them with ordinary reads, so the page cache holds
  them in 2 MiB pages.
* Several NuBWA runs on one host share the mapped index files. Each additional
  run costs its private memory only.
* Use the AVX-512BW executable where the CPU supports it; the dispatcher does
  this by itself.
