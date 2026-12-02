# Index and sidecars

NuBWA reads the standard BWA-MEM2 index. That is enough to align. Optional
files built once per reference, the sidecars, make large genomes faster:

| File | Built by | What it gives |
| --- | --- | --- |
| `reference.text-sa` | `nubwa prepare` | stride-8 suffix-array samples for coordinate lookup |
| `reference.repeat-prefix`, `reference.repeat-prefix.mmap` | `nubwa prepare` | capped repeat lengths used during seeding, and the builder's receipt |
| `reference.cross-witness` | `nubwa prepare` | binds the verified reference text to its FM index, for seed reuse across passes |
| `reference.fm-core` | `nubwa prepare` or `tools/nubwa-fm-core` | FM checkpoints and packed reference, mapped shared instead of copied per process |
| `reference.full-sa` | `tools/nubwa-full-index` | packed full suffix array: coordinates without a walk |
| `reference.exact-LENGTH` (+ `.meta`) | `tools/exact_table/build_table.sh` | exact-read table for reads of one length |

No sidecar changes the output. Each one is checked against the index when it is
loaded. A sidecar the launcher found by itself is not used if it does not
match; the run logs why and continues without it. A full suffix-array image
named explicitly with `NUBWA_FULL_SA=IMAGE` must be valid, readable and
immutable, or the run stops at startup.

## Standard index

```bash
tools/nubwa index reference.fa
```

This is `bwa-mem2 index`. An existing BWA-MEM2 index works unchanged.

## Prepare the sidecars

```bash
make -j4 sidecars
mkdir -p scratch
tools/nubwa prepare reference.fa reference-sidecars scratch 60000000000 8
NUBWA_SIDECARS=reference-sidecars tools/nubwa mem -t 16 \
    reference.fa reads_R1.fq.gz reads_R2.fq.gz > alignments.sam
```

The arguments after the index prefix are a new output directory, an existing
scratch directory, a byte limit for the repeat-prefix spool, and an optional
worker count from 1 to 8. The example allows 60 GB of scratch for a
GRCh38-sized index; smaller indexes need less. The builder checks the free
space before spooling, needs extra room for the final sidecars, and publishes
the directory only after every builder has succeeded. The text-SA builder reads
the compressed BWT and the stock suffix-array samples into memory, so prepare
the sidecars on a machine with enough memory for the index and its
construction buffers.

`NUBWA_SIDECARS` points the launcher at the directory. It resolves symbolic
links.

## Full suffix-array image

The image stores the whole suffix array in packed form, so a suffix-array
coordinate is read directly instead of walked from the sampled array. The stock
checkpoint ranks and the run-time seed table are kept.

```bash
make -j4 tools/nubwa-full-index tools/nubwa-full-index-retable
tools/nubwa-full-index reference.fa reference-sidecars/reference.full-sa --seed-table-k 14
chmod a-w reference-sidecars/reference.full-sa
```

For GRCh38 the default K14 image takes 36,116,224,640 bytes (33.6 GiB). The
builder uses about 39 GiB of RAM for a GRCh38 K10 build, plus the growth of the
K14 seed table. Use a regular local file system with room for the image. The
image must be read-only (`chmod a-w`): the launcher uses only immutable images.

`tools/nubwa-full-index-retable INDEX_PREFIX K10_IMAGE K ENVELOPE` derives a
header and seed-table envelope for `K` from 11 to 14 from an existing checked
K10 image. Use the direct builder above to create a complete image.

For a direct run of the executable, set `BWAOPT_FULL_INDEX=IMAGE`.
`BWAOPT_FULL_INDEX_OPTIONAL=1` makes an image that cannot be used fall back to
the sampled suffix array instead of failing.

## Exact-read table

An exact-read table holds one byte per reference position and strand for one
read length. For a read of that length that equals the reference at that
position, the byte is the runner-up score of stock's single-end alignment, if
that alignment is the read's own full-length exact match with mapping quality
60 and no other record, and every extension lane of the read passed the
lane-independence certificate. Otherwise the byte is 255. How NuBWA uses the
table, and why the output stays identical, is described in
[Performance](07_Performance.md#7-exact-read-table).

```bash
make exact-table
NUBWA_SIDECARS=reference-sidecars tools/exact_table/build_table.sh -t 16 \
    reference.fa reference.fa 150 reference-sidecars/reference.exact-150 table-work
```

The arguments are the index prefix, the FASTA the index was built from, the
read length, the table path and a work directory. Build one table per read
length, for example 150 and 151.

* The contigs are split into ranges of 10 Mb (`-r`) and the ranges into jobs of
  about 200 Mb (`-g`). Each job is one long-lived `nubwa mem -t THREADS` run in
  builder mode. It loads the index once, generates every read of its ranges from
  the FASTA (one per strand for each window of A, C, G and T only), aligns them
  single-end in the stock extension schedule, checks every extension lane
  against the certificate, and computes each byte in the SAM stage without
  writing SAM.
* After the run has exited, `exact_table certify-job` marks every read in the
  certificate log ineligible and writes each range with a manifest of content
  hashes. `exact_table assemble` checks the manifests and publishes the table
  and then its `.meta` last, under a lock, syncing after each step, so a table
  is never on disk with the `.meta` of another build.
* `-t` sets threads per job (default: the CPUs available), `-j` runs several
  jobs at once (each with its own copy of the index), and `-k` keeps the range
  files and logs. Rerun the same command after a failure: finished jobs are
  kept.
* A job needs the memory of a `nubwa mem` run with the same threads, plus 2
  bytes per position of its ranges. The script needs Bash 5.1 or newer.
* A table records alignments without ALT contigs (`alt=0`). The ranges, jobs,
  threads and batch size of a build do not change the table.

`BWAOPT_EXACT_TABLE_BUILD_VERIFY=1` also writes and reads each read's SAM
records in the builder and stops at the first read whose byte differs.

The builder needs the lane-independence certificate, which exists only in the
AVX-512BW executable.

## FM core sidecar

The FM core sidecar holds the FM checkpoints of `INDEX.bwt.2bit.64` and the
packed reference of `INDEX.pac`, each at a 2 MiB-aligned file offset, so every
aligner on a host maps the same page-cache pages instead of copying 6.5 GiB
into each process. `nubwa prepare` builds it;
`tools/nubwa-fm-core INDEX_PREFIX OUTPUT [WORKERS]` builds it alone (`OUTPUT`
must not exist).

At load, the executable checks the sidecar's format and header checksum, that
it is immutable and owned by this user or root, that it was built for this FM
index, and that `INDEX.bwt.2bit.64` and `INDEX.pac` have the identity recorded
when it was built (device, inode, size, modification and change times). It then
checks the CRC-32 of both sections and compares 256 checkpoints and 256 windows
of the packed reference with the index files. A sidecar that fails any check is
not used; the run logs `[fm-core] not used: REASON` and reads the index.

The builder also compares `INDEX.0123` with the decoded `INDEX.pac` and records
the identity of `INDEX.0123` if they are equal. While that identity holds, the
aligner does not read `INDEX.0123` (6.2 GB for GRCh38) to repeat the
comparison, and logs `[REF0123] storage=pac-bound`.

Trust boundary: the sidecar relies on the index files being immutable and
identified by those seven fields. Replacing, copying, touching or changing the
mode of an index file changes its identity, and the aligner then reads and
compares the index as before. An in-place edit that keeps all seven fields is
not detected. The sidecar's own bytes are always checked against its stored
checksums.

## Shared, huge-page index files

The aligner maps these read-only files shared instead of copying them: the
full suffix-array image (its coordinate section), the exact-read table, the
repeat-prefix annotation, the text-SA sidecar and the FM core sidecar. Every
NuBWA process on a host then uses the same page-cache pages.

Each mapping is placed so that its file offset is 2 MiB-aligned in memory and
is advised with `MADV_HUGEPAGE` before the first access (`BWAOPT_THP=0` removes
the advice). A file that is first read through such a mapping is cached in
2 MiB pages where free memory allows. A file that was first read with
ordinary reads, for example by `cp`, stays in small pages.

```bash
NUBWA_SIDECARS=reference-sidecars tools/nubwa warm reference.fa
```

`nubwa warm` finds the cached 2 MiB chunks of the image, the tables and the
sidecars that are not in 2 MiB pages, drops only those chunks from the page
cache and reads them again through an advised mapping. It skips files this user
does not own, leaves pages that a running process has mapped, and does not read
chunks that are not cached. On a fragmented host some chunks fall back to small
pages; running `warm` again retries them. The `[fm-core]` and
`[full-locate-mmap]` lines on stderr report how many bytes are mapped with huge
pages.

Index structures that are copied into private memory, such as the FM
checkpoints and the packed reference without the FM core sidecar, are backed by
transparent huge pages when the kernel's setting is `always` or `madvise`. See
[Resource controls](07_Performance.md#resource-controls) for the variables.

On hosts with two or more NUMA nodes, the threads that first touch the index
interleave its pages over the nodes the process may use. A policy set with
`numactl` is kept, and `BWAOPT_INDEX_INTERLEAVE=0` turns interleaving off.
This has not been measured on a two-socket host.

## What the launcher chooses

For `mem` and `run`, `tools/nubwa` makes these choices unless the variable is
already set, and records them on stderr in a line starting with `[nubwa]`:

| File | Used when | Opt-out |
| --- | --- | --- |
| Sidecars from `nubwa prepare` | `NUBWA_SIDECARS` names the directory | leave `NUBWA_SIDECARS` unset |
| Full suffix-array image | an immutable image exists at `INDEX.full-sa` or `NUBWA_SIDECARS/reference.full-sa`, and memory allows. The executable falls back to the sampled suffix array if the image does not bind to the index | `NUBWA_FULL_SA=0` |
| Exact-read table | a table for the first read's length exists at `INDEX.exact-LENGTH` or `NUBWA_SIDECARS/reference.exact-LENGTH`, with its `.meta`, and memory allows. For SRA input the length is that of the first spot's reads, read with SRA Toolkit's `vdb-dump` when it is on the `PATH`. Without `vdb-dump`, and with standard input, the table is used only if it is the only one present | `NUBWA_EXACT_TABLE=0` |
| FM core sidecar | an immutable `INDEX.fm-core` or `NUBWA_SIDECARS/reference.fm-core` exists | `NUBWA_FM_CORE=0` |

`NUBWA_FULL_SA=IMAGE`, `NUBWA_EXACT_TABLE=TABLE` and `NUBWA_FM_CORE=FILE` name
the files explicitly.

Memory allows a file when the launcher's footprint estimate (the index files,
256 MiB per thread and 48 bytes per batch base) plus the file's size fits the
address-space limit, and the estimate plus the part of the file not already in
the page cache fits both `MemAvailable` and the memory cgroup's headroom. When
the image and the table do not fit together, the table is used if it fits, and
otherwise the image.

The exact-read table is chosen by the length of the first read. A sample whose
reads were trimmed to other lengths runs without a table; reads of another
length than the table's are aligned in the ordinary way.

## Disk and memory

Sizes for GRCh38 (no ALT contigs), measured on the files used in the
benchmarks:

| File | Bytes | GiB |
| --- | ---: | ---: |
| `reference.full-sa` (K14) | 36,116,224,640 | 33.6 |
| `reference.fm-core` | 6,978,356,252 | 6.5 |
| `reference.exact-150` (one read length) | 6,199,845,082 | 5.8 |
| `reference.text-sa` | 4,262,394,160 | 4.0 |
| `reference.repeat-prefix` | 1,646,833,972 | 1.5 |
| `reference.cross-witness`, `reference.repeat-prefix.mmap`, `.meta` | under 7 KB each | |

The mapped files count toward the host's memory while they are cached, once
per host. In the benchmark runs at 32 threads, about 37 GiB of NuBWA's peak
were these shared pages.

| Step | Time and memory recorded for GRCh38 |
| --- | --- |
| FM core sidecar | about 5 s from the page cache |
| Exact-read table, one read length | about 1 h on 16 cores or about 15 min on 80; chr21 alone 51.9 s |
| Full suffix-array image | about 39 GiB of RAM for a K10 build, plus the K14 table; time not recorded |
| Text-SA and repeat-prefix sidecars | up to 60 GB of scratch; time not recorded |

## Low-memory route

Each sidecar can be left out without changing the output:

* `NUBWA_FULL_SA=0` drops the 33.6 GiB image; suffix-array coordinates are
  then walked from the sampled array (or the text-SA sidecar). In the project's
  measurements this route needed about 25 GiB less memory and was about 3%
  slower.
* `NUBWA_EXACT_TABLE=0` drops the 5.8 GiB table.
* Lower `-t`; each worker has its own buffers.
* `nubwa run --arena-memory SIZE` lowers the sort budget, and
  `--arena-memory 0` spills from the start, trading memory for scratch I/O.

The launcher already leaves out the image and the table when they do not fit
(see above), so a run on a small machine does not fail because of them.
