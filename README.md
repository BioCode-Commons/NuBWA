# NuBWA

NuBWA is an optimized fork of BWA-MEM2 2.2.1 for Linux x86-64. It uses the same `index` and `mem` commands and reads existing BWA-MEM2 indexes. The Native8 build selects AVX-512BW, AVX2, AVX, or SSE4 at runtime and keeps the order and contents of stock SAM as its compatibility target.

## Build and align

Install GCC and G++ with C++17 support, GNU Make, and the zlib development headers. GCC 15 is the verified compiler. Bash and GNU coreutils are needed for the launcher and sidecar tools. Python 3.9 or newer is needed for tests and benchmarking.

```sh
git clone https://github.com/BioCode-Commons/NuBWA.git
cd NuBWA
make -j4 CC=gcc-15 CXX=g++-15 BWAOPT_NATIVE8=1
./tools/nubwa version
```

Use `CC=gcc CXX=g++` if your GCC 15 installation uses unversioned commands. The build uses the safestringlib source included in this repository. Keep `bwa-mem2` and its adjacent `bwa-mem2.*` executables together for dispatch.

```sh
# Reuse an existing BWA-MEM2 index or run this once for a new reference.
./tools/nubwa index reference.fa

# Paired-end input. Omit the second FASTQ for single-end alignment.
./tools/nubwa mem -t 16 reference.fa reads_R1.fq.gz reads_R2.fq.gz > alignments.sam
```

`tools/nubwa` sets the Native8 runtime profile and passes the BWA-MEM2 arguments through. Use `./bwa-mem2` directly for the regular CLI without the launcher's runtime settings. To select a specific ISA executable, set `NUBWA_BIN` to its path.

## Optional reference sidecars

Prepare sidecars once to enable the mapped stride-8 suffix array, repeat-prefix annotation, and cross-pass seeding reuse. Alignment works immediately with the standard index. [Sidecar setup, storage requirements, and runtime settings](docs/OPTIMIZATIONS.md).

```sh
make -j4 CC=gcc-15 CXX=g++-15 sidecars
mkdir -p scratch
./tools/nubwa prepare reference.fa reference-sidecars scratch 60000000000 8
NUBWA_SIDECARS=reference-sidecars ./tools/nubwa mem -t 16 \
    reference.fa reads_R1.fq.gz reads_R2.fq.gz > alignments.sam
```

## Verify

Run `make check` for a generated paired-end fixture. It tests indexing and alignment and compares the complete SAM produced with and without the runtime profile. Run `make check-sidecars` with a Native8 build to add sidecar preparation and loading to the check.

The [benchmark guide](bench/README.md) shows how to compare against your own stock executable, including the `@PG` header. The qualified Native8 binary achieved **4.075× median paired wall-time speedup** against original BWA-MEM2 in its GRCh38 L benchmark on 16 physical cores. That measurement applies to the archived binary and workload. [Performance and compatibility details](docs/OPTIMIZATIONS.md).

## Design proposals

[Uncompressed Suffix Array](docs/UNCOMPRESSED_SUFFIX_ARRAY.md) describes a proposed full packed SA, two-base rank backend, and configurable K-mer interval table (default K=14), including memory budgets and exact-output validation. It is a design document; the combined backend is not enabled by this change.

## Repository layout

| Path | Contents |
| --- | --- |
| `src/` | Mapper, FM-index, alignment kernels, and ISA dispatcher |
| `tools/` | NuBWA launcher and optional reference sidecar builders |
| `test/` | Smoke test and targeted regression tests |
| `bench/` | Stock comparison and historical benchmark reproduction |
| `docs/` | Optimization, compatibility, and upstream release notes |
| `ext/` | Vendored safestringlib dependency |

NuBWA is distributed under the [MIT license](LICENSE). For the underlying mapper, cite [Vasimuddin et al., Efficient Architecture-Aware Acceleration of BWA-MEM for Multicore Systems](https://doi.org/10.1109/IPDPS.2019.00041).
