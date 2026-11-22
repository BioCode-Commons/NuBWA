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

Prepare sidecars once to build the packed full suffix array, two-base rank layout, selected prefix table, internal K10 table, repeat-prefix annotation, and cross-pass seeding bindings offline. The full backend targets reads shorter than 250 bases. Choose `--seed-table-k 10` (or smaller) for a small genome; the default K=14 table alone uses 4 GiB. Alignment works immediately with the standard index. [Sidecar setup, storage requirements, and runtime settings](docs/OPTIMIZATIONS.md).

```sh
make -j4 CC=gcc-15 CXX=g++-15 sidecars
mkdir -p scratch
./tools/nubwa prepare reference.fa reference-sidecars scratch 60000000000 8
NUBWA_SIDECARS=reference-sidecars ./tools/nubwa mem -t 16 \
    reference.fa reads_R1.fq.gz reads_R2.fq.gz > alignments.sam
```

## Verify

Run `make check` for the existing generated paired-end fixture. It tests indexing and alignment and compares the complete SAM produced with and without the runtime profile. The full-index implementation was additionally validated with local differential and complete-SAM tools; their [results and limitations](docs/FULL_INDEX_VALIDATION.md) are documented, while those test files are excluded from this change. The old `check-sidecars` target was removed because its fixture requires the replaced stride-8 bundle.

The [benchmark guide](bench/README.md) shows how to compare against your own stock executable, including the `@PG` header. The qualified Native8 binary achieved **4.075× median paired wall-time speedup** against original BWA-MEM2 in its GRCh38 L benchmark on 16 physical cores. That measurement applies to the archived binary and workload. [Performance and compatibility details](docs/OPTIMIZATIONS.md).

## Full suffix-array backend

[Uncompressed Suffix Array](docs/UNCOMPRESSED_SUFFIX_ARRAY.md) describes the opt-in backend, configurable K, memory budgets, and exact-output tests. New sidecar bundles use it without retaining the old checkpoint or sampled-SA arrays in mapping memory. Human-reference speed and peak RSS remain to be measured; the archived performance result above does not apply to this new backend.

The full backend retains the original SMEM SIMD/scalar kernel selection and singleton shortcut, using single-step SMEM calls after local A/B testing. Block prefix encoding covers every K from 8 through 14, with K1 through K7 also supported. Final local simulation measured 3.448x faster SA lookup, but SMEM remained slower and end-to-end time was essentially unchanged; the no-regression target is not met. The [validation report](docs/FULL_INDEX_VALIDATION.md) records the final correctness checks, stage timings, and native-hardware limitations.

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
