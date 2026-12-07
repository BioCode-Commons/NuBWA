# Installation

NuBWA 1.0.0 is distributed as source and is based on BWA-MEM2 2.3.

Build target

* Linux on x86-64, with GCC 8 or newer or Clang. The
  [benchmark](08_Benchmark.md) builds used GCC 15.2.
* ARM and other architectures are not supported yet. The Makefile stops with
  an error when the compiler does not target x86-64.

## Tested environments

Every push runs the checks below in GitHub Actions
(`.github/workflows/ci.yml`).

| Distribution | Compiler | C library |
| --- | --- | --- |
| Ubuntu 24.04 | GCC 14 | glibc 2.39 |
| Ubuntu 22.04 | GCC 11 | glibc 2.35 |
| Debian 12 | Clang | glibc 2.36 |
| Rocky Linux 9 | GCC 11 | glibc 2.34 |
| Rocky Linux 8 | GCC 8 | glibc 2.28 |

Each of these builds the five executables with the distribution's own
libraries, builds stock BWA-MEM2 on the same machine, and compares the SAM of
every executable the CPU runs with stock's, at 1, 2 and 4 threads, five times
each. It then runs `example/run.sh`, `make check`, `make check-sidecars` and
`make check-bam`, as root in a container on an overlay file system.

Other environments in the same workflow:

* CPUs, emulated with Intel SDE: Haswell (AVX2 only), Skylake-SP and Cascade
  Lake (AVX-512BW without VBMI or VPOPCNTDQ), and Ice Lake. Each runs the
  executable that CPU selects through the sidecar smoke test, exact-read table
  included.
* NFS: the sidecar, binding and publishing checks and `make check-bam` with
  their files on an NFS mount.
* Memory limits: cgroup v1 and v2 limits, including page cache, are tested
  with simulated cgroup trees on every run of `make check` and
  `make check-bam`.

Not tested: CPUs older than SSE4.1, other operating systems, and Lustre, GPFS
and BeeGFS. For file systems without `renameat2(RENAME_NOREPLACE)` or hard links,
such as BeeGFS, each publishing fallback is tested by forcing it. One check is
skipped in two environments: the sorter's case with a 64 MiB address-space
limit runs out of memory with Rocky Linux 8's glibc and with its runs on NFS,
and is skipped there.

## Building from source

Prerequisites:

* GNU Make and a C++17 compiler for x86-64: GCC 8 or newer, or Clang.
* zlib development headers. On Ubuntu: `apt install build-essential zlib1g-dev`.
* Optional libraries, used when found (see [Optional features](#optional-features)):
  `apt install libjemalloc2 libdeflate-dev libhts-dev`, and ncbi-vdb for SRA input.
* For the launcher `tools/nubwa` and the table builder: Bash 4.4 or newer and
  GNU coreutils.
* For the tests: Python 3.9 or newer and samtools.

Build and check:

```bash
git clone https://github.com/BioCode-Commons/NuBWA.git && cd NuBWA
make -j4
make deps        # which optional libraries were found, and how to add the others
example/run.sh   # index a small reference, align, and compare with stock BWA-MEM2's output
tools/nubwa version
```

`make` prints one line with the configuration it chose, for example
`NuBWA 1.0.0: arch=multi-ISA jemalloc=on libdeflate=on bam=on sort=on sra=on ('make deps' explains)`.

`example/run.sh` indexes a 12 kb synthetic reference, aligns 1,024 read pairs
with `tools/nubwa mem -t 4 -K 100000` and compares the SAM with
`example/expected.sam`, which stock BWA-MEM2 2.3 wrote for the same command
(with `@PG` removed). It prints
`OK: 2048 alignments, identical to stock BWA-MEM2 (@PG excluded)` or exits with
an error. Its work directory is `example/work`, or the directory given as its
argument.

## Instruction sets

`make` with no `arch` builds five executables and a dispatcher:

| File | Instruction set |
| --- | --- |
| `bwa-mem2.sse41` | SSE4.1 |
| `bwa-mem2.sse42` | SSE4.2 |
| `bwa-mem2.avx` | AVX |
| `bwa-mem2.avx2` | AVX2 |
| `bwa-mem2.avx512bw` | AVX-512BW |
| `bwa-mem2` | dispatcher: runs the widest executable the CPU supports |

`make arch=avx512` (or `sse41`, `sse42`, `avx`, `avx2`) builds one executable,
`bwa-mem2`, for one instruction set. Any other `arch` value stops the build,
including `native`.

Most of NuBWA's SIMD kernels need AVX-512BW. The other executables keep every
optimization that does not need AVX-512BW and use stock BWA-MEM2's kernels for
the rest. The
[kernel table](07_Performance.md#simd-kernels-by-instruction-set) lists what each
instruction set uses. Every executable gives the same output.

The compiler flags of each instruction set are stock BWA-MEM2's. Do not add
`-march=native`, `-ffast-math` or other floating-point flags: fused
multiply-add contraction changes mapping qualities and insert-size estimates,
and with them the output.

Run `make clean` before switching `arch` or optional features in the same
checkout. `portable=1` links libgcc and libstdc++ statically, as in stock
BWA-MEM2.

## Optional features

Each optional feature takes `auto` (the default: on when its library is found),
`1` (required: the build stops with a hint if the library is missing) or `0`
(off).

| Option | Feature | Needs | Library location |
| --- | --- | --- | --- |
| `WITH_JEMALLOC` | jemalloc memory allocator | jemalloc | `ALLOCATOR_LIB=/path/libjemalloc.so.2`; otherwise the compiler's library path |
| `WITH_LIBDEFLATE` | fast gzip and BGZF FASTQ input | libdeflate | `LIBDEFLATE_ROOT=/prefix` (with `include/` and `lib/` or `lib64/libdeflate.a`); otherwise the system `libdeflate.h` and library |
| `WITH_BAM` | `mem --bam` and `nubwa run` | `WITH_LIBDEFLATE` | |
| `WITH_SORT` | integrated coordinate sorter and BAI for `nubwa run` | `WITH_BAM` and HTSlib | `HTSLIB_CFLAGS` and `HTSLIB_LIBS`; otherwise `pkg-config htslib`; otherwise the system `htslib/sam.h` and `libhts` |
| `WITH_SRA` | `nubwa run --sra` (direct SRA input) | ncbi-vdb | `NCBI_VDB_ROOT=/prefix` (default `/usr/local/ncbi/ncbi-vdb`), `NCBI_VDB_LIB` |

For example, `make -j4 WITH_SRA=0 LIBDEFLATE_ROOT=/opt/libdeflate`.

### ncbi-vdb for SRA input

ncbi-vdb has no Ubuntu package. Build its libraries from source (CMake 3.16 or
newer; a few minutes on 4 cores) and point the NuBWA build at them:

```bash
git clone --branch 3.4.1 --depth 1 https://github.com/ncbi/ncbi-vdb.git ncbi-vdb-src
cmake -S ncbi-vdb-src -B ncbi-vdb-src/build -DCMAKE_BUILD_TYPE=Release -DLIBS_ONLY=ON
cmake --build ncbi-vdb-src/build -j"$(nproc)"
mkdir -p ncbi-vdb/lib64
cp -L ncbi-vdb-src/build/lib/libncbi-vdb.a ncbi-vdb-src/build/lib/libncbi-wvdb.a ncbi-vdb/lib64/
cp -r ncbi-vdb-src/interfaces ncbi-vdb/include
make -j"$(nproc)" NCBI_VDB_ROOT="$PWD/ncbi-vdb"     # in the NuBWA directory
```

`make deps` then reports `ncbi-vdb ... found`. To download runs, also install
[SRA Toolkit](https://github.com/ncbi/sra-tools/wiki/01.-Downloading-SRA-Toolkit)
(`prefetch`); with its `vdb-dump` on the `PATH`, the launcher also picks the
exact-read table that matches an SRA run's read length.

`make deps` lists each dependency as found or missing, with its `WITH_*` value
and how to install it or point the build at it. It runs even when a required
dependency is missing.

Without `WITH_SORT`, `nubwa run` pipes its BAM into `samtools sort`. Without
`WITH_BAM`, `nubwa run` and `mem --bam` stop with a message naming the build
option. Without `WITH_SRA`, `nubwa run --sra` does the same. None of the
optional libraries changes the alignments.

NuBWA 1.0.0 was built and tested with libdeflate 1.26, ncbi-vdb 3.4.1, the
system jemalloc and HTSlib 1.22.1.

## Tools for the sidecars

The sidecar builders are separate targets (see
[Index and sidecars](04_Index_and_sidecars.md)):

```bash
make -j4 sidecars                         # nubwa prepare and nubwa warm
make exact-table                          # exact-read table builder
make -j4 tools/nubwa-full-index tools/nubwa-full-index-retable
```

## Checks

| Target | Needs | Checks |
| --- | --- | --- |
| `make check` | | smoke tests, FASTQ parser and (with libdeflate) the gzip decoder against zlib |
| `make check-sidecars` | | the same with prepared sidecars, and the FM core sidecar's fallbacks |
| `make check-bam` | `WITH_BAM` | BAM output, failure handling and (with `WITH_SORT`) the sorter |
| `make check-sra-regress` | `WITH_SRA` | SRA decoding |
| `make check-pipeline-failures` | `WITH_SORT` and `WITH_SRA` | failures inside the `nubwa run` pipeline |

## Dependency licenses

NuBWA is under the [MIT license](../LICENSE), as BWA-MEM2 is. When you
distribute a binary, include the notices of the libraries linked into it:

* **libdeflate** (MIT): [notice](../ext/LICENSE.libdeflate). The gzip decoder
  in `ext/libdeflate-inflate` is a modified copy of libdeflate's.
* **ncbi-vdb** is a U.S. Government work in the public domain with separately
  licensed bundled components: [ncbi-vdb](../ext/LICENSE.ncbi-vdb),
  [bzip2](../ext/LICENSE.ncbi-vdb.bzip2), [Mbed TLS](../ext/LICENSE.ncbi-vdb.mbedtls),
  [zlib](../ext/LICENSE.ncbi-vdb.zlib), [Zstandard](../ext/LICENSE.ncbi-vdb.zstd).
* **HTSlib** (MIT): the BAI writer adapts HTSlib's bin compaction and hash-table
  code ([notice](../ext/LICENSE.htslib-bai)).
* **BWA-MEM3** (MIT) is a reference for ungapped extension and SIMD lane
  compaction ([notice](../ext/LICENSE.bwa-mem3)).
* **safestringlib** is vendored in `ext/safestringlib` with its license.
