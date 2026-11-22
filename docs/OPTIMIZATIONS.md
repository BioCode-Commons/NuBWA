# Native8 profile and compatibility

NuBWA accelerates SMEM search by interleaving independent FM-index operations, and uses exact shortcuts for repeat handling, suffix-array lookup, and chaining. SIMD kernels reduce work in banded alignment, mate rescue, and CIGAR traceback. Parallel index loading and a bounded FASTQ and SAM pipeline reduce startup and I/O delays. The AVX-512BW build has the full Native8 extension and packed FASTQ ownership paths. Lower ISA executables use their supported kernels and fallbacks.

## Build options

`make BWAOPT_NATIVE8=1` builds the dispatcher and SSE4.1, SSE4.2, AVX, AVX2 and AVX-512BW executables. `make arch=avx512 BWAOPT_NATIVE8=1` builds a direct AVX-512BW executable as `bwa-mem2`. Run `make clean` before switching flags or building for a different single ISA in the same checkout. Use the default floating-point flags for stock comparison, since MAPQ and insert-size estimation are sensitive to FMA contraction.

`tools/nubwa mem` enables the runtime switches. Explicit `BWAOPT_*` environment values override its defaults. Common settings include `BWA_IO_STOCK=1` for the original I/O pipeline and `BWAOPT_THP=cp` for transparent huge pages on the FM checkpoints where supported. The ordinary pipeline is used for pipes and other non-regular FASTQ inputs. The launcher leaves the experimental `BWAOPT_BSW_REGROUP` setting off by default. Enabling it can change output.

## Prepare a reference

The standard index is enough for alignment. The `prepare` command builds four additional files from an existing index. New bundles use the full-SA backend; existing text-SA bundles remain readable. See [Uncompressed Suffix Array](UNCOMPRESSED_SUFFIX_ARRAY.md) for its memory budget and validation limits.

| File | Purpose |
| --- | --- |
| `reference.full-index` | Packed full SA, two-base rank layout, selected K-mer and internal K10 tables |
| `reference.repeat-prefix` | Capped repeat lengths used during seeding |
| `reference.repeat-prefix.mmap` | Receipt for the annotation produced by the builder |
| `reference.cross-witness` | Binding of the verified indexed text to its FM-index |

```sh
make -j4 CC=gcc-15 CXX=g++-15 sidecars
mkdir -p scratch
./tools/nubwa prepare reference.fa reference-sidecars scratch 60000000000 8
NUBWA_SIDECARS=reference-sidecars ./tools/nubwa mem -t 16 \
    reference.fa reads_R1.fq.gz reads_R2.fq.gz > alignments.sam
```

The arguments after the index prefix are a new output directory, an existing scratch directory, a byte limit for the repeat-prefix spool, and an optional worker count from 1 to 8. The example allows 60 GB of scratch for a GRCh38-sized index. Smaller indexes need less. The builder checks available space before spooling, needs additional room for final sidecars, and publishes the bundle only after all builders succeed. The full-index builder reads legacy checkpoints and stock SA samples while building its packed arrays. `--seed-table-k K` selects K in 1..14, with default 14; a small genome may use 10 or less. Each increment quadruples the table size: K10 is 16 MiB, K14 is 4 GiB. The parameter changes acceleration, not seeding sensitivity. Prepare the sidecars on a machine with enough memory for the index and construction buffers.

Keep the reference index and sidecars immutable while mapping. Sidecars bind to the files they were generated against, including filesystem identity. Rebuild them after replacing or copying the index or sidecar files. An explicitly requested full index with an invalid binding or payload is rejected. Older optional text-SA/repeat mmap paths retain their validated fallback behavior. Linux systems with `MADV_POPULATE_READ` can use the mapped repeat annotation, and others use the copied annotation.

The full backend uses block query encoding for all K8 through K14 widths, including their partial tails, and retains support for K1 through K7. The SMEM kernel port restores P1/P3 SIMD population counts, P2 base specialization, and the P1 singleton shortcut, with inline rank access and corrected directory prefetch. The selected driver removes speculative second-step caches; the extension DP is unchanged. New sidecar version 2 stores internal K10 and terminal rank metadata offline, with v1 compatibility retained. SA bit width is always computed from the actual index, not fixed at 33. See [validation and local simulation results](FULL_INDEX_VALIDATION.md) before interpreting these changes as a throughput improvement.

## SAM compatibility

Compare using the same index, input, BWA-MEM2 version, ISA, thread count, and batch settings. In particular, default batch size varies with `-t`, and insert-size estimation runs per batch. Use the same `-K` if you need to fix batch size. `@PG` embeds the command line. The [stock comparison tool](../bench/README.md) supplies identical command lines and compares every byte, including headers and record order.

Comparisons cover successful runs where stock has defined behavior. The optimized implementation initializes the 16-bit banded extension boundary cell that stock leaves uninitialized. Stock can also overflow internal widths or buffers on extreme inputs. The contents of partial SAM on failed input are unspecified. Keep experimental flags such as `BWAOPT_BSW_REGROUP` off when exact identity is required.

## Recorded performance

The qualified AVX-512BW executable was tested against original BWA-MEM2 2.2.1 at upstream `97978f9` using GRCh38 no-ALT and 3,975,198 HG002 read pairs. Both arms in each crossover used a 16-physical-core mask and default `-K`. All four arms matched all 3,464,245,069 stock SAM bytes, including `@PG`.

| Order | Stock wall | Native8 wall | Paired speedup |
| --- | ---: | ---: | ---: |
| Stock first | 166.94 s | 40.60 s | 4.112× |
| Native8 first | 165.62 s | 41.01 s | 4.039× |
| Median | 166.28 s | 40.805 s | 4.075× |

The same qualified executable passed the 32-thread GRCh38 comparison and an independent chr20-enriched read set of 11,518,296 pairs. At 32 threads with 18 physical cores plus 14 SMT siblings, sampled peak address space was 35.388 GiB. A separate source rebuild passed 45 bounded ISA and dispatcher comparisons and matched the full L/16 SAM in one 43.45 s run. That rebuild's fresh paired speedup remains pending. The [historical reproduction harness](../bench/reproduce/target4/README.md) binds timing results to the executable and original oracle files.
