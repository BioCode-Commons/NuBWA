# NuBWA benchmarks

## NuBWA versus BWA-MEM2 2.3 and BWA-MEM3 0.18.0

Every run goes from paired FASTQ.gz files to a coordinate-sorted, indexed BAM
on GRCh38 without ALT contigs. Stock BWA-MEM2 and BWA-MEM3 (in its
BWA-MEM2-compatible mode) are followed by `samtools sort -@ 8 -m 2G` and
`samtools index`; NuBWA's `nubwa run` sorts in the same process and writes the
BAI. All tools used the same `-t`, `-K 160000000` and the same CPUs within
each sample, on AMD EPYC 9634 nodes with 188 GB RAM. Every NuBWA BAM had the
same records, in the same order, as stock's.

<!-- BEGIN GENERATED: headline -->
At 32 threads, on 95 whole-genome samples, the NuBWA 1.0.0 code was **5.21x faster than stock BWA-MEM2** by geometric mean (3.58-6.77x) and **1.81x faster than BWA-MEM3** (1.29-3.04x), from paired FASTQ.gz to a sorted, indexed BAM. All 105 NuBWA BAMs (10 samples were run twice) had the same records, in the same order, as stock's. Median peak memory was 78.4 GiB for stock, 69.8 GiB for BWA-MEM3 and 84.5 GiB for NuBWA, whose figure includes about 37 GiB of shared index pages. An earlier build was 4.22x faster than stock and 1.87x faster than BWA-MEM3 on 74 samples at 80 threads.
<!-- END GENERATED: headline -->

<!-- BEGIN GENERATED: summary -->
| Benchmark | Node group | Samples | Stock total (s) | BWA-MEM3 total (s) | NuBWA total (s) | Stock / NuBWA: total, geometric mean (range) | BWA-MEM3 / NuBWA: total, geometric mean (range) | Median peak memory, stock / BWA-MEM3 / NuBWA (GiB) | Records identical to stock |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- | --- | --- |
| 32 threads, NuBWA 1.0.0 code | node group 1 | 42 | 345,644 | 116,833 | 66,773 | 5.18x, 5.19x (4.82-5.75x) | 1.75x, 1.75x (1.56-1.95x) | 74.4 / 64.3 / 80.1 | 42 of 42 |
| 32 threads, NuBWA 1.0.0 code | node group 2 | 32 | 305,772 | 112,837 | 60,832 | 5.03x, 5.05x (4.55-5.44x) | 1.85x, 1.86x (1.55-3.09x) | 87.0 / 79.8 / 95.3 | 32 of 32 |
| 32 threads, NuBWA 1.0.0 code | node group 3 | 31 | 257,281 | 92,408 | 49,803 | 5.17x, 5.28x (3.58-6.77x) | 1.86x, 1.87x (1.29-2.99x) | 84.3 / 76.1 / 92.2 | 31 of 31 |
| 32 threads, NuBWA 1.0.0 code | all | 95 | 817,496 | 286,076 | 158,527 | 5.16x, 5.21x (3.58-6.77x) | 1.80x, 1.81x (1.29-3.04x) | 78.4 / 69.8 / 84.5 | 95 of 95 |
| 80 threads, earlier build | node group 1 | 42 | 191,901 | 82,926 | 50,737 | 3.78x, 3.82x (3.07-5.12x) | 1.63x, 1.64x (1.19-2.40x) | 65.8 / 59.6 / 102.7 | 42 of 42 |
| 80 threads, earlier build | node group 2 | 32 | 172,389 | 80,281 | 36,558 | 4.72x, 4.81x (2.85-6.20x) | 2.20x, 2.21x (1.25-3.03x) | 78.9 / 81.3 / 113.8 | 32 of 32 |
| 80 threads, earlier build | all | 74 | 364,290 | 163,207 | 87,295 | 4.17x, 4.22x (2.85-6.20x) | 1.87x, 1.87x (1.19-3.03x) | 70.6 / 66.4 / 106.9 | 74 of 74 |
<!-- END GENERATED: summary -->

Peak memory at 32 threads is the end-to-end resident memory of each tool's
process tree, sampled every second; NuBWA's includes about 37 GiB of mapped
index files that concurrent runs on a host share. At 80 threads it is the
largest `/usr/bin/time` maximum RSS among a pipeline's steps. NuBWA needs more
memory than stock for one sample at a time.

## Full 30x HG002 sample

On one AMD EPYC 9634 host with 32 physical cores, an earlier internal build of
NuBWA aligned and sorted a full 30x HG002 sample (415,086,209 read pairs) in
1,693.01 s, against 11,345.29 s for stock BWA-MEM2, `samtools sort` and
`samtools index` (6.70x). All 835,260,581 BAM records matched stock in order,
and the BAI matched `samtools index`. The NuBWA 1.0.0 code was then 7.6% to 11%
faster than that build on smaller sets and used 16.7 GiB less end-to-end
memory for one sample; it was not re-timed on the 30x sample.

See the [full benchmark report](docs/08_Benchmark.md) for methods, per-sample
results, the time spent after alignment, excluded runs and memory.
