# NuBWA 1.0.0 versus BWA-MEM2 2.3 and BWA-MEM3 0.18.0

Every run below goes from paired, gzip-compressed FASTQ files to a
coordinate-sorted BAM and its BAI index, on GRCh38 without ALT contigs. NuBWA
is compared with stock BWA-MEM2 2.3 and with BWA-MEM3 0.18.0 in its
BWA-MEM2-compatible mode, each followed by `samtools sort` and
`samtools index`. Every NuBWA BAM had the same records, in the same order, as
stock's.

<!-- BEGIN GENERATED: headline -->
At 32 threads, on 95 whole-genome samples, the NuBWA 1.0.0 code was **5.21x faster than stock BWA-MEM2** by geometric mean (3.58-6.77x) and **1.81x faster than BWA-MEM3** (1.29-3.04x), from paired FASTQ.gz to a sorted, indexed BAM. All 105 NuBWA BAMs (10 samples were run twice) had the same records, in the same order, as stock's. Median peak memory was 78.4 GiB for stock, 69.8 GiB for BWA-MEM3 and 84.5 GiB for NuBWA, whose figure includes about 37 GiB of shared index pages. An earlier build was 4.22x faster than stock and 1.87x faster than BWA-MEM3 on 74 samples at 80 threads.
<!-- END GENERATED: headline -->

## Summary

Speedups are stock (or BWA-MEM3) wall time divided by NuBWA wall time. "Total"
divides the summed wall times; the geometric mean and range are over the
per-sample ratios. Peak memory is defined per benchmark in the method notes;
the two benchmarks measure it differently.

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

The node groups are separate sets of AMD EPYC 9634 nodes with 188 GB of RAM.
The summaries use only samples whose three runs are all valid.

In the 32-thread benchmark, node groups 1 and 2 finished their whole sample
lists. Node group 3 was handed back to its owner after 32 of its 48 samples;
the 16 unfinished samples are not in the tables, and no run of them is used.
Ten samples were run in two node groups. Each run is listed in its node
group's rows. In the "all" summary such a sample counts once: its wall times
are the geometric means of its two runs, so its speedup is the geometric mean
of the two speedups.

Most nodes ran with CPU boost off, at the 2.25 GHz base clock. Two nodes had
boost on when they were checked, one in node group 2 and one in node group 3,
and their rows carry the note "CPU boost on". On the node-group-2 node all
three tools were about 30% faster than on the others, while the speedups
stayed in the same range. Compare speedups across nodes, not absolute times.

Peak memory depends on the sample, not on what else runs on the node: runs
that had the node to themselves reached the same peaks as runs beside another
lane. NuBWA's private memory was 9 to 74 GiB, under 15 GiB in 18 of the 105
runs and 50 GiB or more in 51. Its end-to-end peak, which adds about 37 GiB of
shared index pages, was above 100 GiB in 13 runs (highest 107.2 GiB). Stock's
was above 100 GiB in 5 runs (highest 105.7 GiB) and BWA-MEM3's in none
(highest 94.0 GiB). Each further NuBWA sample on the same node costs only its
private memory.

## Builds

| Tool | Build |
| --- | --- |
| Stock | BWA-MEM2 upstream source at commit 97978f9 (`git describe`: `v2.3-1-g97978f9`; the program reports version 2.2.1), AVX-512BW executable built with GCC 15.2 |
| BWA-MEM3 | version 0.18.0, `--compat=bwa-mem2`, built with GCC 15.2 |
| NuBWA, 32-thread benchmark | the NuBWA 1.0.0 code: the release candidate, AVX-512BW executable with jemalloc, libdeflate, HTSlib and ncbi-vdb |
| NuBWA, 80-thread benchmark and the 30x sample | an earlier internal build (see [From the earlier build to 1.0.0](#from-the-earlier-build-to-100)) |

The 1.0.0 release adds to the release candidate cleanup, built-in defaults
(the executable now turns on by itself the optimizations the launcher used to
switch on) and portability fixes: sidecars bound to the index by content after
a copy or on another node, page cache counted as free under a memory cgroup, a
portable path on AVX-512BW CPUs without VBMI, and publication of files on
network file systems. Its output is identical, and it was not re-timed.

Every NuBWA run used the launcher's defaults with all sidecars prepared: the
full suffix-array image, the exact-read table for the sample's read length,
the FM core sidecar, and the text-SA and repeat-prefix files. The runner
checked each NuBWA log and stopped if any optimization was off. Preparing the
index and the sidecars is not timed; see
[Index and sidecars](04_Index_and_sidecars.md#disk-and-memory).

## Pipelines

| Tool | Command |
| --- | --- |
| Stock | `bwa-mem2 mem -t T -K 160000000 ref R1 R2 \| samtools sort -@ 8 -m 2G`, then `samtools index -@ 8` |
| BWA-MEM3 | `bwa-mem3 mem --compat=bwa-mem2 -t T -K 160000000 ref R1 R2 \| samtools sort -@ 8 -m 2G`, then `samtools index -@ 8` |
| NuBWA | `nubwa run -t T -K 160000000 --ref ref --fq R1 R2 --sort coordinate -o out.bam --tmp DIR`, which sorts in the same process and writes the BAI |

`T` is 32 or 80. The fixed `-K` gives all three tools the same batches, which
identical output needs because insert-size statistics are estimated per
batch.

## 32-thread benchmark (NuBWA 1.0.0 code)

### Method

* **Nodes and CPUs.** Each node ran two lanes side by side, each on its own
  CPU set of 32 physical cores with their SMT siblings, with `-t 32`. All three
  tools of a sample ran pinned to the same lane CPUs; `samtools sort` and
  `samtools index` ran inside the same CPU set. The runner, its memory sampler,
  the page-cache preparation and the identity check ran on separate CPUs.
* **Order.** Each lane took the next sample from a shared queue and ran the
  three tools on it one after another. The tool order rotated from sample to
  sample, so each tool ran next to each other tool in the other lane about
  equally often. Each result records what the other lane ran at the time.
* **Memory guard.** Before each tool, a lane reserved its expected peak memory
  in a shared ledger and waited until all reservations fit the node's memory
  with a margin. Tools that would not fit together therefore ran one after
  the other. NuBWA's shared index files were reserved once per node.
* **Timing.** Wall time of the whole pipeline, from the first command's start
  to the end of `samtools index` (stock, BWA-MEM3) or of `nubwa run`.
* **Memory.** A sampler read `/proc` every second and summed resident memory
  (anonymous, file and shared) over the tool's whole process tree. "Peak
  memory" is the highest such sum: end-to-end memory, including the concurrent
  `samtools sort` for stock and BWA-MEM3. For NuBWA it includes about 37 GiB of
  mapped index files, counted once, which concurrent NuBWA runs on a node
  share. "NuBWA private" is the anonymous part alone, which is what each
  additional concurrent sample costs.
* **Page cache.** Before each NuBWA run, untimed, the sidecar files were read
  into the page cache in 2 MiB pages (`nubwa warm`). All tools read the
  standard index during their timed runs.
* **Identity.** The BAM records of BWA-MEM3 and NuBWA were compared in order
  with stock's (`samtools view` of each BAM into a record comparator).

### Results per sample

Memory columns are peak end-to-end memory. The notes record conditions the
runner detected during a run: "memory reclaim" means the kernel's page
reclaim thread was busy (above 5% CPU) in that share of minutes; "next input
fetched" means the next sample's input was being fetched on the node;
"other users' jobs" means processes of other users ran on the node; "slower node" marks a node whose times were higher for all three
tools (compare ratios, not absolute times); "earlier runner memory estimates"
marks runs made before the memory guard's estimates were rescaled for 32
threads; "CPU boost on" is explained under the summary; "system maintenance
job" means a scheduled system job ran on the node.

<!-- BEGIN GENERATED: bench3-samples -->
| Sample | Node group | FASTQ.gz (GB) | Read length | Stock (s) | BWA-MEM3 (s) | NuBWA (s) | Stock / NuBWA | BWA-MEM3 / NuBWA | Peak memory, stock / BWA-MEM3 / NuBWA (GiB) | NuBWA private (GiB) | Notes |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- |
| ERR1955393 | 1 | 49.0 | 150 | 8,058 | 2,975 | 1,555 | 5.18x | 1.91x | 70.8 / 62.1 / 78.3 | 40.9 |  |
| ERR1955394 | 1 | 38.9 | 150 | 7,726 | 2,659 | 1,486 | 5.20x | 1.79x | 73.9 / 65.5 / 81.0 | 43.7 |  |
| ERR1955395 | 1 | 48.7 | 150 | 9,184 | 3,086 | 1,812 | 5.07x | 1.70x | 74.3 / 63.4 / 79.6 | 42.2 |  |
| ERR1955396 | 1 | 41.9 | 150 | 7,860 | 2,701 | 1,529 | 5.14x | 1.77x | 72.8 / 64.4 / 79.8 | 42.4 |  |
| ERR1955397 | 1 | 43.3 | 150 | 9,167 | 2,901 | 1,796 | 5.10x | 1.62x | 73.5 / 64.2 / 78.0 | 40.7 |  |
| ERR1955398 | 1 | 48.9 | 150 | 8,195 | 2,977 | 1,629 | 5.03x | 1.83x | 65.5 / 57.9 / 72.2 | 34.9 |  |
| ERR1955399 | 1 | 40.0 | 150 | 8,586 | 2,807 | 1,663 | 5.16x | 1.69x | 79.1 / 69.0 / 85.2 | 47.8 |  |
| ERR1955400 | 1 | 42.7 | 150 | 7,291 | 2,651 | 1,383 | 5.27x | 1.92x | 65.1 / 58.2 / 74.7 | 37.3 |  |
| ERR1955401 | 1 | 43.4 | 150 | 9,016 | 2,926 | 1,709 | 5.28x | 1.71x | 70.8 / 63.4 / 78.3 | 41.0 |  |
| ERR1955402 | 1 | 43.8 | 150 | 8,483 | 2,853 | 1,646 | 5.15x | 1.73x | 68.7 / 59.7 / 75.6 | 38.2 |  |
| ERR1955403 | 1 | 50.2 | 150 | 8,916 | 3,091 | 1,810 | 4.92x | 1.71x | 69.2 / 61.6 / 77.6 | 40.2 |  |
| ERR1955404 | 1 | 43.1 | 150 | 7,401 | 2,795 | 1,445 | 5.12x | 1.93x | 77.9 / 70.2 / 85.1 | 47.7 |  |
| ERR1955405 | 1 | 53.8 | 150 | 9,006 | 3,214 | 1,750 | 5.15x | 1.84x | 86.8 / 73.6 / 90.7 | 53.3 |  |
| ERR1955406 | 1 | 44.4 | 150 | 9,264 | 2,868 | 1,733 | 5.35x | 1.66x | 77.3 / 66.3 / 83.3 | 45.9 |  |
| ERR1955407 | 1 | 48.7 | 150 | 9,478 | 3,133 | 1,834 | 5.17x | 1.71x | 78.2 / 65.7 / 82.5 | 45.1 |  |
| ERR1955408 | 1 | 41.6 | 150 | 8,599 | 2,970 | 1,655 | 5.20x | 1.80x | 81.4 / 69.7 / 87.2 | 49.8 |  |
| ERR1955409 | 1 | 43.6 | 150 | 8,515 | 2,813 | 1,614 | 5.27x | 1.74x | 83.3 / 71.1 / 86.9 | 49.5 |  |
| ERR1955410 | 1 | 44.1 | 150 | 7,361 | 2,668 | 1,398 | 5.27x | 1.91x | 70.4 / 62.0 / 78.2 | 40.8 |  |
| ERR1955411 | 1 | 46.2 | 150 | 8,229 | 2,944 | 1,645 | 5.00x | 1.79x | 75.0 / 65.8 / 80.5 | 43.2 |  |
| ERR1955412 | 1 | 43.0 | 150 | 9,350 | 3,002 | 1,818 | 5.14x | 1.65x | 77.4 / 65.9 / 81.0 | 43.7 |  |
| ERR1955414 | 1 | 46.1 | 150 | 7,929 | 2,958 | 1,539 | 5.15x | 1.92x | 75.0 / 65.8 / 82.1 | 44.7 |  |
| ERR1955416 | 1 | 46.5 | 150 | 9,097 | 3,006 | 1,772 | 5.13x | 1.70x | 78.8 / 67.9 / 83.8 | 46.4 |  |
| ERR1955417 | 1 | 42.5 | 150 | 7,476 | 2,677 | 1,468 | 5.09x | 1.82x | 70.9 / 62.1 / 77.3 | 39.9 |  |
| ERR1955419 | 1 | 34.9 | 150 | 7,956 | 2,468 | 1,510 | 5.27x | 1.63x | 74.4 / 63.3 / 80.3 | 42.9 |  |
| ERR1955423 | 1 | 51.4 | 150 | 8,744 | 3,139 | 1,748 | 5.00x | 1.80x | 70.8 / 60.7 / 75.4 | 38.0 |  |
| ERR1955424 | 1 | 45.8 | 150 | 8,989 | 2,898 | 1,704 | 5.27x | 1.70x | 75.4 / 62.9 / 78.8 | 41.4 |  |
| ERR1955425 | 1 | 51.0 | 150 | 8,098 | 3,038 | 1,554 | 5.21x | 1.95x | 71.4 / 60.7 / 77.3 | 39.9 |  |
| ERR1955432 | 1 | 41.4 | 150 | 8,863 | 2,798 | 1,698 | 5.22x | 1.65x | 67.7 / 59.0 / 74.9 | 37.5 |  |
| ERR1955434 | 1 | 50.5 | 150 | 8,585 | 3,033 | 1,696 | 5.06x | 1.79x | 83.0 / 71.7 / 88.3 | 50.9 |  |
| ERR1955437 | 1 | 49.7 | 150 | 9,412 | 3,142 | 1,772 | 5.31x | 1.77x | 78.1 / 69.8 / 84.2 | 46.8 |  |
| ERR3239832 | 1 | 26.4 | 150 | 6,679 | 2,170 | 1,254 | 5.33x | 1.73x | 85.3 / 74.7 / 95.8 | 58.4 |  |
| ERR3988851 | 1 | 26.0 | 150 | 6,358 | 2,089 | 1,171 | 5.43x | 1.78x | 67.1 / 60.5 / 79.9 | 42.6 |  |
| ERR3989262 | 1 | 27.1 | 150 | 6,861 | 2,207 | 1,287 | 5.33x | 1.72x | 84.2 / 75.5 / 97.4 | 60.0 |  |
| SRR10532698 | 1 | 64.6 | 151 | 8,056 | 2,743 | 1,466 | 5.50x | 1.87x | 39.7 / 35.9 / 47.4 | 10.0 |  |
| SRR10532700 | 1 | 63.3 | 151 | 8,041 | 2,708 | 1,449 | 5.55x | 1.87x | 39.8 / 36.7 / 47.5 | 10.1 |  |
| SRR22398680 | 1 | 29.2 | 150 | 5,800 | 1,705 | 1,067 | 5.44x | 1.60x | 39.5 / 35.9 / 46.9 | 9.6 |  |
| SRR22398684 | 1 | 24.6 | 151 | 4,736 | 1,381 | 886 | 5.35x | 1.56x | 39.7 / 35.8 / 41.8 | 9.8 |  |
| SRR22398685 | 1 | 37.9 | 150 | 7,035 | 2,080 | 1,224 | 5.75x | 1.70x | 39.5 / 35.8 / 47.0 | 9.6 |  |
| SRR7205167 | 1 | 35.8 | 151 | 9,885 | 3,310 | 2,030 | 4.87x | 1.63x | 93.3 / 76.1 / 92.9 | 55.6 |  |
| SRR7205169 | 1 | 30.6 | 151 | 9,269 | 3,106 | 1,925 | 4.82x | 1.61x | 100.9 / 92.9 / 105.5 | 68.2 |  |
| SRR7205170 | 1 | 34.8 | 151 | 9,682 | 3,281 | 1,992 | 4.86x | 1.65x | 87.5 / 77.1 / 92.9 | 55.5 |  |
| SRR7205173 | 1 | 29.1 | 151 | 8,407 | 2,863 | 1,650 | 5.10x | 1.74x | 94.2 / 79.3 / 96.9 | 59.6 |  |
| SRR21753323 | 2 | 71.7 | 151 | 10,411 | 3,747 | 2,288 | 4.55x | 1.64x | 86.7 / 75.9 / 91.8 | 54.5 |  |
| SRR21753324 | 2 | 62.7 | 150 | 9,133 | 4,776 | 1,871 | 4.88x | 2.55x | 86.3 / 77.9 / 99.0 | 61.6 |  |
| SRR21753325 | 2 | 60.4 | 150 | 8,462 | 5,371 | 1,737 | 4.87x | 3.09x | 90.1 / 80.2 / 98.5 | 61.2 |  |
| SRR21753326 | 2 | 54.6 | 150 | 5,160 | 1,884 | 1,073 | 4.81x | 1.76x | 95.7 / 82.6 / 102.0 | 64.7 | CPU boost on |
| SRR21753327 | 2 | 20.7 | 150 | 12,935 | 4,490 | 2,716 | 4.76x | 1.65x | 97.9 / 88.6 / 104.5 | 67.1 |  |
| SRR21753328 | 2 | 75.0 | 150 | 12,013 | 4,394 | 2,435 | 4.93x | 1.80x | 95.2 / 81.0 / 99.8 | 62.4 |  |
| SRR21781765 | 2 | 39.6 | 150 | 10,088 | 3,669 | 1,896 | 5.32x | 1.94x | 80.4 / 76.0 / 86.6 | 53.6 |  |
| SRR21781766 | 2 | 36.0 | 87 | 9,114 | 3,325 | 1,689 | 5.40x | 1.97x | 74.0 / 69.8 / 77.6 | 45.8 |  |
| SRR21781767 | 2 | 34.0 | 150 | 9,315 | 3,252 | 1,812 | 5.14x | 1.79x | 81.4 / 74.7 / 90.8 | 53.4 |  |
| SRR21781768 | 2 | 37.2 | 151 | 6,765 | 2,425 | 1,346 | 5.03x | 1.80x | 86.3 / 78.3 / 95.9 | 58.5 | CPU boost on |
| SRR21781769 | 2 | 48.9 | 137 | 11,363 | 4,182 | 2,179 | 5.21x | 1.92x | 78.4 / 68.6 / 79.2 | 47.4 |  |
| SRR21781770 | 2 | 42.7 | 133 | 12,368 | 4,357 | 2,383 | 5.19x | 1.83x | 87.5 / 80.0 / 91.1 | 59.3 |  |
| SRR21781771 | 2 | 45.3 | 149 | 7,097 | 2,646 | 1,324 | 5.36x | 2.00x | 97.0 / 83.9 / 95.6 | 63.7 | CPU boost on |
| SRR21781772 | 2 | 57.9 | 151 | 17,395 | 5,939 | 3,717 | 4.68x | 1.60x | 102.1 / 88.4 / 101.8 | 64.6 |  |
| SRR21781773 | 2 | 27.8 | 150 | 6,767 | 2,480 | 1,243 | 5.44x | 2.00x | 70.4 / 63.6 / 79.2 | 41.9 |  |
| SRR21781774 | 2 | 32.8 | 151 | 6,267 | 2,231 | 1,245 | 5.03x | 1.79x | 94.2 / 83.9 / 99.6 | 62.2 | CPU boost on |
| SRR21781775 | 2 | 36.5 | 150 | 5,698 | 2,143 | 1,059 | 5.38x | 2.02x | 78.7 / 71.4 / 84.5 | 47.1 | CPU boost on |
| SRR21781776 | 2 | 37.4 | 35 | 9,301 | 3,427 | 1,735 | 5.36x | 1.98x | 83.6 / 76.6 / 85.6 | 53.7 |  |
| SRR21781777 | 2 | 38.9 | 35 | 11,423 | 4,086 | 2,243 | 5.09x | 1.82x | 98.4 / 86.1 / 97.3 | 65.4 |  |
| SRR21781778 | 2 | 40.4 | 150 | 11,237 | 3,969 | 2,193 | 5.12x | 1.81x | 85.3 / 73.7 / 92.3 | 55.1 |  |
| SRR21781779 | 2 | 45.3 | 150 | 10,840 | 4,124 | 2,016 | 5.38x | 2.05x | 74.8 / 70.2 / 85.3 | 47.9 |  |
| SRR21781780 | 2 | 40.7 | 150 | 6,125 | 2,283 | 1,179 | 5.19x | 1.94x | 71.6 / 63.8 / 78.2 | 40.8 | CPU boost on |
| SRR21781781 | 2 | 31.2 | 136 | 7,986 | 2,941 | 1,541 | 5.18x | 1.91x | 85.3 / 79.6 / 90.8 | 58.9 |  |
| SRR21781782 | 2 | 48.7 | 150 | 11,493 | 4,384 | 2,170 | 5.30x | 2.02x | 74.3 / 68.6 / 82.0 | 44.6 |  |
| SRR21781783 | 2 | 38.3 | 148 | 12,081 | 4,159 | 2,402 | 5.03x | 1.73x | 104.0 / 94.0 / 105.8 | 73.9 |  |
| SRR21781784 | 2 | 46.2 | 151 | 11,665 | 4,330 | 2,223 | 5.25x | 1.95x | 87.3 / 80.3 / 95.7 | 58.4 |  |
| SRR7205168 | 2 | 27.9 | 151 | 8,248 | 2,748 | 1,655 | 4.98x | 1.66x | 85.1 / 77.8 / 95.0 | 57.7 |  |
| SRR7205171 | 2 | 35.6 | 151 | 9,908 | 3,335 | 2,151 | 4.61x | 1.55x | 94.7 / 88.7 / 101.1 | 63.7 |  |
| SRR7205172 | 2 | 29.1 | 151 | 8,588 | 2,892 | 1,788 | 4.80x | 1.62x | 92.6 / 83.0 / 99.3 | 62.0 |  |
| SRR7205174 | 2 | 34.6 | 151 | 6,905 | 2,307 | 1,453 | 4.75x | 1.59x | 105.7 / 92.3 / 107.2 | 69.9 | CPU boost on |
| SRR7205175 | 2 | 34.8 | 151 | 9,891 | 3,321 | 2,096 | 4.72x | 1.58x | 93.0 / 84.9 / 100.1 | 62.8 |  |
| SRR7205176 | 2 | 34.0 | 151 | 9,729 | 3,219 | 1,975 | 4.93x | 1.63x | 88.1 / 82.4 / 94.3 | 56.9 |  |
| ERR14793906 | 3 | 41.4 | 150 | 9,693 | 3,419 | 1,989 | 4.87x | 1.72x | 82.1 / 74.3 / 88.4 | 51.1 | earlier runner memory estimates; stock: memory reclaim in 2% of minutes; BWA-MEM3: memory reclaim in 4% of minutes; NuBWA: memory reclaim in 6% of minutes; NuBWA: next input fetched meanwhile |
| ERR14800373 | 3 | 45.3 | 150 | 11,604 | 4,031 | 2,463 | 4.71x | 1.64x | 92.7 / 78.5 / 99.1 | 61.8 | earlier runner memory estimates; stock: memory reclaim in 1% of minutes; BWA-MEM3: memory reclaim in 1% of minutes; NuBWA: memory reclaim in 2% of minutes |
| ERR3989265 | 3 | 24.9 | 150 | 4,226 | 1,447 | 816 | 5.18x | 1.77x | 84.3 / 76.6 / 97.7 | 60.3 | stock: memory reclaim in 1% of minutes; NuBWA: next input fetched meanwhile; CPU boost on |
| ERR3989270 | 3 | 24.1 | 150 | 6,346 | 2,164 | 1,219 | 5.21x | 1.78x | 79.8 / 77.3 / 94.5 | 57.1 | stock: memory reclaim in 1% of minutes; stock: other users' jobs on the node; BWA-MEM3: other users' jobs on the node; BWA-MEM3: next input fetched meanwhile; NuBWA: memory reclaim in 5% of minutes; NuBWA: other users' jobs on the node |
| ERR3989272 | 3 | 22.8 | 150 | 3,985 | 1,356 | 771 | 5.17x | 1.76x | 94.5 / 81.7 / 101.0 | 63.7 | CPU boost on |
| ERR3989281 | 3 | 26.1 | 150 | 4,613 | 1,580 | 891 | 5.18x | 1.77x | 85.0 / 76.1 / 97.6 | 60.2 | BWA-MEM3: next input fetched meanwhile; CPU boost on |
| SRR10532700 | 3 | 67.1 | 151 | 8,082 | 2,744 | 1,494 | 5.41x | 1.84x | 39.8 / 36.2 / 47.2 | 9.8 | stock: next input fetched meanwhile |
| SRR11455442 | 3 | 58.4 | 150 | 6,124 | 2,088 | 1,012 | 6.05x | 2.06x | 39.0 / 35.9 / 47.5 | 10.1 | earlier runner memory estimates; stock: memory reclaim in 1% of minutes; BWA-MEM3: memory reclaim in 3% of minutes; BWA-MEM3: next input fetched meanwhile; NuBWA: memory reclaim in 25% of minutes |
| SRR11455443 | 3 | 56.0 | 150 | 7,293 | 2,213 | 1,087 | 6.71x | 2.04x | 39.5 / 36.2 / 47.0 | 9.7 | slower node; stock: memory reclaim in 1% of minutes; BWA-MEM3: memory reclaim in 6% of minutes; BWA-MEM3: system maintenance job on the node; BWA-MEM3: next input fetched meanwhile; NuBWA: memory reclaim in 11% of minutes |
| SRR11458318 | 3 | 61.2 | 151 | 10,090 | 2,948 | 1,491 | 6.77x | 1.98x | 39.1 / 35.5 / 46.5 | 9.2 | slower node; stock: memory reclaim in 2% of minutes |
| SRR21209883 | 3 | 84.8 | 150 | 11,178 | 3,426 | 1,743 | 6.41x | 1.96x | 40.4 / 36.2 / 48.0 | 10.7 | slower node; stock: next input fetched meanwhile |
| SRR21753323 | 3 | 76.1 | 151 | 6,696 | 2,408 | 1,464 | 4.57x | 1.64x | 87.2 / 76.5 / 92.2 | 54.9 | stock: memory reclaim in 2% of minutes; stock: other users' jobs on the node; stock: next input fetched meanwhile; BWA-MEM3: memory reclaim in 5% of minutes; NuBWA: memory reclaim in 8% of minutes; CPU boost on |
| SRR21753324 | 3 | 67.2 | 150 | 9,090 | 4,646 | 1,905 | 4.77x | 2.44x | 85.7 / 79.0 / 98.4 | 61.0 | BWA-MEM3: memory reclaim in 4% of minutes; BWA-MEM3: next input fetched meanwhile; NuBWA: memory reclaim in 9% of minutes |
| SRR21753325 | 3 | 64.7 | 150 | 9,053 | 5,679 | 1,902 | 4.76x | 2.99x | 89.6 / 78.5 / 97.2 | 59.9 | slower node; stock: memory reclaim in 2% of minutes; stock: other users' jobs on the node; stock: next input fetched meanwhile; BWA-MEM3: memory reclaim in 2% of minutes; NuBWA: memory reclaim in 10% of minutes |
| SRR21753326 | 3 | 58.6 | 150 | 7,850 | 2,858 | 1,608 | 4.88x | 1.78x | 95.0 / 82.6 / 102.3 | 65.0 | earlier runner memory estimates; stock: memory reclaim in 2% of minutes; BWA-MEM3: memory reclaim in 2% of minutes; NuBWA: memory reclaim in 12% of minutes |
| SRR21753327 | 3 | 98.0 | 150 | 8,901 | 3,638 | 2,000 | 4.45x | 1.82x | 98.2 / 86.7 / 105.2 | 67.8 | stock: next input fetched meanwhile; CPU boost on |
| SRR21753328 | 3 | 80.7 | 150 | 7,680 | 2,845 | 1,686 | 4.56x | 1.69x | 94.5 / 80.0 / 99.4 | 62.0 | stock: memory reclaim in 2% of minutes; CPU boost on |
| SRR26067913 | 3 | 58.1 | 151 | 7,165 | 2,413 | (1,183, excluded) | n/a | n/a | 39.0 / 36.5 / 46.8 | 9.4 | stock: memory reclaim in 4% of minutes; stock: other users' jobs on the node; BWA-MEM3: memory reclaim in 2% of minutes; BWA-MEM3: other users' jobs on the node; NuBWA: next input fetched meanwhile; NuBWA: excluded |
| SRR26067914 | 3 | 61.7 | 151 | 8,030 | 2,663 | 1,335 | 6.02x | 2.00x | 39.2 / 35.8 / 46.9 | 9.5 | BWA-MEM3: next input fetched meanwhile |
| SRR26067915 | 3 | 57.5 | 151 | 7,043 | 2,418 | 1,150 | 6.13x | 2.10x | 39.0 / 35.6 / 46.9 | 9.5 | stock: other users' jobs on the node; stock: next input fetched meanwhile; BWA-MEM3: memory reclaim in 2% of minutes; NuBWA: memory reclaim in 11% of minutes; NuBWA: other users' jobs on the node |
| SRR26067916 | 3 | 78.7 | 151 | 9,948 | 3,403 | 1,622 | 6.13x | 2.10x | 39.2 / 36.5 / 46.9 | 9.6 |  |
| SRR26092240 | 3 | 44.0 | 151 | 5,508 | 1,913 | 939 | 5.87x | 2.04x | 38.9 / 35.2 / 46.6 | 9.3 |  |
| SRR28809598 | 3 | 60.8 | 150 | 7,173 | 2,376 | 1,137 | 6.31x | 2.09x | 40.0 / 36.8 / 48.2 | 10.8 | earlier runner memory estimates; BWA-MEM3: memory reclaim in 3% of minutes; NuBWA: memory reclaim in 22% of minutes |
| SRR29258667 | 3 | 58.0 | 151 | 12,174 | 4,404 | 3,402 | 3.58x | 1.29x | 41.7 / 37.4 / 48.6 | 11.2 | earlier runner memory estimates; stock: memory reclaim in 1% of minutes; stock: other users' jobs on the node; BWA-MEM3: memory reclaim in 3% of minutes; NuBWA: memory reclaim in 9% of minutes |
| SRR7205167 | 3 | 39.8 | 151 | 9,615 | 3,367 | 1,983 | 4.85x | 1.70x | 91.0 / 76.4 / 93.0 | 55.7 | stock: memory reclaim in 1% of minutes; stock: other users' jobs on the node; NuBWA: memory reclaim in 9% of minutes; NuBWA: other users' jobs on the node |
| SRR7205174 | 3 | 39.6 | 151 | 10,723 | 3,583 | 2,153 | 4.98x | 1.66x | 105.0 / 92.5 / 105.6 | 70.5 | stock: memory reclaim in 2% of minutes; stock: other users' jobs on the node; stock: next input fetched meanwhile; BWA-MEM3: memory reclaim in 2% of minutes; BWA-MEM3: other users' jobs on the node; NuBWA: memory reclaim in 8% of minutes; NuBWA: other users' jobs on the node; NuBWA: next input fetched meanwhile |
| SRR7205175 | 3 | 38.7 | 151 | 9,896 | 3,323 | 2,076 | 4.77x | 1.60x | 93.0 / 85.4 / 100.1 | 62.8 | stock: memory reclaim in 1% of minutes; stock: other users' jobs on the node; BWA-MEM3: memory reclaim in 5% of minutes; BWA-MEM3: other users' jobs on the node; NuBWA: memory reclaim in 26% of minutes; NuBWA: other users' jobs on the node |
| SRR8489951 | 3 | 57.6 | 150 | 6,353 | 2,116 | 1,056 | 6.02x | 2.00x | 39.2 / 35.3 / 47.0 | 9.6 | stock: next input fetched meanwhile |
| SRR9663385 | 3 | 64.4 | 151 | 8,230 | 2,861 | 1,572 | 5.24x | 1.82x | 84.7 / 74.7 / 90.9 | 53.5 | earlier runner memory estimates; NuBWA: memory reclaim in 12% of minutes |
| SRR9663386 | 3 | 84.6 | 151 | 11,582 | 3,967 | 2,404 | 4.82x | 1.65x | 98.4 / 88.0 / 97.3 | 59.9 | stock: next input fetched meanwhile |
| SRR9663387 | 3 | 78.1 | 151 | 8,977 | 3,083 | 1,579 | 5.69x | 1.95x | 39.8 / 36.4 / 47.6 | 10.3 | earlier runner memory estimates; stock: other users' jobs on the node; NuBWA: memory reclaim in 12% of minutes |
| SRR9663389 | 3 | 78.6 | 151 | 9,525 | 3,440 | 1,856 | 5.13x | 1.85x | 93.0 / 79.8 / 97.8 | 60.5 | stock: memory reclaim in 2% of minutes; stock: other users' jobs on the node; BWA-MEM3: memory reclaim in 2% of minutes; NuBWA: memory reclaim in 12% of minutes; NuBWA: next input fetched meanwhile |
<!-- END GENERATED: bench3-samples -->

### Excluded runs

Runs disturbed by other work on the node are excluded from the summaries.
Where the node was still available, the disturbed run was repeated on the
same node, and the repeat is the one shown. When a node ran out of disk space
before a sample's runs were done, all three runs of that sample were repeated
on one node of the same node group. A sample counts only when all three of its
runs are valid.

<!-- BEGIN GENERATED: bench3-excluded -->
- SRR26067913, NuBWA: another job overlapped this run on the node; the node was released before a rerun (row shown, excluded from summaries).
<!-- END GENERATED: bench3-excluded -->

### Time breakdown

The "aligner" time ends when the aligner finished: for stock and BWA-MEM3 when
`bwa-mem2` or `bwa-mem3` exited, for NuBWA the aligner's own reported time.
Both include index loading. The "tail" is the rest of the wall time: for stock
and BWA-MEM3, the rest of `samtools sort` after the aligner's output ended and
`samtools index`; for NuBWA, the final merge, the BAI and publishing the
files. NuBWA sorts while it aligns, so its tail is short.

<!-- BEGIN GENERATED: bench3-breakdown -->
| Sample | Stock aligner (s) | Stock tail (s) | BWA-MEM3 aligner (s) | BWA-MEM3 tail (s) | NuBWA aligner (s) | NuBWA tail (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ERR1955393 | 7,070 | 988 | 1,990 | 985 | 1,387 | 168 |
| ERR1955394 | 6,912 | 814 | 1,851 | 808 | 1,338 | 148 |
| ERR1955395 | 8,187 | 997 | 2,102 | 984 | 1,644 | 168 |
| ERR1955396 | 7,009 | 851 | 1,852 | 849 | 1,383 | 146 |
| ERR1955397 | 8,273 | 894 | 2,018 | 883 | 1,635 | 161 |
| ERR1955398 | 7,241 | 954 | 2,019 | 958 | 1,453 | 176 |
| ERR1955399 | 7,773 | 813 | 1,995 | 812 | 1,519 | 144 |
| ERR1955400 | 6,423 | 868 | 1,782 | 868 | 1,231 | 152 |
| ERR1955401 | 8,114 | 902 | 1,997 | 930 | 1,556 | 153 |
| ERR1955402 | 7,580 | 903 | 1,939 | 914 | 1,479 | 167 |
| ERR1955403 | 7,920 | 996 | 2,098 | 994 | 1,626 | 185 |
| ERR1955404 | 6,522 | 879 | 1,910 | 885 | 1,297 | 148 |
| ERR1955405 | 7,907 | 1,099 | 2,128 | 1,087 | 1,563 | 187 |
| ERR1955406 | 8,358 | 906 | 1,972 | 897 | 1,569 | 163 |
| ERR1955407 | 8,491 | 987 | 2,110 | 1,023 | 1,653 | 181 |
| ERR1955408 | 7,731 | 868 | 2,107 | 863 | 1,502 | 153 |
| ERR1955409 | 7,624 | 891 | 1,905 | 908 | 1,462 | 153 |
| ERR1955410 | 6,452 | 909 | 1,763 | 905 | 1,239 | 159 |
| ERR1955411 | 7,257 | 972 | 1,968 | 976 | 1,472 | 173 |
| ERR1955412 | 8,464 | 886 | 2,124 | 878 | 1,657 | 161 |
| ERR1955414 | 7,005 | 924 | 2,027 | 931 | 1,376 | 164 |
| ERR1955416 | 8,103 | 994 | 2,042 | 964 | 1,599 | 173 |
| ERR1955417 | 6,587 | 889 | 1,814 | 863 | 1,309 | 160 |
| ERR1955419 | 7,241 | 715 | 1,759 | 709 | 1,381 | 129 |
| ERR1955423 | 7,716 | 1,028 | 2,116 | 1,022 | 1,546 | 202 |
| ERR1955424 | 8,041 | 948 | 1,947 | 952 | 1,529 | 175 |
| ERR1955425 | 7,074 | 1,024 | 2,014 | 1,023 | 1,378 | 176 |
| ERR1955432 | 8,019 | 844 | 1,952 | 847 | 1,547 | 151 |
| ERR1955434 | 7,548 | 1,037 | 2,008 | 1,025 | 1,506 | 189 |
| ERR1955437 | 8,375 | 1,037 | 2,064 | 1,078 | 1,588 | 184 |
| ERR3239832 | 6,133 | 546 | 1,611 | 559 | 1,152 | 101 |
| ERR3988851 | 5,818 | 540 | 1,551 | 538 | 1,079 | 92 |
| ERR3989262 | 6,290 | 571 | 1,641 | 567 | 1,192 | 95 |
| SRR10532698 | 7,170 | 886 | 1,857 | 885 | 1,285 | 181 |
| SRR10532700 | 7,152 | 889 | 1,821 | 887 | 1,280 | 169 |
| SRR22398680 | 5,503 | 297 | 1,404 | 300 | 996 | 70 |
| SRR22398684 | 4,486 | 250 | 1,131 | 250 | 827 | 59 |
| SRR22398685 | 6,643 | 392 | 1,694 | 385 | 1,139 | 86 |
| SRR7205167 | 8,903 | 982 | 2,324 | 986 | 1,847 | 183 |
| SRR7205169 | 8,443 | 826 | 2,283 | 824 | 1,774 | 151 |
| SRR7205170 | 8,767 | 915 | 2,365 | 915 | 1,820 | 172 |
| SRR7205173 | 7,626 | 781 | 2,083 | 781 | 1,506 | 144 |
| SRR21753323 | 9,214 | 1,197 | 2,515 | 1,233 | 2,048 | 240 |
| SRR21753324 | 7,943 | 1,190 | 3,583 | 1,193 | 1,647 | 224 |
| SRR21753325 | 7,340 | 1,122 | 4,260 | 1,111 | 1,522 | 215 |
| SRR21753326 | 4,492 | 668 | 1,220 | 664 | 950 | 123 |
| SRR21753327 | 12,178 | 757 | 3,732 | 758 | 2,575 | 141 |
| SRR21753328 | 10,510 | 1,503 | 2,868 | 1,526 | 2,158 | 277 |
| SRR21781765 | 8,845 | 1,243 | 2,418 | 1,252 | 1,686 | 210 |
| SRR21781766 | 7,975 | 1,139 | 2,191 | 1,134 | 1,498 | 191 |
| SRR21781767 | 8,253 | 1,062 | 2,219 | 1,033 | 1,632 | 179 |
| SRR21781768 | 6,026 | 739 | 1,676 | 749 | 1,219 | 127 |
| SRR21781769 | 9,813 | 1,550 | 2,636 | 1,547 | 1,909 | 270 |
| SRR21781770 | 11,004 | 1,364 | 2,994 | 1,362 | 2,147 | 236 |
| SRR21781771 | 6,165 | 932 | 1,736 | 910 | 1,171 | 153 |
| SRR21781772 | 15,668 | 1,727 | 4,199 | 1,740 | 3,419 | 298 |
| SRR21781773 | 5,919 | 848 | 1,638 | 842 | 1,100 | 143 |
| SRR21781774 | 5,599 | 668 | 1,545 | 686 | 1,130 | 115 |
| SRR21781775 | 4,967 | 731 | 1,411 | 732 | 935 | 123 |
| SRR21781776 | 8,128 | 1,173 | 2,255 | 1,172 | 1,548 | 187 |
| SRR21781777 | 10,179 | 1,244 | 2,846 | 1,240 | 2,023 | 220 |
| SRR21781778 | 9,904 | 1,333 | 2,663 | 1,306 | 1,980 | 213 |
| SRR21781779 | 9,398 | 1,442 | 2,679 | 1,445 | 1,767 | 250 |
| SRR21781780 | 5,329 | 796 | 1,493 | 790 | 1,043 | 136 |
| SRR21781781 | 7,023 | 963 | 1,982 | 959 | 1,372 | 169 |
| SRR21781782 | 9,929 | 1,564 | 2,764 | 1,620 | 1,902 | 268 |
| SRR21781783 | 10,862 | 1,219 | 2,944 | 1,214 | 2,194 | 208 |
| SRR21781784 | 10,181 | 1,484 | 2,844 | 1,486 | 1,965 | 257 |
| SRR7205168 | 7,512 | 736 | 2,011 | 737 | 1,520 | 135 |
| SRR7205171 | 8,978 | 930 | 2,400 | 935 | 1,972 | 180 |
| SRR7205172 | 7,822 | 766 | 2,117 | 775 | 1,649 | 139 |
| SRR7205174 | 6,287 | 618 | 1,714 | 593 | 1,341 | 112 |
| SRR7205175 | 8,974 | 917 | 2,404 | 917 | 1,922 | 174 |
| SRR7205176 | 8,850 | 879 | 2,338 | 881 | 1,814 | 161 |
| ERR14793906 | 8,560 | 1,133 | 2,288 | 1,131 | 1,790 | 199 |
| ERR14800373 | 10,347 | 1,257 | 2,773 | 1,257 | 2,242 | 221 |
| ERR3989265 | 3,846 | 380 | 1,066 | 381 | 751 | 65 |
| ERR3989270 | 5,773 | 573 | 1,591 | 573 | 1,114 | 104 |
| ERR3989272 | 3,646 | 339 | 1,021 | 334 | 712 | 59 |
| ERR3989281 | 4,206 | 407 | 1,175 | 404 | 822 | 70 |
| SRR10532700 | 7,181 | 901 | 1,837 | 906 | 1,316 | 178 |
| SRR11455442 | 5,411 | 713 | 1,381 | 707 | 864 | 148 |
| SRR11455443 | 6,586 | 707 | 1,508 | 705 | 944 | 143 |
| SRR11458318 | 9,243 | 847 | 2,100 | 848 | 1,330 | 161 |
| SRR21209883 | 10,079 | 1,099 | 2,326 | 1,100 | 1,517 | 226 |
| SRR21753323 | 5,933 | 763 | 1,657 | 751 | 1,319 | 146 |
| SRR21753324 | 7,911 | 1,179 | 3,473 | 1,173 | 1,677 | 228 |
| SRR21753325 | 7,930 | 1,123 | 4,559 | 1,120 | 1,686 | 217 |
| SRR21753326 | 6,817 | 1,033 | 1,835 | 1,023 | 1,414 | 194 |
| SRR21753327 | 7,791 | 1,110 | 2,520 | 1,117 | 1,782 | 218 |
| SRR21753328 | 6,748 | 932 | 1,924 | 921 | 1,517 | 168 |
| SRR26067914 | 7,196 | 834 | 1,830 | 833 | 1,173 | 161 |
| SRR26067915 | 6,275 | 768 | 1,650 | 769 | 999 | 151 |
| SRR26067916 | 8,895 | 1,053 | 2,325 | 1,078 | 1,412 | 210 |
| SRR26092240 | 4,841 | 667 | 1,246 | 667 | 810 | 129 |
| SRR28809598 | 6,414 | 759 | 1,619 | 757 | 984 | 152 |
| SRR29258667 | 11,254 | 920 | 3,485 | 920 | 3,211 | 191 |
| SRR7205167 | 8,666 | 949 | 2,419 | 948 | 1,807 | 176 |
| SRR7205174 | 9,774 | 949 | 2,594 | 989 | 1,981 | 172 |
| SRR7205175 | 8,980 | 916 | 2,406 | 917 | 1,921 | 155 |
| SRR8489951 | 5,653 | 700 | 1,417 | 699 | 915 | 140 |
| SRR9663385 | 7,191 | 1,039 | 1,823 | 1,038 | 1,376 | 196 |
| SRR9663386 | 10,229 | 1,353 | 2,623 | 1,345 | 2,145 | 259 |
| SRR9663387 | 7,947 | 1,030 | 2,059 | 1,024 | 1,372 | 207 |
| SRR9663389 | 8,237 | 1,288 | 2,159 | 1,281 | 1,620 | 236 |

Median share of wall time spent after the aligner finished: stock 10.9%, BWA-MEM3 31.8%, NuBWA 10.2%.
<!-- END GENERATED: bench3-breakdown -->

## 80-thread benchmark (earlier build)

### Method

* **Nodes and CPUs.** Seven nodes (four in node group 1, three in node group
  2), each running one sample at a time with `-t 80` on CPUs 0–79, one thread
  per physical core.
* **Order.** On each node, the three pipelines of a sample ran one after
  another.
* **Timing.** Wall time of the whole pipeline.
* **Memory.** Peak RSS is the largest `/usr/bin/time` maximum resident set
  size over a tool's steps (aligner, sort or index), not their sum. For NuBWA
  it includes the mapped index files.
* **Identity.** As in the 32-thread benchmark. All 74 samples matched.

At 80 threads the earlier build spent 14,000–50,000 s of system time per
sample on node group 1, traced to a single lock around the exact-read table's
read store. NuBWA 1.0.0 shards that store (see
[From the earlier build to 1.0.0](#from-the-earlier-build-to-100)).

<!-- BEGIN GENERATED: bench1-samples -->
| Sample | Node group | Stock (s) | BWA-MEM3 (s) | NuBWA (s) | Stock / NuBWA | BWA-MEM3 / NuBWA | Peak RSS, stock / BWA-MEM3 / NuBWA (GiB) | Identical |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| ERR1955393 | 1 | 4,737 | 2,184 | 1,354 | 3.50x | 1.61x | 63.2 / 57.9 / 104.4 | yes |
| ERR1955394 | 1 | 4,454 | 1,936 | 1,390 | 3.20x | 1.39x | 65.9 / 60.9 / 104.0 | yes |
| ERR1955395 | 1 | 5,122 | 2,232 | 1,388 | 3.69x | 1.61x | 65.7 / 58.3 / 97.8 | yes |
| ERR1955396 | 1 | 4,454 | 1,967 | 1,251 | 3.56x | 1.57x | 65.1 / 61.2 / 98.5 | yes |
| ERR1955397 | 1 | 4,978 | 2,051 | 1,321 | 3.77x | 1.55x | 64.8 / 57.8 / 98.2 | yes |
| ERR1955398 | 1 | 4,715 | 2,132 | 1,137 | 4.15x | 1.88x | 58.1 / 52.9 / 97.1 | yes |
| ERR1955399 | 1 | 4,712 | 1,956 | 1,362 | 3.46x | 1.44x | 71.7 / 63.1 / 103.1 | yes |
| ERR1955400 | 1 | 4,281 | 1,936 | 1,220 | 3.51x | 1.59x | 56.6 / 54.9 / 89.7 | yes |
| ERR1955401 | 1 | 4,939 | 2,070 | 1,375 | 3.59x | 1.51x | 62.6 / 58.6 / 99.6 | yes |
| ERR1955402 | 1 | 4,756 | 2,069 | 1,362 | 3.49x | 1.52x | 60.2 / 54.6 / 99.1 | yes |
| ERR1955403 | 1 | 5,021 | 2,240 | 1,299 | 3.87x | 1.72x | 60.5 / 56.9 / 102.9 | yes |
| ERR1955404 | 1 | 4,325 | 1,967 | 1,294 | 3.34x | 1.52x | 74.4 / 71.1 / 111.7 | yes |
| ERR1955405 | 1 | 5,241 | 2,399 | 1,347 | 3.89x | 1.78x | 80.5 / 69.7 / 104.5 | yes |
| ERR1955406 | 1 | 5,036 | 2,085 | 1,287 | 3.91x | 1.62x | 70.9 / 61.2 / 99.9 | yes |
| ERR1955407 | 1 | 5,228 | 2,229 | 1,356 | 3.86x | 1.64x | 68.9 / 60.4 / 106.6 | yes |
| ERR1955408 | 1 | 4,830 | 2,019 | 1,427 | 3.38x | 1.41x | 72.9 / 64.5 / 107.3 | yes |
| ERR1955409 | 1 | 4,792 | 2,040 | 1,345 | 3.56x | 1.52x | 75.6 / 66.0 / 108.7 | yes |
| ERR1955410 | 1 | 4,415 | 2,010 | 1,280 | 3.45x | 1.57x | 62.0 / 57.3 / 100.3 | yes |
| ERR1955411 | 1 | 4,633 | 2,081 | 1,160 | 3.99x | 1.79x | 66.1 / 61.1 / 100.9 | yes |
| ERR1955412 | 1 | 5,069 | 2,071 | 1,325 | 3.83x | 1.56x | 68.8 / 62.6 / 102.6 | yes |
| ERR1955414 | 1 | 4,564 | 2,074 | 1,167 | 3.91x | 1.78x | 66.9 / 61.0 / 101.4 | yes |
| ERR1955416 | 1 | 5,041 | 2,162 | 1,418 | 3.56x | 1.52x | 69.5 / 63.8 / 107.5 | yes |
| ERR1955417 | 1 | 4,337 | 1,961 | 1,266 | 3.43x | 1.55x | 62.9 / 56.7 / 97.6 | yes |
| ERR1955419 | 1 | 4,258 | 1,709 | 1,190 | 3.58x | 1.44x | 65.2 / 58.8 / 106.0 | yes |
| ERR1955423 | 1 | 4,976 | 2,266 | 1,130 | 4.40x | 2.01x | 62.3 / 56.8 / 95.2 | yes |
| ERR1955424 | 1 | 5,024 | 2,120 | 1,334 | 3.77x | 1.59x | 67.1 / 57.6 / 103.2 | yes |
| ERR1955425 | 1 | 4,776 | 2,206 | 1,182 | 4.04x | 1.87x | 64.3 / 56.7 / 100.7 | yes |
| ERR1955432 | 1 | 4,845 | 1,997 | 1,332 | 3.64x | 1.50x | 59.6 / 53.7 / 94.0 | yes |
| ERR1955434 | 1 | 4,945 | 2,267 | 1,269 | 3.90x | 1.79x | 76.2 / 66.8 / 115.4 | yes |
| ERR1955437 | 1 | 5,284 | 2,277 | 1,382 | 3.82x | 1.65x | 70.6 / 65.3 / 110.0 | yes |
| ERR3239832 | 1 | 3,744 | 1,459 | 1,221 | 3.07x | 1.19x | 76.9 / 70.8 / 119.0 | yes |
| ERR3988851 | 1 | 3,630 | 1,449 | 1,180 | 3.08x | 1.23x | 59.6 / 58.0 / 102.8 | yes |
| ERR3989262 | 1 | 3,876 | 1,530 | 1,229 | 3.15x | 1.24x | 77.2 / 73.1 / 125.6 | yes |
| SRR10532698 | 1 | 4,219 | 2,061 | 873 | 4.83x | 2.36x | 24.8 / 24.0 / 68.2 | yes |
| SRR10532700 | 1 | 4,166 | 2,037 | 849 | 4.91x | 2.40x | 25.0 / 24.5 / 68.0 | yes |
| SRR22398680 | 1 | 2,691 | 1,032 | 561 | 4.80x | 1.84x | 24.4 / 25.9 / 67.6 | yes |
| SRR22398684 | 1 | 2,255 | 888 | 440 | 5.12x | 2.02x | 24.3 / 25.5 / 62.1 | yes |
| SRR22398685 | 1 | 3,355 | 1,362 | 870 | 3.86x | 1.57x | 24.4 / 25.4 / 67.4 | yes |
| SRR7205167 | 1 | 5,220 | 2,202 | 1,080 | 4.83x | 2.04x | 85.4 / 83.8 / 108.6 | yes |
| SRR7205169 | 1 | 5,068 | 2,075 | 1,263 | 4.01x | 1.64x | 104.4 / 98.0 / 134.9 | yes |
| SRR7205170 | 1 | 5,249 | 2,189 | 1,083 | 4.85x | 2.02x | 83.4 / 90.1 / 124.3 | yes |
| SRR7205173 | 1 | 4,640 | 1,929 | 1,138 | 4.08x | 1.70x | 85.7 / 84.6 / 124.6 | yes |
| SRR21753323 | 2 | 4,359 | 2,018 | 1,140 | 3.82x | 1.77x | 79.4 / 83.9 / 112.5 | yes |
| SRR21753324 | 2 | 5,563 | 4,089 | 1,696 | 3.28x | 2.41x | 78.8 / 97.5 / 119.5 | yes |
| SRR21753325 | 2 | 5,114 | 4,732 | 1,561 | 3.28x | 3.03x | 82.7 / 85.0 / 121.6 | yes |
| SRR21753326 | 2 | 3,478 | 1,665 | 1,171 | 2.97x | 1.42x | 85.1 / 84.8 / 125.4 | yes |
| SRR21753327 | 2 | 6,982 | 3,050 | 2,446 | 2.85x | 1.25x | 97.6 / 96.5 / 129.7 | yes |
| SRR21753328 | 2 | 7,025 | 3,350 | 2,145 | 3.28x | 1.56x | 86.2 / 84.6 / 120.3 | yes |
| SRR21781765 | 2 | 5,828 | 2,637 | 1,070 | 5.45x | 2.46x | 69.9 / 85.4 / 117.6 | yes |
| SRR21781766 | 2 | 5,376 | 2,416 | 868 | 6.19x | 2.78x | 65.4 / 66.3 / 96.0 | yes |
| SRR21781767 | 2 | 5,147 | 2,266 | 928 | 5.55x | 2.44x | 70.6 / 71.5 / 101.5 | yes |
| SRR21781768 | 2 | 4,284 | 1,894 | 873 | 4.91x | 2.17x | 75.9 / 77.9 / 123.2 | yes |
| SRR21781769 | 2 | 6,582 | 3,022 | 1,062 | 6.20x | 2.85x | 65.9 / 65.5 / 106.9 | yes |
| SRR21781770 | 2 | 7,003 | 3,038 | 1,196 | 5.86x | 2.54x | 82.0 / 78.2 / 112.2 | yes |
| SRR21781771 | 2 | 4,695 | 2,166 | 874 | 5.37x | 2.48x | 86.7 / 80.2 / 111.3 | yes |
| SRR21781772 | 2 | 9,188 | 3,894 | 1,695 | 5.42x | 2.30x | 93.4 / 93.2 / 122.7 | yes |
| SRR21781773 | 2 | 3,975 | 1,802 | 708 | 5.61x | 2.55x | 58.9 / 59.3 / 100.3 | yes |
| SRR21781774 | 2 | 3,962 | 1,718 | 794 | 4.99x | 2.16x | 84.1 / 83.0 / 120.9 | yes |
| SRR21781775 | 2 | 3,745 | 1,723 | 746 | 5.02x | 2.31x | 68.8 / 66.5 / 107.7 | yes |
| SRR21781776 | 2 | 5,528 | 2,525 | 918 | 6.02x | 2.75x | 75.3 / 75.2 / 94.2 | yes |
| SRR21781777 | 2 | 6,548 | 2,827 | 1,088 | 6.02x | 2.60x | 87.2 / 82.4 / 112.0 | yes |
| SRR21781778 | 2 | 6,209 | 2,759 | 1,118 | 5.55x | 2.47x | 74.5 / 69.8 / 108.2 | yes |
| SRR21781779 | 2 | 6,561 | 2,998 | 1,165 | 5.63x | 2.57x | 65.0 / 66.8 / 106.9 | yes |
| SRR21781780 | 2 | 4,059 | 1,864 | 788 | 5.15x | 2.37x | 59.9 / 59.2 / 103.7 | yes |
| SRR21781781 | 2 | 3,413 | 1,525 | 625 | 5.46x | 2.44x | 75.7 / 74.1 / 107.8 | yes |
| SRR21781782 | 2 | 6,802 | 3,161 | 1,146 | 5.94x | 2.76x | 64.2 / 67.7 / 104.8 | yes |
| SRR21781783 | 2 | 6,578 | 2,788 | 1,182 | 5.57x | 2.36x | 102.2 / 96.1 / 136.0 | yes |
| SRR21781784 | 2 | 5,069 | 2,296 | 959 | 5.29x | 2.39x | 77.0 / 74.5 / 110.6 | yes |
| SRR7205168 | 2 | 4,540 | 1,850 | 1,075 | 4.22x | 1.72x | 76.1 / 73.9 / 116.5 | yes |
| SRR7205171 | 2 | 5,304 | 2,202 | 1,078 | 4.92x | 2.04x | 92.0 / 102.6 / 131.9 | yes |
| SRR7205172 | 2 | 4,707 | 1,922 | 1,108 | 4.25x | 1.73x | 89.9 / 86.4 / 132.3 | yes |
| SRR7205174 | 2 | 4,237 | 1,771 | 1,165 | 3.64x | 1.52x | 101.6 / 94.9 / 128.9 | yes |
| SRR7205175 | 2 | 5,323 | 2,188 | 1,101 | 4.83x | 1.99x | 91.7 / 89.3 / 134.9 | yes |
| SRR7205176 | 2 | 5,205 | 2,125 | 1,069 | 4.87x | 1.99x | 79.1 / 98.7 / 115.0 | yes |
<!-- END GENERATED: bench1-samples -->

## Full 30x HG002 sample

One host with an AMD EPYC 9634, 32 physical cores without SMT siblings, HG002
NovaSeq PCR-free 2x151 bp reads (415,086,209 pairs), the earlier internal
build. Both pipelines start from FASTQ.gz files.

| Pipeline | Threads | Wall (s) | Peak RSS (GiB) | Output |
| --- | ---: | ---: | --- | --- |
| Stock: `bwa-mem2 mem -t 32 -K 160000000`, `samtools sort -@ 3 -m 2G`, `samtools index` | 32 | 11,345.29 | 21.1 (aligner), 6.8 (sort) | reference |
| NuBWA: `nubwa run -t 32 -K 160000000 --sort coordinate` | 32 | **1,693.01 (6.70x)** | 64.4 | all 835,260,581 records identical in order; BAI equal to `samtools index` |
| NuBWA, 16 threads | 16 | 3,239.46 | 62.4 | the same |

* NuBWA's peak RSS includes the pages of the mapped 36 GB suffix-array image.
  The run was capped at 51 GiB by its memory cgroup and was not killed: the
  image's page cache is shared and read-only and is not all charged to the run.
* 32 threads were 1.91 times faster than 16. The 16-thread run used an earlier
  final merge limited to 15 coordinate ranges.
* The stock result was confirmed by a second stock run.

## From the earlier build to 1.0.0

The 30x sample and the 80-thread benchmark used an earlier internal build.
NuBWA 1.0.0 adds a sharded exact-read table store, a lower sort-arena ceiling,
faster sorting and merging, the FM core sidecar with shared huge-page index
files, and a faster table builder.

**Comparison on one host**, 32 threads, launcher defaults with every
optimization on. The two builds alternated; before each run the page cache was
dropped and memory compacted, and each build's index files were then read back
into the page cache. Records were identical in every run.

| Workload | Earlier build | NuBWA 1.0.0 code | Change |
| --- | ---: | ---: | ---: |
| Small set, wall (two runs) | 15.46 s, 15.25 s | 13.67 s, 13.63 s | −11% |
| chr1+2 subset (68.5 million reads), wall (two runs) | 348 s, 339 s | 318 s, 317 s | −7.6% |
| chr1+2 subset, system time | about 286 s | about 92 s | −68% |
| Private memory per sample | 31.5 GiB | 8.3 GiB | −23.2 GiB |
| Shared index pages | 30.7 GiB | 37.2 GiB | +6.5 GiB |
| End-to-end memory, one sample | 62.1 GiB | 45.4 GiB | −16.7 GiB |
| End-to-end memory, N samples on one host | 30.7 + 31.5·N GiB | 37.2 + 8.3·N GiB | lower for every N |

On a host whose free memory is fragmented page cache, both builds slow down
sharply because huge-page faults pay for memory compaction; the earlier build
suffers more because it copies its index into private huge pages. The
comparison above was taken after compaction for that reason.

**Twelve samples at 80 threads** on node group 1, three per node, the earlier
build against an intermediate build with the sharded table store and the
8 GiB sort-arena ceiling, alternating:

| | Earlier build | Intermediate build |
| --- | ---: | ---: |
| Total wall | 15,003 s | **11,049 s (1.36x; 1.04–1.81x per sample)** |
| System time per sample | 14,271–50,266 s | 2,096–5,734 s |
| Peak RSS per sample | 92.7–128.3 GiB | 80.3–121.5 GiB |
| Records | | identical on all 12 |

On the same 12 samples the 80-thread benchmark measured stock at 57,122 s and
BWA-MEM3 at 24,648 s, so the intermediate build was 5.17 times faster than
stock and 2.23 times faster than BWA-MEM3 there.

## Limits of these measurements

* One processor model (AMD EPYC 9634) and local storage.
* Node groups differ in hardware details and background load; compare ratios
  within a node group rather than absolute times across groups.
* Each sample contributes one run per tool and thread count; there are no
  repeats. The notes column records the disturbances the runner detected.
* NuBWA's memory includes the shared index files. A single run on a dedicated
  machine needs that memory; several concurrent runs share it.
* The 30x sample and the 80-thread benchmark used an earlier build; the
  32-thread benchmark used the 1.0.0 code.
