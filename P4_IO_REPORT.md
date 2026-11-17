# P4 / B10: pipelined I/O (branch p4-io)

## Design
Stock: one I/O thread did read+parse (step 0) and SAM write+free (step 2) serially; compute was step 1.
New (`src/pipeio.cpp`, hook in `process()` in fastmap.cpp, `bseq_read_one()` in bwa.cpp):
- One parser thread per input file: inflate (zlib via the existing gzFile), kseq parse, per-read copy. It feeds a bounded block queue (6 blocks x 2048 reads).
- One batcher thread pulls R1/R2 records and builds batches with exactly the `bseq_read_orig` rules: size counts l_seq, break when `size >= task_size && (n&1)==0`, id = index in batch, the "file has fewer sequences" handling, and `-C` comment handling. Batch boundaries, ids and per-batch insert-size estimation are therefore unchanged.
- The calling thread runs the unchanged compute step (`kt_pipeline` step 1, incl. SMARTPE for `-p`).
- One writer thread copies SAM strings into an 8 MB buffer and `fwrite`s it, then frees the batch (off the compute path).
- Memory bound: a token counter allows at most 3 live batches (read N+1, compute N, write N-1), the same as stock.
- Stock behaviour kept for stdin (`-` as input), for `-1` (no_mt_io), and with `BWA_IO_STOCK=1`.
- Inflate and parse run in the same thread per file; measured on one core: inflate 5.4 s, parse +2.2 s, strdup ~0 per L file. Parallelising R1/R2 is enough (about 12 to 18 s per file thread, far below the compute time), so libdeflate and a separate inflate thread were not needed. Single-file `-p` input uses one parser thread (about 2x the per-file time, still below the ~30 s compute target).
- Debug-only: `BWAOPT_SKIP_COMPUTE=1` aligns nothing and prints unmapped records, for measuring the I/O ceiling. A `[P4-IO]` summary is printed to stderr.
- Only stderr differs from stock: the "file has fewer sequences" warning is printed once instead of several times.

## Identity (all with bench/cmp_strict.sh, byte-for-byte except @PG, order-sensitive)
Small genome (chr21 index, 20k-pair subset of S; stock vs new on the same index), 3 thread counts (1, 8, 16) x 3 K values (-K 100000000, default, -K 300001 for many batches) = 81 comparisons, all STRICT_IDENTICAL:
paired gz, paired plain FASTQ, paired gz with -C, paired odd count (3001 pairs), SE plain, SE odd (1537 reads), SE gz, interleaved -p, interleaved -p -C.
Edge cases (t=4): empty SE, empty PE, R2 shorter than R1, R1 shorter than R2, one file empty, stdin (stock path), BWA_IO_STOCK=1: all STRICT_IDENTICAL.

GRCh38 L (3.98M pairs):
| Run | vs golden | result |
|---|---|---|
| 16T -K 1e8 | bench/golden/K1e8/L.sam | STRICT_IDENTICAL |
| 32T -K 1e8 | bench/golden/K1e8/L.sam | STRICT_IDENTICAL |
| 32T default K | bench/golden/defK/L.t32.sam | STRICT_IDENTICAL |
| 16T default K | bench/golden/defK/L.t16.sam | STRICT_IDENTICAL |

## Timings (single run each; stock medians: 16T wall 169.69 / PROCESS 155.73; 32T wall 107.97 / PROCESS 93.78)
| Run | wall | PROCESS | RSS GiB | pool wait on reader | parser R1/R2 busy | batcher service | writer service (write+free) |
|---|---|---|---|---|---|---|---|
| 16T -K 1e8 | 165.87 | 151.37 | 18.94 | 0.91 s (0.6%) | 13.1 / 14.3 | 0.49 | 7.72 (1.73+5.99) |
| 32T -K 1e8 | 108.05 | 93.59 | 19.18 | 0.91 s (1.0%) | 18.1 / 15.8 | 0.58 | 7.95 (2.13+5.82) |
| 16T default K | 164.69 | 150.20 | 19.4 | 1.46 s (1.0%) | 12.8 / 14.2 | 0.59 | 10.65 |
| 32T default K | 110.71 | 96.44 | 23.4 | 2.88 s (3.0%) | 15.8 / 16.5 | 0.86 | 12.27 |

(RSS in the 32T default-K row: harness reported 24.47 GB = 22.8 GiB; 16T default 20.35 GB = 18.95 GiB.) The pool waits only for the first batch (about 0.9 s at -K 1e8; 0.7 s/batch at default K 32T, where a batch is 320 Mbp, but total 3%). Wall is unchanged versus stock because compute dominates; the gain is removing the I/O ceiling.

## I/O-only ceiling (BWAOPT_SKIP_COMPUTE=1, 32T, -K 1e8, full L)
PROCESS 12.34 s (wall 26.8 s including 11 s index load), RSS 16.6 GiB. The limit is each parser thread (11.7 s per file); the writer takes 8.2 s (7.2 s of it is free()), compute thread busy 3.8 s of fake SAM formatting.
Stock 32T PROCESS is 93.78 s, so the pipeline sustains about 7.6x stock throughput, i.e. >= 3x (needs compute <= ~31 s to stay hidden; I/O needs ~12 s, so I/O is not the bottleneck until compute is ~7x faster). Pool wait per batch in this setting is 0.64 s, all of it waiting on the parsers; at 3x faster compute (about 31 s for 13 batches = 2.4 s/batch) the parsers (0.9 s/batch) stay ahead.

## Notes / residual
- The writer's free() (about 6 to 7 s) is now the largest writer cost; it is off the critical path, and a second free thread or arena reuse could shrink it (B4/B9 territory).
- Compile on gcc-15 gives `bwa-mem2` (arch=avx512 build); heavy runs used a copy named bwa-mem2.avx512bw.
