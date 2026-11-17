# P4 / B10: pipelined I/O (branch p4-io)

## Design
Stock: one I/O thread did read+parse (step 0) and SAM write+free (step 2) serially; compute was step 1.
New (`src/pipeio.cpp`, hook in `process()` in fastmap.cpp, `bseq_read_one()` in bwa.cpp):
- One parser thread per input file: inflate (zlib via the existing gzFile), kseq parse, per-read copy. It feeds a bounded block queue (6 blocks x 2048 reads).
- One batcher thread pulls R1/R2 records and builds batches with exactly the `bseq_read_orig` rules: size counts l_seq, break when `size >= task_size && (n&1)==0`, id = index in batch, the "file has fewer sequences" handling, and `-C` comment handling. Batch boundaries, ids and per-batch insert-size estimation are therefore unchanged.
- The calling thread runs the unchanged compute step (`kt_pipeline` step 1, incl. SMARTPE for `-p`).
- One writer thread copies SAM strings into an 8 MB buffer and `fwrite`s it, then frees the batch (off the compute path).
- Memory bound: a token counter allows at most 3 live batches (read N+1, compute N, write N-1), as in stock. On top of that each parser holds a bounded read-ahead: blocks are published at 2048 events or 64 MiB, at most 6 blocks / 192 MiB queued per stream, plus one block being built and one being consumed, so at most about 320 MiB per input file. The earlier statement "same as stock" applied only to batches; the read-ahead is extra, and bounded by bytes, not read count. Batch (-K) boundaries are unaffected.
- Events: parsers emit explicit events (record or negative kseq_read result: -2 malformed, -1 EOF) and keep parsing after -2. The batcher follows the control flow of `bseq_read_orig` exactly: a negative result ends the batch, the next batch resumes at the next header, for PE the consumed mate and the discarded R1 record are the same, and the "size == 0" mate probe is reproduced. Stock runs two pipeline workers and each empty read result (seqs == 0, e.g. malformed record first in a batch) retires one worker; the pipeline ends after the second empty result. The batcher reproduces this (this was found by the regression tests).
- Cancellation: when the batcher finishes (including unequal mate counts) it cancels both streams; blocked producers wake (close/cancel wake both condition variables), drop their block, and all unconsumed records and blocks are freed after the join.
- Startup: all threads are created behind a gate before any input is consumed; if any pthread_create fails the gate aborts, started threads are joined and `pipeio_run` returns non-zero, and fastmap then runs the stock pipeline on the untouched input.
- Fallback: decided with fstat on the opened descriptors; any non-regular input (stdin pipe, FIFO, /dev/stdin pipe, process substitution, kopen command pipe) uses the stock pipeline. A regular file redirected to stdin uses the new path (identical output).
- BWAOPT_SKIP_COMPUTE exists only in a `-DBWAOPT_MEASURE` build (`make CPPFLAGS=-DBWAOPT_MEASURE`); the production binary has no such code.
- Stock pipeline kept for streaming input, for `-1` (no_mt_io), and with `BWA_IO_STOCK=1`.
- Inflate and parse run in the same thread per file; measured on one core: inflate 5.4 s, parse +2.2 s, strdup ~0 per L file. Parallelising R1/R2 is enough (about 12 to 18 s per file thread, far below the compute time), so libdeflate and a separate inflate thread were not needed. Single-file `-p` input uses one parser thread (about 2x the per-file time, still below the ~30 s compute target).
- Measurement-only (`-DBWAOPT_MEASURE` build): `BWAOPT_SKIP_COMPUTE=1` aligns nothing and prints unmapped records. A `[P4-IO]` summary is printed to stderr.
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

## Regression tests (test/p4_io_regress.sh, test/p4_io_gen.py)
Stock vs new on the chr21 index, CPUs 160,161, per-run timeouts, checking exit status equality, no timeout, and cmp_strict bytes. 132 generated cases plus thread-count and special cases, all pass: large unequal tails in both directions (empty mate vs 21k reads, 20999 vs 21000, with and without small -K); malformed records (qual too long/short, missing qual, seq only) at start, middle, end and at/around the -K boundary, for SE and each PE mate; truncation at EOF (header, header+newline, partial seq, '+', partial qual, no final newline) for SE and PE; variable read lengths with -K exactly at, one below and one above a batch boundary (SE and PE, and -K 1); mixed gz/plain mates; -5/-S/-P/-j/-1/-C/-M/-Y, -o, -H literal and file, -R, interleaved (even, odd tail, small -K); SAM lines of 8 MiB-1, 8 MiB, 8 MiB+1 (huge -C comment on an unmapped read, because stock crashes on very long reads), mixed small/large, and 40 lines of ~0.7 MB; stdin in either mate position (pipe), FIFO pair, process substitution, /dev/stdin pipe, stdin redirected from a file, BWA_IO_STOCK=1; t = 1, 8, 16 with -K 1e8, default and -K 3001. The run was done in three invocations of the script (the first 102 generated cases, then the remaining generated cases, then the special cases) after two script fixes; every case passed in its final form.
Read-ahead memory: reads with 1 MiB names, -K 1000 (300 reads): peak RSS stock 290 MB vs new 366 MB (SE; PE case 297 vs 514 MB), within the 1.5 GiB test limit. 100 kb sequence reads cannot be used: stock itself segfaults on them.
The tests found one real divergence (the two-worker retirement rule above), fixed before the passing run.

## Timings (single run each; stock medians: 16T wall 169.69 / PROCESS 155.73; 32T wall 107.97 / PROCESS 93.78)
| Run | wall | PROCESS | RSS GiB | pool wait on reader | parser R1/R2 busy | batcher service | writer service (write+free) |
|---|---|---|---|---|---|---|---|
| 16T -K 1e8 | 165.87 | 151.37 | 18.94 | 0.91 s (0.6%) | 13.1 / 14.3 | 0.49 | 7.72 (1.73+5.99) |
| 32T -K 1e8 | 108.05 | 93.59 | 19.18 | 0.91 s (1.0%) | 18.1 / 15.8 | 0.58 | 7.95 (2.13+5.82) |
| 16T default K | 164.69 | 150.20 | 20.35 | 1.46 s (1.0%) | 12.8 / 14.2 | 0.59 | 10.65 |
| 32T default K | 110.71 | 96.44 | 24.47 | 2.88 s (3.0%) | 15.8 / 16.5 | 0.86 | 12.27 |

The pool waits only for the first batch (about 0.9 s at -K 1e8; 0.7 s/batch at default K 32T, where a batch is 320 Mbp, but total 3%). Wall is unchanged versus stock because compute dominates; the gain is removing the I/O ceiling.

## Re-run after the review fixes (GRCh38 L, 32T)
| Run | vs golden | wall | PROCESS | RSS GiB | pool wait | writer service |
|---|---|---|---|---|---|---|
| 32T -K 1e8 | K1e8/L.sam STRICT_IDENTICAL | 109.85 | 94.89 | 19.14 | 0.92 s (1.0%) | 9.5 s |
| 32T default K | defK/L.t32.sam STRICT_IDENTICAL | 111.24 | 96.21 | 24.53 | 2.94 s (3.1%) | 11.4 s |
I/O-only ceiling repeated with the measure build: PROCESS 12.68 s (parsers 9.3 / 11.9 s). The tables below are from the first implementation.

## I/O-only ceiling (BWAOPT_SKIP_COMPUTE=1, 32T, -K 1e8, full L)
PROCESS 12.34 s (wall 26.8 s including 11 s index load), RSS 16.6 GiB. The limit is each parser thread (11.7 s per file); the writer takes 8.2 s (7.2 s of it is free()), compute thread busy 3.8 s of fake SAM formatting.
Stock 32T PROCESS is 93.78 s, so the pipeline sustains about 7.6x stock throughput, i.e. >= 3x (needs compute <= ~31 s to stay hidden; I/O needs ~12 s, so I/O is not the bottleneck until compute is ~7x faster). Pool wait per batch in this setting is 0.64 s, all of it waiting on the parsers; at 3x faster compute (about 31 s for 13 batches = 2.4 s/batch) the parsers (0.9 s/batch) stay ahead.

## Notes / residual
- The writer's free() (about 6 to 7 s) is now the largest writer cost; it is off the critical path, and a second free thread or arena reuse could shrink it (B4/B9 territory).
- Compile on gcc-15 gives `bwa-mem2` (arch=avx512 build); heavy runs used a copy named bwa-mem2.avx512bw.
