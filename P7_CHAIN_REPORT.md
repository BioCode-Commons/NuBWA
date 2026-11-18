# P7 seeding glue (branch p7-chain, base opt 82b720d)

## Changes
- (b) `bns_intv2rid_hint()` (bntseq.cpp): last-hit contig cache. Checks the bracket anns[h].offset <= pos < anns[h+1].offset (or l_pac for the last contig), which is exactly what the binary search returns; the -2 / -1 (contig-spanning) / rb==re logic is the original. The hint is a local in mem_chain_seeds.
- (c) kbtree reuse: one per-thread tree; `kb_reset` clears a single-node tree in place (same state as kb_init), larger trees are destroyed and rebuilt.
- (d) `mem_chain_flt`: no allocation in steady state (thread_local scratch). The sort uses (w, idx) proxy keys with the existing `ksx::introsort` (ksort_exact.h), which is a comparison-for-comparison copy of ks_introsort, so the permutation including ties is identical. test/p7/flt_sort_test.cpp checks this against ks_introsort on 200k random/tied arrays. Chain begin/end are precomputed, so the pairwise loop no longer chases seed pointers.
- (a) SA prefetch depth: made a macro `SA_PREFETCH_DEPTH`; default stays 20. Depth 64 was measured and is SLOWER (see below), so no change in the shipped default.
- Test hook: `-DBWAOPT_CHAIN_DUMP` (off by default) writes one FNV hash line per read before/after mem_chain_flt (chains, seeds, w, kept, first, frac_rep).

## Identity (all strict, @PG removed)
- GRCh38 via harness, depth-64 build (identical code path to shipped aside from the depth macro): S, M, L at 16T -K 1e8 vs golden K1e8: identical; L 16T default K vs defK/L.t16.sam: identical.
- Chain dump, old vs new (PRE and POST hash per read, plus SAM): chr21 S 1T fixed K and default K; GRCh38 S 16T K1e8 (400k lines), S 8T default K, M 16T K1e8 (4M lines): all identical. chr21 8/16T could not run within the 4 GB test cap (per-thread buffers), so multi-thread dumps were done on GRCh38 under the harness.

## Timing (L, 16T, -K 1e8, harness, interleaved pairs base/new; depth-64 build)
| pair | PROCESS base/new | SAL base/new | MEM_SA base/new |
|---|---|---|---|
| 1 | 90.83 / 90.20 (0.993) | 11.21 / 11.29 | 6.42 / 6.80 |
| 2 | 90.67 / 89.96 (0.992) | 11.26 / 11.27 | 6.47 / 6.80 |
| 3 | 91.21 / 89.59 (0.982) | 11.20 / 11.35 | 6.44 / 6.83 |
Depth sweep (new code, 2 rounds, depth 20/32/64): MEM_SA 6.48/6.74/6.82 and 6.52/6.63/6.77; PROCESS 89.5/90.8/89.7 and 90.2/89.7/89.6. More in-flight lookups do not help (likely line-fill-buffer limit), so (a) is a negative result.
The non-SA part of the SAL timer (chaining incl. rid lookup and tree) drops 4.79 -> 4.49 s per thread (about -6%). mem_chain_flt has no timer of its own; the net PROCESS gain is about 0.7-1.6 s (~1%) with depth 64, so roughly 1-2% expected with depth 20. Gains in this area are small: the remaining cost is cache misses on seeds, not allocation or search.

## Review fixes (Astra)
- kbtree is now owned by a thread_local holder whose destructor calls kb_destroy (no leak per kt_for worker). LeakSanitizer build, chr21 S, -t 2 -K 300001 (101 batches, workers recreated per batch): no leak report.
- Chain dump: PRE hashes only pos/rid/n/seeds/frac_rep; w/kept/first are hashed in POST only. Re-run old vs new, GRCh38 S 16T K1e8: identical.
- New tests: test/p7/bns_hint_test.cpp (exhaustive intervals over a synthetic bns with empty contigs, both strands, -1/-2, rb==re, boundary-spanning seed then next seed, bad hints) and test/p7/kbtree_reset_test.cpp (20k consecutive reads, single-node and split trees, vs fresh kb_init trees; ASan clean). Both pass.
- Shipped depth 20 re-verified on GRCh38: L 16T K1e8 and L 16T defK strict-identical to goldens.
