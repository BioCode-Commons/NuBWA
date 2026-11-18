# Optimized BWA-MEM2

Build with C++17 (`make arch=avx512 CC=gcc-15 CXX=g++-15`, or `make multi`).
GCC/G++ 15 is the validated toolchain. The multi target covers SSE4.1,
SSE4.2, AVX, AVX2 and AVX-512BW; the dispatcher selects an available ISA.
Keep architecture and floating-point flags unchanged: stock contracts FMA
in MAPQ, insert-size estimation and pairing, and output depends on that sequence.

Successful runs require ordered byte identity excluding only @PG, checked by
`bench/cmp_strict.sh`. Compare matching thread counts and -K values: default
batch size depends on thread count, affecting insert-size estimation. Defined
but unusual stock narrowing is preserved; separately documented undefined
behavior fixes may safely differ. Input/data-error runs require stock's exit
status and error diagnostic; partial stdout is unspecified and schedule dependent.
No whole-batch-prefix guarantee is made.

FNCOL0 initializes the extra 16-bit BSW F[ncol] cell once per SIMD group on
all shipped SIMD ISAs. The reference is stock-z (stock plus that initialization;
see bench/FNCOL0_EVIDENCE.md). It removes stale heap state; it does not prove
group independence. BWAOPT_BSW_REGROUP=1 remains off by default, AVX-512 only,
with scoring/seed guards excluding arithmetic wraps and two lazy decision
waves. The stock band tail still depends on group composition: 22 synthetic
differences were found (P5_BSW_REPORT.md section 1.5), although L had none.
This is a deliberate semantic opt-in, including when experimental lazy waves
are set to zero.

Release runtime controls retained: BWAOPT_THP (default off, guarded index
huge-page policy), BWA_IO_STOCK (original I/O fallback), BWAOPT_BSW_REGROUP,
and the existing -v diagnostics. Normal tprof and SMEM pass/sort timing remain.
The k-mer table and its controls were removed; interleaving, forced-inline
state helpers and the fast sort with unequal-tie stock fallback remain.

Diagnostic builds must use separate source/object trees, or `make clean`
before AND after changing flags; dependency files do not track compiler options.
For example, copy src/, ext/ and Makefile to a separate workspace build tree,
then use `make arch=avx512 CC=gcc-15 CXX=g++-15
CPPFLAGS='-DENABLE_PREFETCH -DV17=1 -DMATE_SORT=0 -DSAIS=1 -DBWAOPT_EXPERIMENTAL'`.
Never benchmark a diagnostic binary as release. BWAOPT_EXPERIMENTAL enables
SMEM implementation/SIMD/width/sort switches, rotation and dumps, allocation
injection, BSW dump/simulation/lazy/test controls, and exact-rerun counters.
SMEM differential and BSW lazy tests require that binary/configuration.
BWAOPT_MEASURE separately enables detailed P4 service/wait timing and the
skip-compute experiment (which emits fake unmapped output).
Existing SMEM_STATS, BSW_STATS, P5_COUNTERS and KSX_TEST_HOOKS remain explicit
instrumentation gates. Legacy RDT, MAXI, SORT_PAIRS, VTUNE_ANALYSIS, HIDE,
MAINY, VEC, STAT, ORIGINAL_SW_SAM and USE_MALLOC_WRAPPERS are diagnostic-only
compile configurations, disabled in release. Generic DEBUG does not select the
scalar oracle or change SMEM layout: those use BWAOPT_SCALAR_ORACLE and
BWAOPT_SMEM_DEBUG_LAYOUT respectively; clean-rebuild all linked objects.
Correctness fallbacks and guards remain active in release.

Resource policy for this workspace: allowed CPU subsets only; builds at nice 19,
-j4 on CPUs 158-161 with workspace compiler temporaries. GRCh38 alignment uses
the harness, shared tmp/heavy.lock, BWAOPT_CAP=rlimit and <=40 GiB per-process
address space, admitted at MemAvailable >=30 GiB. Admission is not a reservation.
The historical 8T acceptance figure 29.6 GB means decimal GB (27.57 GiB).
These policies are not an internal universal RSS bound. SMEM's 4 MiB threshold
trims retained scratch after each call and excludes sort scratch; peak may be
larger. SA/seed scratch retains high-water capacity until run teardown. P4 can
keep three live batches plus read-ahead; record sizes are checked after reading,
and an oversized block is allowed into an empty queue. THP defaults off.

Run-owned logical-worker caches are mmc->scratch and mmc->bsw; destroy them
after worker and I/O joins. SMEM, kbtree, rescue and kswv TLS belongs to the
OS-thread/stage lifetime; kt_for recreates threads. P5 counters aggregate at
thread exit. The rejected P8 persistent pool/overlap is not part of this release.
Phase reports retain historical experimental evidence; this guide describes
shipped behavior and supersedes their configuration/default descriptions.
