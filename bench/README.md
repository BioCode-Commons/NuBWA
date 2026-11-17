# P0 harness

All launchers pin themselves to the permitted CPU list; child commands inherit affinity. Use `BWAOPT_CAP=rlimit` for every harness call in this sandbox. Heavy runs use `prlimit --as` (RLIMIT_AS<=40GiB) and a fresh MemAvailable>=30GiB check. Preflight verifies the applied limit. Outside this sandbox, an available user systemd scope remains supported. MEMCAP accepts a positive integer byte count or K/M/G size and rejects caps above 40 GiB. TMPDIR/TMP/TEMP point to /home/wxedward/bwa-opt/tmp. The blocking workspace flock `tmp/heavy.lock` serializes harness heavy runs. Nothing falls back to an uncapped heavy run.

Run from /home/wxedward/bwa-opt:

```bash
BWAOPT_CAP=rlimit taskset -c 46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-163 bench/build_stock.sh
BWAOPT_CAP=rlimit taskset -c 46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-163 bench/prepare_reads.sh
BWAOPT_CAP=rlimit taskset -c 46-48,53-55,60-62,67-69,74-79,130-132,137-139,144-146,151-153,158-163 bench/measure_baseline.sh
```

The build uses nice -n 19 make -j4 pinned to CPUs 158–161, gcc/g++ 15, arch=avx512 then avx2, with cleaning between builds. If compilation fails, inspect logs/build-*.log; apply only the necessary compile fix in build/stock-src and document it in build/stock/PATCHES.md before retrying. Upstream and the existing reference/index are read-only inputs. No re-index operation exists in these scripts.

`run_bwa.sh <binary> <S|M|L> <threads> <cpulist> <outdir> [extra bwa args]` stores out.sam, bwa.stderr.log, time.txt, scope-preflight.log and metrics.json. The internal `tiny` set supports sanity checks. Known stock source provenance is recorded alongside each binary and copied into metrics. Unknown binary source is null. Metrics measure the time command inside the scope, excluding systemd startup. Index-load time sums upstream FMI and reference IO timers; missing timers yield null, never zero. Preflight failure leaves a diagnostic log and starts no aligner. Refuses existing SAM/metrics, outside-workspace output paths, invalid CPU lists and memory caps, and resource-overriding extra arguments.

`cmp_sam.sh <a.sam> <b.sam>` prints JSON, exits 0 when identical ignoring @PG, 1 when different, and another nonzero status for errors. It streams matching QNAME+flag order without sorting; otherwise it uses sequential bounded GNU sorts (512 MiB each, four threads) with workspace temporary files. Record ordering is ignored on fallback. All other headers must match. Counts are per QNAME and mate, and categories can overlap; primary position excludes secondary/supplementary records. Missing/extra reads and other core-field differences are reported too. `differing_tag_counts` lists changed tags and per-read counts. Differing records cancel exact matches within each QNAME and count the larger residual side. Assumes a QNAME identifies one read pair, as for the source BAM.

`cpuset.sh` exports CPUS8/16/18P/32/36. Verified Linux topology maps each high-numbered logical CPU to the corresponding listed physical core. CPUS32 includes the first 14 SMT siblings (130-132,137-139,144-146,151-153,158-159).

The measurement driver runs everything sequentially; keeps every AVX-512BW output as golden; hard-links canonical S/M/L names; compares S thread counts and both architectures; removes only non-golden SAMs. Do not rerun a partially completed measurement directory without first reviewing its saved outputs.

P0b: `BWAOPT_CAP=rlimit taskset -c "$CPUS36" python3 bench/p0b_run.py` runs the expanded golden, interleaved fixed-K baseline and what-if matrix sequentially. Source `bench/cpuset.sh` first. Review `logs/p0b-measurements.log` and `bench/results/p0b` before resuming. Successful metrics and goldens are preserved; failed capped runs are recorded and skipped. Fixed-K goldens use `bench/golden/K1e8`, default-K uses `bench/golden/defK`. `BWAOPT_SINK_NULL=1` selects the explicitly requested `/dev/null` sink; `BWAOPT_UNCOMPRESSED=1` selects paired FASTQs under workspace `tmp/`. The driver deletes non-golden SAMs and decompressed FASTQs after use. Full stderr runtime profiles and GNU time logs are retained.

Acceptance uses `cmp_strict.sh`: byte-for-byte identity after removing only @PG lines.
Record order is significant. `cmp_sam.sh` is diagnostics only. Mandatory gate
failures abort and preserve candidate SAMs under `bench/results/failed/`.
`BWAOPT_GOLDEN` enables the mandatory gate directly in `run_bwa.sh`.

RLIMIT_AS is a **per-process** address-space cap, appropriate for these
single-process bwa-mem2 runs; it is not an aggregate process-tree memory limit.
The MemAvailable check is admission screening only, not a reservation or a
runtime guarantee. Capped workloads inherit the locked file descriptor, so
killing the Python launcher does not release the lock while its workload lives.

P1c: nested capped children receive `BWAOPT_HEAVY_FD` and the open lock
file descriptor. A nested launcher verifies that descriptor against the shared
lock inode before adopting it; diagnostic SAM sorts use `popen_capped`, and
read-preparation idxstats uses `run_capped`. The launcher-kill regression checks
both Python ancestors of a live sort and the separate idxstats path.

The lead's `cmp_strict.sh` is used unchanged. Its caller runs it in a private
process group and removes residual FIFO-reader helpers only after the gate has
returned its final status, so completed comparisons release pipes and lock fds.
