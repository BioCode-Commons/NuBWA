# Compare against stock BWA-MEM2

Build NuBWA using the [quick start](../README.md) and obtain a stock BWA-MEM2 2.2.1 executable. Keep any dispatcher and its ISA executables in the same directory. Supply matching ISA builds when comparing individual executables.

```sh
python3 bench/compare.py --stock /path/to/stock/bwa-mem2 \
    --threads 16 --output comparison \
    reference.fa reads_R1.fq.gz reads_R2.fq.gz
```

The script runs stock and NuBWA sequentially in separate directories with the same `./bwa-mem2 mem` arguments and absolute input paths. Every output byte is compared, including `@PG`. `comparison/summary.json` records both wall times, their single-pair ratio, and the equality result. Both stderr logs are retained. A successful comparison removes the SAMs unless `--keep-sam` was supplied. A mismatch retains both SAMs and exits with an error.

Use `--candidate` to point to a different NuBWA build, `--sidecars` to enable a prepared sidecar bundle, or `--chunk-size` for a fixed `-K`. Plan disk space for both SAMs during comparison. Both mappers inherit CPU affinity, so a Linux `taskset` prefix can assign the same cores to both. Run with `--candidate-first` in a separate output directory for the opposite order.

The [historical GRCh38 harness](reproduce/target4/README.md) reproduces the fixed 4× benchmark campaign on the original research workspace. It requires the archived stock executable, reads, stock SAM, and sidecar artifacts.
