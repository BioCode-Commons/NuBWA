# Compare against stock BWA-MEM2

These scripts check NuBWA's output against stock BWA-MEM2 2.3 on your data.
[Comparing with stock](../docs/06_Comparing_with_stock.md) describes them in
full, including the sorted-BAM comparison.

```sh
python3 bench/compare.py --stock /path/to/stock/bwa-mem2 \
    --threads 16 --chunk-size 100000000 --output comparison \
    reference.fa reads_R1.fq.gz reads_R2.fq.gz
```

`compare.py` runs stock and NuBWA (through `tools/nubwa`) one after the other
with the same `mem` arguments and compares the SAM files after removing `@PG`.
`comparison/summary.json` records both wall times and the equality results; a
mismatch keeps both SAM files and exits with an error. Options:
`--candidate`, `--sidecars`, `--chunk-size`, `--candidate-first`,
`--include-pg`, `--keep-sam`.

```sh
bench/cmp_strict.sh A.sam B.sam
```

`cmp_strict.sh` compares two existing SAM files the same way. It prints
`STRICT_IDENTICAL` and exits 0 when they are equal after removing `@PG`, exits
1 when they differ and 2 on malformed input.

What the identity guarantee covers is in
[Output and identity](../docs/05_Output_and_identity.md); measured performance
is in the [benchmark report](../docs/08_Benchmark.md).
