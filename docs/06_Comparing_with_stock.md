# Comparing with stock BWA-MEM2

Two scripts in `bench/` check NuBWA's output against stock BWA-MEM2 on your
own data. Build NuBWA as in [Installation](02_Installation.md) and build or
obtain a stock BWA-MEM2 2.3 executable. Keep a dispatcher and its ISA
executables in the same directory. When you compare single-ISA executables,
use the same instruction set on both sides.

## bench/compare.py

```bash
python3 bench/compare.py --stock /path/to/stock/bwa-mem2 \
    --threads 16 --chunk-size 100000000 --output comparison \
    reference.fa reads_R1.fq.gz reads_R2.fq.gz
```

The script runs stock and NuBWA one after the other, each in its own
directory, with the same `bwa-mem2 mem` arguments and absolute input paths.
NuBWA runs through the launcher, so it uses the sidecars, image and table the
launcher would choose. Then it compares the two SAM files.

| Option | Meaning |
| --- | --- |
| `--stock PATH` | stock dispatcher or ISA executable (required) |
| `--candidate PATH` | NuBWA executable to test (default: `bwa-mem2` in the repository) |
| `--sidecars DIR` | run NuBWA with `NUBWA_SIDECARS=DIR` |
| `--threads N` | `-t` for both (default 1) |
| `--chunk-size K` | `-K` for both; default: the mapper's own batch size |
| `--candidate-first` | run NuBWA first |
| `--include-pg` | require the complete SAM, including `@PG`, to match |
| `--keep-sam` | keep both SAM files after a successful comparison |
| `--output DIR` | new directory for the results (required) |

The default comparison checks every byte after removing `@PG`, which contains
each program's version and command line; with `--include-pg` it will
therefore fail. `comparison/summary.json` records both wall times, their
ratio for this one pair of runs, and the equality results. Both stderr logs
are kept. A successful comparison removes the SAM files unless `--keep-sam` is
given. A mismatch keeps both and exits with an error.

Plan disk space for both SAM files. Both programs inherit the CPU affinity of
the script, so a `taskset` prefix gives both the same CPUs. The two runs are
sequential and unrepeated, so the time ratio is only a rough indication; for a
timing comparison, repeat the runs in both orders (`--candidate-first`, in a
separate output directory).

## bench/cmp_strict.sh

```bash
bench/cmp_strict.sh stock.sam nubwa.sam
```

Compares two existing SAM files the same way. It prints `STRICT_IDENTICAL` and
exits 0 when the files are equal after removing `@PG` lines, exits 1 when they
differ, and exits 2 on empty or malformed input (no final newline, or a header
line after the first record).

## Sorted BAM

To compare `nubwa run` with a stock pipeline, compare decoded records in order
and the BAI against `samtools index` of NuBWA's BAM:

```bash
bwa-mem2 mem -t 16 -K 100000000 reference.fa R1.fq.gz R2.fq.gz |
    samtools sort -@ 8 -m 2G -o stock.bam -
tools/nubwa run -t 16 -K 100000000 --ref reference.fa --fq R1.fq.gz R2.fq.gz \
    --sort coordinate -o nubwa.bam --tmp scratch
cmp <(samtools view stock.bam) <(samtools view nubwa.bam) && echo records identical
cmp <(samtools view -H stock.bam | grep -v '^@PG') <(samtools view -H nubwa.bam | grep -v '^@PG') && echo headers identical
samtools index -o check.bai nubwa.bam && cmp check.bai nubwa.bam.bai && echo BAI identical
```

NuBWA's sorter orders records with equal coordinates as `samtools sort` does
for BWA-MEM2's output, so the two record streams can be compared directly.
These commands were checked on the `example/` data.

## Example

`example/run.sh` is the smallest comparison: it aligns 1,024 pairs and checks
the SAM against the stored output of stock BWA-MEM2 2.3. See
[Installation](02_Installation.md#building-from-source).
