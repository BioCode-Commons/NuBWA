# Publishing benchmarks

Update `benchmarks/published.json` when changing the benchmark table on the BioCode Commons website. Put the measurements and methods in [docs/08_Benchmark.md](docs/08_Benchmark.md), commit the report, and use a full commit SHA in the data file's `evidence_url`. Changes to the report or README alone do not publish the website table.

Keep the baseline and candidate revision, inputs, hardware, thread allocation, timing and memory scope, repetitions, output checks, and excluded runs explicit. Use seconds in the data file. Preserve the memory metric and units used in the report. Keep index construction separate when reporting per-sample runs. Do not estimate missing measurements.

The website does not list NuBWA yet, so `benchmarks/published.json` is marked `unpublished` and this repository has no **Published benchmark** workflow. Once the website's validator accepts NuBWA, add the organization's standard workflow (`.github/workflows/published-benchmark.yml`): it validates the data on a pull request and, after a merge to `main`, triggers [the website publisher](https://github.com/BioCode-Commons/BioCode-Commons.github.io/actions/workflows/benchmarks.yml). The website calculates speedups from the underlying values. The organization manages the GitHub App and its credentials.

The tables between `<!-- BEGIN GENERATED: NAME -->` and `<!-- END GENERATED: NAME -->` markers in README.md, BENCHMARK.md, docs/07_Performance.md and docs/08_Benchmark.md are generated from the benchmark results together with `benchmarks/published.json`. Regenerate them rather than editing them by hand, so the documents and the data file always show the same runs.
