# Benchmarking ampliseq changes

`run_benchmark.py` runs the pipeline at two or more git refs on the same data and reports how long each took, where the time went, and whether the results are identical. The first `--ref` is the baseline.

```bash
benchmark/run_benchmark.py --ref dev --ref reduce-idle-cpus --dataset tiny --repeats 3 --cpus 4 --memory 15.GB
```

It needs Python 3.9+, git, Nextflow 26.04 or newer and a container engine (`--engine docker`, `apptainer`, ...).

## Datasets

| Name               | Data                                   | Size                                                                             |
| ------------------ | -------------------------------------- | -------------------------------------------------------------------------------- |
| `tiny`             | profile `test`                         | 4 samples                                                                        |
| `full`             | profile `test_full`                    | 12 samples; its placement and taxonomy steps want far more than 15 GB of memory |
| `NAME=params.yaml` | your own parameters, including `input` | any                                                                              |

Both built-in sets are small in sample count. Pooled denoising grows with the number of samples, so claims about large runs need a dataset with hundreds of them.

## Output

In `--outdir` (default `benchmark_results`):

- `summary.md`: wall time per ref, slowest processes, and the comparison of results
- `runs.tsv` and `processes.tsv`: the same numbers per run and per process
- `runs/`: logs, trace and results of every run
- `cache/`: downloaded reads and reference databases

The script exits with an error when results differ from the baseline.

## Reading the numbers

- Every run starts from a clean work directory. One unmeasured run per ref comes first, so container pulls and reference downloads are not timed.
- Compare a difference between refs with the range over the repeats: a difference inside that range is noise.
- Keep `--cpus` and `--memory` the same between benchmarks. A change that frees CPUs only shortens a run when tasks were waiting for them.
- Files that vary between baseline runs are listed apart, because they cannot show whether a change altered them.
- HTML, QIIME 2 archives, RDS, Parquet and images are not compared, since they embed dates or identifiers.
