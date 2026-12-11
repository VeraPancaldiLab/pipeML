# Run ARACNe-AP

Internal helper of
[`prepare_aracne_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_aracne_folds.md):
threshold, bootstraps (seeds drawn from the session's random numbers)
and consolidation, in a temporary folder.

## Usage

``` r
run_aracne(x, tfs, jar, p_value, bootstraps, threads, java_memory)
```

## Arguments

- x:

  Matrix (samples x genes).

- tfs:

  Candidate regulators among the genes.

- jar:

  Path to `aracne.jar`.

- p_value, bootstraps, threads, java_memory:

  ARACNe-AP settings.

## Value

Data frame with `source`, `target`, `MI`.
