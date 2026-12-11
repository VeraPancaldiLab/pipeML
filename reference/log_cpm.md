# log-CPM of each sample from its own counts

Internal helper of
[`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md).

## Usage

``` r
log_cpm(x, genes)
```

## Arguments

- x:

  Counts (samples x genes).

- genes:

  All the genes of the training samples (library size = sum of their
  counts).

## Value

Matrix (samples x genes).
