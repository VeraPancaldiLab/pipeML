# Eigengenes of samples with the loadings learned on the training samples

Internal helper of
[`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md)
and
[`prepare_wtcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wtcna_folds.md).

## Usage

``` r
project_eigengenes(eigengenes, x)
```

## Arguments

- eigengenes:

  Output of
  [`fit_eigengenes()`](https://verapancaldilab.github.io/pipeML/reference/fit_eigengenes.md).

- x:

  Matrix or data frame (samples x features).

## Value

Matrix (samples x modules).
