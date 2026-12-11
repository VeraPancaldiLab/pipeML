# ssGSEA scores of each sample (not normalized)

Internal helper of
[`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md):
the method of `GSVA::gsva(method = "ssgsea")` (`alpha = 0.25`), computed
sample by sample.

## Usage

``` r
ssgsea_scores(x, sets)
```

## Arguments

- x:

  Matrix (samples x genes).

- sets:

  Named list of gene names.

## Value

Matrix (samples x sets).
