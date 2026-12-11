# Score gene sets with what was learned on the training samples

Internal helper of
[`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md).

## Usage

``` r
score_sets(fitted, x)
```

## Arguments

- fitted:

  The fitted list of
  [`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md).

- x:

  Matrix or data frame (samples x genes).

## Value

Matrix (samples x gene sets).
