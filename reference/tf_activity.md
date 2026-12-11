# TF activities of samples with genes standardized with the training means and SDs

Internal helper of
[`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md):
decoupleR
([`tf_scores()`](https://verapancaldilab.github.io/pipeML/reference/tf_scores.md)),
a sample at a time, on the log expression
([`log_expression()`](https://verapancaldilab.github.io/pipeML/reference/log_expression.md))
of each sample standardized with the training means and SDs.

## Usage

``` r
tf_activity(fitted, x, tf_network)
```

## Arguments

- fitted:

  List with `method`, `statistic`, `min_size`, `center`, `scale`.

- x:

  Matrix or data frame (samples x genes).

- tf_network:

  Regulons (`source`, `target`, `mor`).

## Value

Matrix (samples x TFs).
