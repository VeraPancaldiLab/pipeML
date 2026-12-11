# TF activities of samples with genes standardized with the training means and SDs

Internal helper of
[`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md):
decoupleR's `run_ulm()`, a sample at a time.

## Usage

``` r
tf_activity(fitted, x)
```

## Arguments

- fitted:

  List with `center`, `scale`, `tf_network`.

- x:

  Matrix or data frame (samples x genes).

## Value

Matrix (samples x TFs).
