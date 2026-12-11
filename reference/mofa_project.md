# Factor values of samples given MOFA weights learned on the training samples

Internal helper of
[`prepare_mofa_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_mofa_folds.md):
posterior mean of the factors of each sample (prior N(0, 1)), with its
non-missing features.

## Usage

``` r
mofa_project(fitted, x)
```

## Arguments

- fitted:

  List with `weights`, `center`, `scale`, `precision`.

- x:

  Matrix or data frame (samples x features).

## Value

Matrix (samples x factors).
