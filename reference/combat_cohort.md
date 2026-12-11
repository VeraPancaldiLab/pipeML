# ComBat location and scale of one cohort

Parametric empirical Bayes estimates of
[`sva::ComBat()`](https://rdrr.io/pkg/sva/man/ComBat.html) (`it.sol()`):
the mean and variance of each standardized feature in the cohort, shrunk
towards the cohort's average over the features.

## Usage

``` r
combat_cohort(S)
```

## Arguments

- S:

  Standardized features of the samples of one cohort (pooled mean and
  SD).

## Value

A list with `center` (gamma) and `scale` (square root of delta), as
[`compute_scaling()`](https://verapancaldilab.github.io/pipeML/reference/compute_scaling.md).
