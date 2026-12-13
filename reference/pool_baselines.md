# Comparison with the baselines over the held-out cohorts

Internal helper of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the tables of the cohorts, and the mean over the cohorts (each cohort
weighs the same, as in leave-one-cohort-out cross-validation), with
intervals from the means of the bootstrap resamples of the cohorts
(independent samples).

## Usage

``` r
pool_baselines(tables)
```

## Arguments

- tables:

  Named list of outputs of
  [`compare_baselines()`](https://verapancaldilab.github.io/pipeML/reference/compare_baselines.md),
  one per cohort.

## Value

A data frame with `Cohort` first (`"Pooled"` for the mean).
