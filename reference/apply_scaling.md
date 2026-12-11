# Scale features with the values of `compute_scaling()`

Pooled: every sample is scaled with the training mean and SD.
Within-cohort: the samples of a cohort seen in training are scaled with
the mean and SD of that cohort's training samples; the samples of a new
cohort (a validation cohort of leave-one-cohort-out, or the held-out
cohort) with the mean and SD of that cohort itself (its features only,
not its outcome).

## Usage

``` r
apply_scaling(X, scaling, cohort = NULL)
```

## Arguments

- X:

  Features to scale.

- scaling:

  Output of
  [`compute_scaling()`](https://verapancaldilab.github.io/pipeML/reference/compute_scaling.md).

- cohort:

  Cohort of each row of `X` (needed for within-cohort scaling).

## Value

A data frame with the scaled features.
