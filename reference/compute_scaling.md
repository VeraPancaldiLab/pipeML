# Mean and SD used to scale the features

Mean and SD used to scale the features

## Usage

``` r
compute_scaling(X, method = c("pooled", "within_cohort"), cohort = NULL)
```

## Arguments

- X:

  Features of the training samples.

- method:

  `"pooled"`: one mean and SD per feature from all the samples.
  `"within_cohort"`: one mean and SD per feature and cohort.

- cohort:

  Cohort of each sample (needed for `"within_cohort"`).

## Value

A list with the method and the means and SDs. A feature with SD 0 (or a
single sample) is only centred.
