# Mean and SD used to scale the features

Mean and SD used to scale the features

## Usage

``` r
compute_scaling(
  X,
  method = c("pooled", "within_cohort", "combat"),
  cohort = NULL
)
```

## Arguments

- X:

  Features of the training samples.

- method:

  `"pooled"`: one mean and SD per feature from all the samples.
  `"within_cohort"`: one mean and SD per feature and cohort. `"combat"`:
  pooled mean and SD, then ComBat's location and scale of each cohort
  ([`combat_cohort()`](https://verapancaldilab.github.io/pipeML/reference/combat_cohort.md)).

- cohort:

  Cohort of each sample (needed for `"within_cohort"` and `"combat"`).

## Value

A list with the method and the means and SDs. A feature with SD 0 (or a
single sample) is only centred.
