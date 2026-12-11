# Metrics of the selected models over all held-out cohorts

Internal helper of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
and
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md).
Classification: the numbers of true and false positives and negatives of
the held-out cohorts (`x$Predictions`, each cohort classified with the
threshold of the model trained without it) are summed, and the metrics
computed from the sums (see
[`threshold_metrics()`](https://verapancaldilab.github.io/pipeML/reference/threshold_metrics.md)).
Survival: hazard ratio of the high-risk group over all held-out cohorts
(Cox model stratified by cohort, each cohort split into risk groups by
its own model) and stratified log-rank test.

## Usage

``` r
pooled_metrics(predictions)
```

## Arguments

- predictions:

  Named list of outputs of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
  one per held-out cohort.

## Value

Classification: the output of
[`threshold_metrics()`](https://verapancaldilab.github.io/pipeML/reference/threshold_metrics.md),
with `Threshold` `NA` if the cohorts have different thresholds.
Survival: a one-row data frame (`N_low`, `N_high`, `HR`, `HR_lower`,
`HR_upper`, `Logrank_pvalue`).
