# Metrics at a decision threshold, with bootstrap confidence intervals

Sensitivity, specificity, positive and negative predictive values,
balanced accuracy, F1 score and Matthews correlation coefficient (MCC)
from the numbers of true and false positives and negatives, with 95%
bootstrap confidence intervals. As in
[`bootstrap_auc()`](https://verapancaldilab.github.io/pipeML/reference/bootstrap_auc.md),
the positives and the negatives are resampled separately: the number of
true positives of a resample is drawn from a binomial distribution with
the number of positives and the observed sensitivity (the same as
resampling the positive samples), and that of true negatives in the same
way.

## Usage

``` r
threshold_metrics(confusion, B = 1000)
```

## Arguments

- confusion:

  Data frame with one row and the columns `Threshold`, `TP`, `FN`, `TN`
  and `FP` (the `Confusion` element of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
  or their sums over several cohorts).

- B:

  Integer. Number of bootstrap resamples. Default: 1000.

## Value

A data frame with one row per metric: `Threshold`, `Metric`, `Estimate`,
`Lower` and `Upper`. A predictive value without any sample predicted in
its class is `NA`.
