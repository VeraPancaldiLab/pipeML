# Permutation p-values of the ranking metrics of one model

Internal helpers of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md):
the outcomes of the test samples are shuffled `n_perm` times (the
predictions are kept) and the AUROC and AUPRC (survival: C-index) are
recomputed. The p-value of a metric is the share of shuffles at least as
good as the observed value, `(1 + #null >= observed) / (n_perm + 1)`.
The same shuffles are used for both metrics. Shuffling gives on average
the baseline of these metrics (0.5, or the proportion of positives); the
Brier score, log-loss and IBS are compared with their baseline by
bootstrap instead
([`bootstrap_scores()`](https://verapancaldilab.github.io/pipeML/reference/bootstrap_scores.md),
[`compute_time_dependent_metrics()`](https://verapancaldilab.github.io/pipeML/reference/compute_time_dependent_metrics.md)).

## Usage

``` r
chance_classification(yes, positive, n_perm)

chance_survival(risk, surv, n_perm)

chance_pvalues(observed, null, lower_better)
```

## Arguments

- yes, positive:

  Probability of the positive class and observed outcome (`TRUE` =
  positive).

- n_perm:

  Number of shuffles.

- risk, surv:

  Risk score and
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) outcome
  of the test samples.

- observed, null, lower_better:

  Observed values, matrix of the values of the shuffles (one row per
  metric) and direction of each metric.

## Value

Numeric vector of p-values, in the order of the rows of `Performance`.
