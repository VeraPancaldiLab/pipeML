# Brier score, log-loss and metrics at a probability threshold

Computes, from the predicted probabilities of the positive class, the
Brier score and the log-loss (the lower, the better: both measure how
close the probabilities are to the observed classes), and the balanced
accuracy, F1 score and Matthews correlation coefficient (MCC) when the
samples with a probability of at least `threshold` are predicted as
positive.

## Usage

``` r
calculate_scores(obs, yes, threshold = 0.5)
```

## Arguments

- obs:

  A vector of true class labels (`"yes"` / `"no"`).

- yes:

  A numeric vector with the predicted probability of `"yes"` of each
  sample.

- threshold:

  Numeric. Probability from which a sample is predicted as `"yes"`.
  Default: 0.5.

## Value

A data frame with one row: `Brier`, `LogLoss`, `BalancedAccuracy`, `F1`
and `MCC`.
