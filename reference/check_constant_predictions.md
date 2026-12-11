# Warn when the predictions on a test set are nearly constant

A model that gives almost the same probability to every test sample has
an unstable AUROC and meaningless threshold-based metrics.

## Usage

``` r
check_constant_predictions(prob, sd_thr = 0.05)
```

## Arguments

- prob:

  Predicted probabilities of the positive class.

- sd_thr:

  SD below which a warning is given.

## Value

The SD of the predictions (invisibly).
