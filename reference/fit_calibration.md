# Platt scaling of the predicted probabilities

Internal helpers of `train_models(calibrate = TRUE)`.
`fit_calibration()` fits a logistic curve,
`1 / (1 + exp(-(a + b * log(p / (1 - p)))))`, to the out-of-fold
predicted probabilities `p` of a model (its selected hyperparameters and
feature parameters, every repeat) and the observed outcome. As in Platt
(1999), the outcome is coded `(N+ + 1) / (N+ + 2)` for positive samples
and `1 / (N- + 2)` for negative ones instead of 1 and 0, so the curve
stays finite when the predictions separate the classes. The curve is
fitted on the log-odds of `p` rather than on `p`: with `a = 0` and
`b = 1` it returns `p` unchanged, so a model that is already calibrated
stays so (on `p`, the output would be limited to between `plogis(a)` and
`plogis(a + b)`). `b < 1` pulls overconfident probabilities towards the
middle, `b > 1` spreads squeezed ones. `calibrate_probability()` applies
the curve; `probability_log_odds()` clips the probabilities to 1e-15
from 0 and 1 (as
[`calculate_scores()`](https://verapancaldilab.github.io/pipeML/reference/calculate_scores.md)),
so distinct probabilities stay distinct.

## Usage

``` r
fit_calibration(model)

calibrate_probability(yes, calibration)

probability_log_odds(yes)

oof_predictions(model)
```

## Arguments

- model:

  A caret `train` object of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  with its out-of-fold predictions in `$pred`.

- yes:

  Numeric vector of predicted probabilities of the positive class.

- calibration:

  Output of `fit_calibration()`, or `NULL` (probabilities returned as
  they are).

## Value

`fit_calibration()`: the coefficients `c(a, b)`, or `NULL` with a
warning if the slope is not positive (the curve would reverse the
ranking of the samples). `calibrate_probability()`: a numeric vector.

## References

Platt J. (1999). Probabilistic outputs for support vector machines and
comparisons to regularized likelihood methods. Advances in Large Margin
Classifiers, 61-74.
