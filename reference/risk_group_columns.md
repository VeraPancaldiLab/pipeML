# Risk groups of several survival predictions

Internal helper of
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
(survival).

## Usage

``` r
risk_group_columns(predictions, prefix = "")
```

## Arguments

- predictions:

  List of outputs of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

- prefix:

  Prefix of the hazard ratio and log-rank columns.

## Value

A data frame with one row per prediction: `Threshold`, the hazard ratio
of the high-risk group with its confidence interval, and the log-rank
p-value.
