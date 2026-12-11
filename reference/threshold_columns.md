# Threshold, sensitivity and specificity of several predictions

Internal helper of
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
(classification).

## Usage

``` r
threshold_columns(predictions, prefix = "")
```

## Arguments

- predictions:

  List of outputs of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

- prefix:

  Prefix of the sensitivity and specificity columns.

## Value

A data frame with one row per prediction: `Threshold`, and the
sensitivity and specificity with their confidence intervals (`_lower`,
`_upper`).
