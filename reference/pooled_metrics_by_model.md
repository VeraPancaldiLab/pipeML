# Pooled metrics of every model over all held-out cohorts

Internal helper of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
[`pooled_metrics()`](https://verapancaldilab.github.io/pipeML/reference/pooled_metrics.md)
of each model, on its predictions of all the held-out cohorts
(`x$Model_predictions`), with the name of the model first.

## Usage

``` r
pooled_metrics_by_model(model_predictions)
```

## Arguments

- model_predictions:

  `Model_predictions` of
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
  one list per cohort, one output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  per model.

## Value

A data frame: `Model`, then the columns of
[`pooled_metrics()`](https://verapancaldilab.github.io/pipeML/reference/pooled_metrics.md).
