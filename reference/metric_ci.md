# Value and confidence interval of a test metric

Internal helper: the row `metric` of the `Performance` table of a
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
output.

## Usage

``` r
metric_ci(prediction, metric)
```

## Arguments

- prediction:

  Output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

- metric:

  Name of the metric (e.g. `"AUROC"`, `"CINDEX"`).

## Value

A list with `estimate`, `lower` and `upper`.
