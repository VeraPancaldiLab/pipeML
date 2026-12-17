# Plots of the comparison with the baselines

Plots of the comparison with the baselines

## Usage

``` r
baseline_plots(table)
```

## Arguments

- table:

  `Baseline_comparison` of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  or
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).

## Value

A named list: the bars (`AUROC` or `CINDEX`) and the curves (`ROC` or
`KM`).
