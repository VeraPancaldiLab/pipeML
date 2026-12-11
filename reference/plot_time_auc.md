# Time-dependent AUC of survival predictions

Internal helper of
[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md).

## Usage

``` r
plot_time_auc(preds, output_dir = NULL)
```

## Arguments

- preds:

  Named list of survival outputs of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

- output_dir:

  Optional folder where the plot is saved as `Time_AUC.pdf`.

## Value

Invisibly, a list with the ggplot object `AUC`.
