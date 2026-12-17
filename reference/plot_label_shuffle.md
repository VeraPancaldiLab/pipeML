# Plot the performance with shuffled training labels

Internal helper of
[`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md):
histogram of the cross-validation (and test) AUROC or C-index of the
shuffles, with the observed value of the model (blue line); the panel
titles give the observed value and its p-value. The dashed line is 0.5,
a random prediction.

## Usage

``` r
plot_label_shuffle(x)
```

## Arguments

- x:

  `$Label_shuffle` of the output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  or
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

## Value

A ggplot object.
