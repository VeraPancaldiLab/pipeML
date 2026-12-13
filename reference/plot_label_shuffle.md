# Plot the performance with shuffled training labels

Histogram of the cross-validation (and test) AUROC or C-index of the
shuffles of
[`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md),
with the observed value of the model (blue line); the panel titles give
the observed value and its p-value. The dashed line is 0.5, a random
prediction.

## Usage

``` r
plot_label_shuffle(x)
```

## Arguments

- x:

  Output of
  [`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md).

## Value

A ggplot object.

## Examples

``` r
# See ?compute_label_shuffle
```
