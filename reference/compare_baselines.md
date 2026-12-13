# Compare the main model with the baselines on the same test samples

Internal helper of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
AUROC (survival: C-index) of the main model and of each baseline, and
the difference between the main model and each baseline, with 95%
intervals from 1000 paired bootstrap resamples (the same resamples for
all the models, stratified by class or by event). The p-value of a
difference is two-sided: twice the share of resamples on the other side
of 0, `2 * (1 + min(#d <= 0, #d >= 0)) / (B + 1)`, at most 1.

## Usage

``` r
compare_baselines(
  res,
  main_score,
  test_data,
  target_var,
  time_var,
  event_var,
  B = 1000
)
```

## Arguments

- res:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  with `$Baselines`.

- main_score:

  Predictions of the main model on the test samples (probability of the
  positive class or risk).

- test_data, target_var, time_var, event_var:

  Test samples, as in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

- B:

  Number of bootstrap resamples.

## Value

A data frame (see
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)),
with the bootstrap values in `attr(, "boot")`.
