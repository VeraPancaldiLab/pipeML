# Test values of the models trained on shuffled labels

Internal helper of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md):
AUROC (survival: C-index) of the model selected in each shuffle of
`train_models(shuffle_labels = TRUE)` on the test samples, against the
observed value of the model.

## Usage

``` r
shuffle_test(
  shuffle,
  observed_score,
  test_data,
  target_var,
  time_var,
  event_var,
  positive_class
)
```

## Arguments

- shuffle:

  `$Label_shuffle` of the output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- observed_score:

  Predictions of the model on the test samples.

- test_data, target_var, time_var, event_var:

  Test samples, as in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

- positive_class:

  Positive class of the model (classification).

## Value

See
[`shuffle_summary()`](https://verapancaldilab.github.io/pipeML/reference/shuffle_summary.md).
