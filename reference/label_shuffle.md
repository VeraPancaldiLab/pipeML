# Body of compute_label_shuffle()

Internal: the same with a number of shuffles (100 in
[`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md);
fewer in the tests).

## Usage

``` r
label_shuffle(
  res,
  features_train,
  test_data,
  target_var,
  time_var,
  event_var,
  n_shuffles
)
```

## Arguments

- res:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).
  Its arguments are stored with it and used again (baselines excepted).

- features_train:

  The training features given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- test_data:

  Optional test features, as in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

- target_var, time_var, event_var:

  Outcome of the test samples, as in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (only with `test_data`).

- n_shuffles:

  Number of shuffles.

## Value

See
[`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md).
