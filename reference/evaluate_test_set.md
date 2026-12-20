# Evaluate the selected model on test samples

Body of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
with the number of permutations of its chance level.

## Usage

``` r
evaluate_test_set(
  model,
  test_data,
  target_var = NULL,
  time_var = NULL,
  event_var = NULL,
  eval_times = NULL,
  output_dir = NULL,
  n_perm = 1000
)
```

## Arguments

- model:

  The output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (e.g. `res`). The task (classification or survival), the positive
  class and the decision threshold are taken from it.

- test_data:

  A data frame (or matrix) with the features of the test samples, in
  rows. It must contain all the features of the model (raw features if
  the model builds its test features, see `custom_features` in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md));
  other columns are ignored.

- target_var:

  Character, factor or numeric vector of true labels for the test set,
  in the order of the rows of `test_data`, with the values used in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (classification): without missing values, and with samples of both the
  positive class (given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md))
  and the other classes.

- time_var:

  Numeric vector of survival/follow-up times of the test samples, in the
  order of the rows of `test_data` (survival).

- event_var:

  Numeric vector of 0/1 event indicators of the test samples (1 = event,
  0 = censored; survival).

- eval_times:

  Numeric vector of follow-up times (survival only, in the unit of
  `time_var`) at which the time-dependent AUC and Brier score are
  computed. `NULL` (default): the 25th, 50th and 75th percentiles of the
  event times of the training samples. The integrated Brier score is
  computed from 0 to the largest time.

- output_dir:

  Character. Optional folder where the plots are saved (created if
  needed): ROC and precision-recall curves for classification,
  Kaplan-Meier curves of the risk groups for survival. `NULL` (default):
  nothing is saved.

- n_perm:

  Number of permutations for the chance level of the test AUROC
  (C-index). `0`: no chance level (used by
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  and
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md),
  which compute it for all the models together).

## Value

See
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).
