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

  Data frame or matrix of the test samples (samples in rows, features in
  columns): the same kind of table as `features_train` of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  with the same columns; other columns are ignored. With
  `custom_features` (e.g.
  [`prepare_pca_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_pca_folds.md)),
  give the table the fold function received at training (e.g. the gene
  expression of the test samples), not the features it built (e.g. the
  principal components):
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  builds them with what was learned on the training samples. If
  `custom_features` has no `test` function, give the built features
  instead.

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
