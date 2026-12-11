# Deprecated functions

These functions still work, with a deprecation warning, and accept the
arguments of pipeML before 0.0.3:

- `compute_features.training.ML()`: use
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- `train_and_predict()` and `compute_features.ML()`: use
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  then
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

- `compute_LODO.ML()`: use
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).

- `compute_permutation_auroc()`: the chance level is returned by
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (`Chance_pvalue` of `$Performance`),
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md),
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  and
  [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md).

Their old arguments are translated: `trait.positive` to
`positive_class`; `fold_construction_fun`,
`fold_construction_args_fixed`, `fold_construction_args_tunable`,
`test_construction_fun` and `fold_cohort_arg` to `custom_features`;
`return = TRUE` to `output_dir` (`"Results"` if not given);
`search = "random"` with `tune_length` to `random_search`;
`threshold = "sensitivity"` or `"specificity"` with `threshold_target`
to `c(sensitivity = )` or `c(specificity = )`; `seed` to a call inside
[`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html).
`LODO = FALSE` drops `batch_var` (the folds are then not stratified by
cohort, as before), and `file_name`, `file.name`, `preprocess`,
`cv_summary` (the mean is always used), `task_type` (of the prediction
functions), `constant_sd`, `n_groups`, `build_features`, `width` and
`height` are ignored. `compute_LODO.ML()` returns the output of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
restricted as before: `held_out` keeps only those cohorts, and without
`all_models = TRUE` `Performance` keeps the rows of the selected models
only (without `Model_predictions`; the chance level is `Chance_pvalue`,
adjusted for all the models of the cohort); `n_features` is ignored
(`feature_selection = "auc"` keeps 20 features).

## Usage

``` r
compute_features.training.ML(...)

train_and_predict(...)

compute_features.ML(...)

compute_LODO.ML(...)

compute_permutation_auroc(...)
```

## Arguments

- ...:

  Arguments of the old function.

## Value

The output of the new function; for `train_and_predict()` and
`compute_features.ML()`, the list they returned before (`Model`, the
output of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
and the test performance).
