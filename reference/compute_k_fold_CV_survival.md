# Repeated K-fold Cross-Validation for Survival Models (Internal)

Performs repeated k-fold (or leave-one-cohort-out) cross-validation with
hyperparameter tuning of the survival models, using the **tidymodels**
ecosystem, then trains every model on all training samples with its
tuned hyperparameters and selects the one with the best cross-validation
C-index.

## Usage

``` r
compute_k_fold_CV_survival(
  df_features,
  df_outcome,
  outcome_col,
  event_col,
  k_folds,
  n_rep,
  ncores,
  return = FALSE,
  LODO = FALSE,
  batch_id = NULL,
  fold_construction_fun = NULL,
  fold_construction_args_fixed = NULL,
  fold_construction_args_tunable = NULL,
  output_dir = "Results",
  inner_cv = "kfold",
  methods = NULL,
  tune_grids = NULL,
  stacking = FALSE,
  search = "grid",
  tune_length = 10,
  covariates = NULL
)
```

## Arguments

- df_features:

  Data frame of predictor variables (features). With `LODO = TRUE` or
  `inner_cv = "leave_one_cohort_out"`, it also contains the cohort
  column named by `batch_id`.

- df_outcome:

  Data frame of survival outcomes (time and event columns).

- outcome_col, event_col:

  Names of the time and event columns: must be `"time"` and `"event"`.

- k_folds:

  Integer. Number of folds for K-fold CV.

- n_rep:

  Integer. Number of repeated CV iterations.

- ncores:

  Integer. Number of CPU cores: the folds of each model run in parallel.
  `NULL` or 1: the plan set with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  (sequential if none).

- return:

  Logical. Whether to save the plot of the cross-validation C-index in
  `output_dir`.

- LODO:

  Logical. If `TRUE`, the folds are stratified by cohort (`batch_id`)
  and event.

- batch_id:

  Character. Name of the column of `df_features` with the cohort. It is
  removed after the folds are built, so the cohort is not a predictor.

- fold_construction_fun, fold_construction_args_fixed,
  fold_construction_args_tunable:

  Optional fold construction function and its arguments (see the
  `custom_features` argument of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).
  It receives `data` (the features plus the `time` and `event` columns),
  `folds` and `bestune`.

- output_dir:

  Character. Folder of the C-index plot saved with `return = TRUE`.

- inner_cv:

  `"kfold"` or `"leave_one_cohort_out"` (one fold per cohort of
  `batch_id`).

- methods, tune_grids:

  Models to train and grids replacing their default ones (see
  [`select_survival_models()`](https://verapancaldilab.github.io/pipeML/reference/survival_model_registry.md)).

- stacking:

  Logical. Add a stacked ensemble of the models (`"STACK"`, see
  [`build_stacked_survival()`](https://verapancaldilab.github.io/pipeML/reference/build_stacked_survival.md)).

- search, tune_length:

  Grid or random search (see
  [`survival_grid()`](https://verapancaldilab.github.io/pipeML/reference/survival_grid.md)).

- covariates:

  Covariate columns, not penalized by the elastic-net Cox model.

## Value

A named list containing:

- `Model`:

  The selected model: a list with the same element names as a caret
  model of classification: the cross-validation results (`results`: one
  row per configuration; `pred`: out-of-fold predictions; `resample`:
  C-index of the selected configuration in each resample), the selected
  hyperparameters (`bestTune`), the workflow fitted on all training
  samples (`finalModel`) and its training data (`trainingData`: features
  plus `time` and `event`).

- `ML_Models`:

  All survival models (same structure), each trained on all training
  samples. Models without any configuration fitted and evaluated in
  every fold, or whose final fit failed, are excluded.

- `CV_metrics`:

  One row per model (`model`, `Mean_CINDEX`, `SD_CINDEX`: mean and SD of
  the C-index across resamples), best first.

- `Custom_output`:

  Only with `fold_construction_fun`: the custom output of the selected
  model, plus the selected feature parameters in `Parameters`.

- `Custom_output_per_model`:

  Only with tunable arguments: the custom output of each model.

## Details

Each model is evaluated on every fold, the folds of a model running in
parallel. The per-fold seeds are drawn from the random number state of
the session, so the results do not depend on `ncores`. A configuration
with a failed fit or an `NA` C-index in a fold is excluded
([`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md)).
With `fold_construction_fun`, the features of all training samples are
built once per combination of the tunable arguments selected by the
models.

## See also

[`compute_ml_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_ml_survival.md),
[`get_default_hyperparams()`](https://verapancaldilab.github.io/pipeML/reference/get_default_hyperparams.md),
[`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md)
