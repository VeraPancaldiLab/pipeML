# Perform repeated stratified k-fold cross-validation for model training and tuning

Internal function that performs repeated stratified k-fold
cross-validation to train and tune hyperparameters across multiple
machine learning models. Hyperparameters are tuned and the best model is
selected with the user-specified metric (AUROC or AUPRC).

## Usage

``` r
compute_k_fold_CV(
  train_data,
  k_folds,
  n_rep,
  metric = "AUROC",
  LODO = FALSE,
  ncores = NULL,
  return = FALSE,
  fold_construction_fun = NULL,
  fold_construction_args_fixed = NULL,
  fold_construction_args_tunable = NULL,
  inner_cv = "kfold",
  methods = NULL,
  custom_models = NULL,
  tune_grids = NULL,
  stacking = FALSE,
  output_dir = "Results",
  search = "grid",
  tune_length = 10,
  covariates = NULL
)
```

## Arguments

- train_data:

  A data frame containing predictor variables and a column named
  `target` corresponding to the response variable.

- k_folds:

  Integer. Number of folds used for k-fold cross-validation.

- n_rep:

  Integer. Number of repetitions of the k-fold cross-validation.

- metric:

  Character. Performance metric used for hyperparameter tuning and model
  selection: `"AUROC"` (default), `"AUPRC"`, `"Brier"` or `"LogLoss"`
  (see
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).

- LODO:

  Logical. If `TRUE`, the folds are stratified by cohort and by `target`
  (for Leave-One-Dataset-Out analyses). `train_data` must then contain a
  column named `dataset` with the cohort of each sample; it is removed
  before training.

- ncores:

  Integer. Number of cores used for parallel computation. If `NULL`
  (default), the plan set with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  is used (sequential if none). With `fold_construction_fun`, every
  model of every fold is trained in parallel (see
  [`run_models()`](https://verapancaldilab.github.io/pipeML/reference/run_models.md)).

- return:

  Logical. Whether to save the cross-validation performance plots in the
  `Results/` directory.

- fold_construction_fun:

  Function used to construct cross-validation folds. The function must
  accept a `bestune` argument, which is used internally to inject
  optimized parameters after hyperparameter tuning. If `bestune = NULL`,
  the function explores a parameter grid across folds (parallelized with
  `foreach`). If `bestune` is provided, the optimized parameters are
  applied to rebuild features on the full training data.

- fold_construction_args_fixed:

  List of arguments passed to `fold_construction_fun` that remain fixed
  during both cross-validation and final training.

- fold_construction_args_tunable:

  List of arguments passed to `fold_construction_fun` that define
  hyperparameters to be tuned during cross-validation. Each element
  should contain candidate values.

- inner_cv:

  Character. `"kfold"` (default): folds from `k_folds` and `n_rep`
  (stratified by cohort with `LODO = TRUE`). `"leave_one_cohort_out"`:
  one fold per cohort of the `dataset` column, trained on the other
  cohorts and validated on that cohort; `k_folds`, `n_rep` and `LODO`
  are not used.

- methods, custom_models, tune_grids:

  Models to train and their grids (see
  [`select_ml_models()`](https://verapancaldilab.github.io/pipeML/reference/select_ml_models.md)):
  built-in model names (`NULL`: all), additional caret models, and grids
  replacing the default ones.

- stacking:

  Logical. If `TRUE`, a stacked ensemble of the models is added
  (`"STACK"`, see
  [`build_stacked_model()`](https://verapancaldilab.github.io/pipeML/reference/build_stacked_model.md)).

- output_dir:

  Character. Folder of the plots saved with `return = TRUE`.

- search, tune_length:

  Grid (`"grid"`) or random (`"random"`, `tune_length` combinations per
  model) search of the hyperparameters (see
  [`model_grid()`](https://verapancaldilab.github.io/pipeML/reference/model_grid.md)).

- covariates:

  Names of the covariate columns (coded by
  [`encode_covariates()`](https://verapancaldilab.github.io/pipeML/reference/encode_covariates.md)),
  not penalized by the glmnet models
  ([`caret_train()`](https://verapancaldilab.github.io/pipeML/reference/caret_train.md)).

## Value

A list containing:

- `Model`: the selected machine learning model, trained on all training
  samples

- `ML_Models`: all trained machine learning models (models that predict
  the same value for all training samples are excluded)

- `CV_metrics`: mean and SD across the cross-validation folds of every
  metric of each model, sorted by `metric`

- `Custom_output`: output of `fold_construction_fun` for the selected
  model (only with a custom function)

- `Custom_output_per_model`: with tunable arguments of
  `fold_construction_fun`, its output for each model
