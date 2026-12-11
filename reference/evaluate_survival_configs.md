# Evaluate every hyperparameter combination of a survival model on one fold

Internal helper of
[`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md):
fits the model with each combination of `grid` on `train` and computes
the C-index on `test`.

## Usage

``` r
evaluate_survival_configs(
  train,
  test,
  row_index,
  method,
  grid,
  resample,
  params = NULL,
  covariates = NULL
)
```

## Arguments

- train, test:

  Training and held-out data (features plus `time` and `event`).

- row_index:

  Row of each held-out sample in the training data of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- method:

  Model name.

- grid:

  Hyperparameter grid
  ([`survival_grid()`](https://verapancaldilab.github.io/pipeML/reference/survival_grid.md)),
  or `NULL`.

- resample:

  Fold name.

- params:

  Optional one-row data frame with the values of the tunable arguments
  of the fold function.

- covariates:

  Covariate columns (not penalized by the elastic-net Cox model).

## Value

A data frame with one row per held-out sample and combination
(`predictions`: risk score, `model`, `Resample`, `rowIndex`, the
hyperparameters, `c_index`), or one row with `fit_error` for a failed
fit.
