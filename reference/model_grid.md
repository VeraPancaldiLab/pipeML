# Hyperparameter grid of one model

Internal helper: the grid of a model selected by
[`select_ml_models()`](https://verapancaldilab.github.io/pipeML/reference/select_ml_models.md),
computed once from `data` (the training features and `target`). The same
grid is used in every fold, in both cross-validation paths.

## Usage

``` r
model_grid(spec, data, search = "grid", tune_length = 10)
```

## Arguments

- spec:

  One element of the output of
  [`select_ml_models()`](https://verapancaldilab.github.io/pipeML/reference/select_ml_models.md).

- data:

  Data frame with the features and a `target` column, used by
  data-dependent grids.

- search:

  `"grid"`: the fixed grid of
  [`get_tune_grid()`](https://verapancaldilab.github.io/pipeML/reference/get_tune_grid.md)
  (custom models without a grid: caret's default grid, 3 values per
  hyperparameter). `"random"`: `tune_length` random combinations drawn
  by caret's random search over each hyperparameter's range (lasso and
  ridge keep `alpha` at 1 and 0; treebag has no hyperparameter). Grids
  given by the user are used as they are in both cases.

- tune_length:

  Integer. Number of random combinations with `search = "random"` (fewer
  if some are drawn twice).

## Value

A data frame with one row per hyperparameter combination.
