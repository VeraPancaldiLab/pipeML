# Hyperparameter grid of a survival model

Internal helper of
[`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md):
the grid given in `tune_grids`, the default grid
([`get_default_hyperparams()`](https://verapancaldilab.github.io/pipeML/reference/get_default_hyperparams.md),
all combinations) or, with `search = "random"`, `tune_length`
combinations drawn at random from a finer grid of the same ranges (20
values per hyperparameter).

## Usage

``` r
survival_grid(
  model,
  train_x,
  v,
  n_samples = nrow(train_x),
  search = "grid",
  tune_length = 10,
  tune_grids = NULL
)
```

## Arguments

- model:

  Model name.

- train_x:

  Training features (sizes `mtry`).

- v:

  Number of folds (caps `min_n`).

- n_samples:

  Number of training samples (caps `min_n`).

- search:

  `"grid"` or `"random"`.

- tune_length:

  Number of random combinations.

- tune_grids:

  Named list of user grids.

## Value

A data frame (one row per combination), or `NULL` for a model without
hyperparameters.
