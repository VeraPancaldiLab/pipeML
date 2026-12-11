# Select the classification models to train

Internal helper of
[`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md):
builds the list of models to train from the built-in models
([`ml_model_registry()`](https://verapancaldilab.github.io/pipeML/reference/ml_model_registry.md)),
the models added by the user and the grids given by the user, and checks
that the packages of each model are installed.

## Usage

``` r
select_ml_models(methods = NULL, custom_models = NULL, tune_grids = NULL)
```

## Arguments

- methods:

  Character vector of built-in model names (see
  [`ml_model_registry()`](https://verapancaldilab.github.io/pipeML/reference/ml_model_registry.md)),
  or `NULL` for all of them. With `NULL`, models whose packages are not
  installed are skipped with a warning; models named in `methods` stop
  with an error instead.

- custom_models:

  Named list of additional caret models. Each element is either a caret
  method name (e.g. `"pls"`) or a list with `method` (a caret method
  name or a caret model definition list) and, optionally, `grid` (data
  frame of hyperparameter combinations).

- tune_grids:

  Named list of data frames: hyperparameter grids replacing the default
  grid of the models with these names.

## Value

A named list of models, each with `method`, `grid` (a key of
[`get_tune_grid()`](https://verapancaldilab.github.io/pipeML/reference/get_tune_grid.md),
a data frame, or `NULL` for caret's default grid of the method) and
`allow_parallel`.
