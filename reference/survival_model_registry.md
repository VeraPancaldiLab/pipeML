# Survival models available in pipeML

Internal helper: the survival models trained by
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
in their training order, with the packages their engine needs.
`select_survival_models()` checks the names given in `methods` and the
packages.

## Usage

``` r
survival_model_registry()

select_survival_models(methods = NULL, tune_grids = NULL)
```

## Arguments

- methods:

  Character vector of model names, or `NULL` for all of them.

- tune_grids:

  Named list of grids (data frames); their names must be models of
  `methods`.

## Value

`survival_model_registry()`: a named list (model name -\> packages).
`select_survival_models()`: the names of the models to train. With
`methods = NULL`, models whose packages are missing are skipped with a
warning; a model named in `methods` whose packages are missing stops
with an error.
