# Function training one task of run_models()

Internal helper of
[`run_models()`](https://verapancaldilab.github.io/pipeML/reference/run_models.md):
the returned function keeps only the models, grids, covariates and seed,
so each worker receives the data of its own task and not those of every
fold.

## Usage

``` r
task_fitter(ml_models, grids, covariates, seed, single_thread)
```

## Arguments

- ml_models, grids:

  Models
  ([`select_ml_models()`](https://verapancaldilab.github.io/pipeML/reference/select_ml_models.md))
  and their grids.

- covariates, seed:

  As in
  [`compute_custom_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_custom_k_fold_CV.md).

- single_thread:

  Logical: one thread for xgboost and ranger.

## Value

A function of one task.
