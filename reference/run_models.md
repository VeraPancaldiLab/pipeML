# Train the models of the custom folds

Internal helper of
[`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md):
trains every task (one model on one fold, for one combination of the
tunable arguments of the fold function), on the workers of the backend
started by
[`parallel_backend()`](https://verapancaldilab.github.io/pipeML/reference/parallel_backend.md)
when `parallel` is `TRUE`, one task per worker at a time (models with
the largest grids first), otherwise one after another. On the workers,
xgboost and ranger use one thread each (their results do not depend on
the number of threads). Each fit sets its own seed
([`fit_seed()`](https://verapancaldilab.github.io/pipeML/reference/fit_seed.md)),
so the results do not depend on the number of workers.

## Usage

``` r
run_models(tasks, ml_models, grids, covariates, seed, parallel)
```

## Arguments

- tasks:

  List of tasks: `data` (fold data), `fold` (position of the fold, for
  [`fit_seed()`](https://verapancaldilab.github.io/pipeML/reference/fit_seed.md))
  and `name` (model).

- ml_models, grids:

  Models
  ([`select_ml_models()`](https://verapancaldilab.github.io/pipeML/reference/select_ml_models.md))
  and their grids.

- covariates, seed:

  As in
  [`compute_custom_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_custom_k_fold_CV.md).

- parallel:

  Logical, from
  [`parallel_backend()`](https://verapancaldilab.github.io/pipeML/reference/parallel_backend.md).

## Value

A list with the output of
[`compute_custom_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_custom_k_fold_CV.md)
for each task, in the order of `tasks`.

## Details

`future.seed = NULL` leaves the generator of the workers untouched
(Mersenne-Twister): each fit sets its own seed right before it.
`future.seed = TRUE` would switch the workers to L'Ecuyer-CMRG, which
[`set.seed()`](https://rdrr.io/r/base/Random.html) keeps, and change the
result of every model that uses random numbers.
