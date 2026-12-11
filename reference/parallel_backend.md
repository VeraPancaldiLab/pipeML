# Parallel backend of the cross-validation

Internal helper: the parallel loops of pipeML (caret's resamples,
survival folds) run with foreach on the future framework (doFuture).
With `ncores > 1`, `ncores` local workers are started for the call
([`future::multisession`](https://future.futureverse.org/reference/multisession.html)).
Otherwise the plan set by the user with
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
is used (for example
[`future::multisession`](https://future.futureverse.org/reference/multisession.html)
or a cluster scheduler with future.batchtools), and the loops run
sequentially if no plan was set. The previous plan and foreach backend
are restored when the calling function exits, also on error (before
2026-12-08:
[`parallel::makeCluster()`](https://rdrr.io/r/parallel/makeCluster.html)
with doParallel).

## Usage

``` r
parallel_backend(ncores, envir = parent.frame())
```

## Arguments

- ncores:

  Number of local workers, or `NULL` (or 1) to use the plan set by the
  user.

- envir:

  Environment of the calling function: the settings are restored when it
  exits.

## Value

`TRUE` if the loops run in parallel, `FALSE` otherwise.
