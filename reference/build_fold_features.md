# Fold construction function of fold_features()

Internal: the body of
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md),
with `per_sample` for the ready-made `prepare_*_folds()` functions.

## Usage

``` r
build_fold_features(
  fit,
  project,
  fixed = list(),
  tunable = list(),
  sample_data = list(),
  per_sample = NULL
)
```

## Arguments

- fit:

  A function `function(x, ...)`. `x`: the features of the training
  samples (samples in rows, without the outcome). It returns a list with
  an element `features`: the new features of these samples (one row per
  sample, in the order of `x`), and anything else `project()` needs (for
  example the learned structure). Its other arguments are given in
  `fixed`, `tunable` or `sample_data`. Two argument names are reserved:
  `y` receives the outcome of the training samples (a factor with levels
  `"no"`, `"yes"`, `"yes"` being the positive class, or a
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html)
  object), for features that use the outcome (for example genes selected
  by differential expression); `cohort` receives their cohort
  (`batch_var`). Give them only if the features need them.

- project:

  A function `function(fitted, x)`. `fitted`: the list returned by
  `fit()`; `x`: the features of other samples. It returns their new
  features, with the columns of `fitted$features`. An optional argument
  `cohort` receives the cohort of the samples during the
  cross-validation (`NULL` for new samples).

- fixed:

  Named list of values of arguments of `fit()`.

- tunable:

  Named list of candidate values of arguments of `fit()`: every
  combination is evaluated, together with the hyperparameters of the
  models, and the selected values are in `res$Custom_output$Parameters`.
  Each fold builds its features once per combination, shared by all the
  models.

- sample_data:

  Named list of objects with one entry per sample, passed to the
  arguments of `fit()` of the same names, restricted to the samples it
  receives (for example the raw counts when the features are cell type
  proportions). Vectors are matched to the samples by name (or by
  position, in the order of the rows of the features, if they have no
  names); matrices and data frames by their row names or, if those are
  not the sample names, their column names (genes x samples). They are
  only given to `fit()`: `project()` must build the features of new
  samples from their features alone.

- per_sample:

  `NULL` or a function `function(x)` for features that each sample gets
  from its own data alone (see
  [`sample_independent()`](https://verapancaldilab.github.io/pipeML/reference/sample_independent.md)).
  It returns one row per sample of `x`. It is called once on all the
  training samples, before the folds, and its columns are added to those
  of `fit()` (training samples) and `project()` (validation samples) in
  each fold; it is called on new samples by `test`. `fit()` may then
  build no feature.

## Value

As
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md).
