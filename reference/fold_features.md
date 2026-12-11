# Features built inside each fold from a fit and a project function

Builds the `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
from two functions: `fit()`, which learns the features on the training
samples (for example principal components, co-expression modules or cell
subgroups), and `project()`, which computes the same features for other
samples with what `fit()` learned. pipeML calls `fit()` on the training
samples of each cross-validation fold and `project()` on its validation
samples, so the validation samples never influence the features; then
`fit()` on all the training samples for the final model, and `project()`
on new samples in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html).

## Usage

``` r
fold_features(
  fit,
  project,
  fixed = list(),
  tunable = list(),
  sample_data = list()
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

## Value

A list with `build` (the fold construction function), `test` (the
function building the features of new samples) and `tunable`, to give to
`custom_features`.

## Details

The outcome is never given to `fit()` unless it has an argument `y`, and
`project()` never receives it. pipeML stops with an error if `fit()` or
`project()` fails in a fold (with the fold and the parameter values), if
`project()` does not return the columns of `fitted$features`, or if a
feature is a copy of the outcome. The folds are built one after the
other, or in parallel with the plan set with
[`future::plan()`](https://future.futureverse.org/reference/plan.html);
random numbers are drawn from the session (call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
with the same results in parallel.

## Examples

``` r
# Principal components learned on the training samples of each fold
pca_folds <- fold_features(
  fit = function(x, n_pc = 3) {
    pca <- stats::prcomp(x, center = TRUE, scale. = TRUE)
    list(features = pca$x[, seq_len(n_pc), drop = FALSE], pca = pca)
  },
  project = function(fitted, x) {
    stats::predict(fitted$pca, x)[, colnames(fitted$features), drop = FALSE]
  },
  tunable = list(n_pc = c(2, 4)))

# \donttest{
data <- pipeML::data_example_classification
X <- data[, setdiff(colnames(data), "target")]
set.seed(123)
res <- train_models(X, target_var = data$target, task_type = "classification", positive_class = "1",
                    methods = c("LASSO", "KNN"), k_folds = 3, n_rep = 1,
                    custom_features = pca_folds)
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> 
#> Running KNN ....................
#> Best ML model found:  LASSO 
#> Returning model trained
res$Custom_output$Parameters
#>   n_pc
#> 1    4
# }
```
