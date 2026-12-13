# Train the baseline models

Internal helper of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md):
each baseline is trained with the same arguments as the main model, on
its own variables (categorical ones coded as 0/1 columns, as covariates;
a single column is given twice, since glmnet needs two), without custom
features or feature selection, and from the same random number state, so
that it gets the same cross-validation folds. Its `Test_features` codes
the variables of new samples in the same way.

## Usage

``` r
train_baselines(baselines, features, arguments)
```

## Arguments

- baselines:

  Named list: column names of `features`, or data frames of other
  variables of the same samples.

- features:

  Training features of the main model.

- arguments:

  Arguments of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

## Value

A named list of `pipeml_fit` objects (`NULL` if none could be trained).
A baseline whose training fails (e.g. every model predicts the same
value) is skipped with a warning.
