# Set up the covariates, the imputation, the feature selection and the scaling of the training features

Internal helper of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).
The covariates are taken out of the features and coded as numbers
([`encode_covariates()`](https://verapancaldilab.github.io/pipeML/reference/encode_covariates.md)),
then added back. If covariates, imputation, feature selection or scaling
are used, the fold construction function is wrapped by
[`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
(unless it already is, as in
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)),
so that it only receives the other features, the covariates are added to
the features it builds, and the missing values are filled inside each
fold. The function building the test features (stored with the selected
model) does the same with what was learned on all training samples: it
is also set when the fold construction function was made by
[`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md).

## Usage

``` r
setup_covariates(
  features,
  covariates,
  impute,
  fold_construction_fun,
  test_construction_fun,
  scaling = "none",
  feature_selection = "none",
  independent_features = NULL
)
```

## Arguments

- features:

  Training features (samples in rows), with the covariate columns.

- covariates:

  Names of the covariate columns of `features`, or `NULL`.

- impute:

  `"none"` or `"median"`.

- fold_construction_fun, test_construction_fun:

  Functions given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  or `NULL`.

- scaling, feature_selection:

  See
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- independent_features:

  Names of numeric columns of `features` that skip the fold construction
  function (see
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
  or `NULL`.

## Value

A list with `features` (other features and coded covariates),
`fold_fun`, `test_fun`, `covariates` (names of the coded covariate
columns) and `levels` (levels of each categorical covariate, `NULL` for
numeric ones).
