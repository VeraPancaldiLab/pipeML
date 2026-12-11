# Function building the test features with covariates and imputation

Internal helper of
[`setup_covariates()`](https://verapancaldilab.github.io/pipeML/reference/setup_covariates.md):
the returned function (stored in `$Model$Test_features`) takes the
covariates out of the test data, builds the other features with
`test_construction_fun` (if given), adds the coded covariates back and
applies the imputation learned on all training samples
([`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md)).

## Usage

``` r
covariate_test_fun(test_construction_fun, levels)
```

## Arguments

- test_construction_fun:

  Function given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  or `NULL`.

- levels:

  Levels of the covariates
  ([`encode_covariates()`](https://verapancaldilab.github.io/pipeML/reference/encode_covariates.md)),
  or `NULL` without covariates.

## Value

A function `function(custom_output, test_data)`.
