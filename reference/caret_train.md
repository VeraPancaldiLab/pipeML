# Train a caret model, with pipeML's xgbTree and spls definitions

Internal wrapper around
[`caret::train()`](https://rdrr.io/pkg/caret/man/train.html) that
replaces `method = "xgbTree"` with
[`xgbtree_model()`](https://verapancaldilab.github.io/pipeML/reference/xgbtree_model.md)
and `method = "spls"` with
[`spls_model()`](https://verapancaldilab.github.io/pipeML/reference/spls_model.md),
and keeps the caret name as the `method` of the returned object.

## Usage

``` r
caret_train(form, ..., method, covariates = NULL)
```

## Arguments

- form:

  Formula (`target ~ .`).

- ...:

  Arguments passed to
  [`caret::train()`](https://rdrr.io/pkg/caret/man/train.html).

- method:

  Character. caret method name.

- covariates:

  Names of the clinical covariate columns of `data`. With
  `method = "glmnet"` (LASSO, RIDGE, GLMNET) they get a penalty factor
  of 0: they are not shrunk and are always kept, with all the dummy
  columns of a categorical covariate together.

## Value

A caret `train` object.
