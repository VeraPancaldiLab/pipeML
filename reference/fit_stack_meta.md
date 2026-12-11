# Meta-learner of the stacked ensemble

Internal helpers of
[`build_stacked_model()`](https://verapancaldilab.github.io/pipeML/reference/build_stacked_model.md):
`fit_stack_meta()` fits a logistic regression with non-negative
coefficients and a small ridge penalty on the predicted probabilities of
the base models; `predict_stack_meta()` returns the probability of
`"yes"`.

## Usage

``` r
fit_stack_meta(z, y)

predict_stack_meta(meta, z)
```

## Arguments

- z:

  Data frame or matrix of predicted probabilities (samples x base
  models).

- y:

  Factor (`"no"`/`"yes"`) with the outcome of the samples.

- meta:

  A fit returned by `fit_stack_meta()`.

## Value

`fit_stack_meta()`: a `glmnet` fit, or `NULL` if it cannot be fitted
(for example a single class, or fewer than 2 samples of a class).
`predict_stack_meta()`: a numeric vector.
