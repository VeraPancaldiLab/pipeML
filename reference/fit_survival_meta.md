# Meta-learner of the survival stacked ensemble

Internal helpers of
[`build_stacked_survival()`](https://verapancaldilab.github.io/pipeML/reference/build_stacked_survival.md):
`fit_survival_meta()` centres and scales the risk scores of the base
models and fits a Cox model with non-negative coefficients and a small
ridge penalty; `survival_meta_lp()` returns its linear predictor;
`breslow_cumhaz()` estimates the baseline cumulative hazard;
`stack_linear_predictor()` and `stack_survival()` predict new samples
with the ensemble.

## Usage

``` r
fit_survival_meta(z, y)

survival_meta_lp(meta, z)

breslow_cumhaz(time, event, lp)

stack_linear_predictor(stack, data)

stack_survival(stack, data, times)
```

## Arguments

- z:

  Data frame or matrix of risk scores (samples x base models).

- y:

  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) object
  of the samples.

- meta:

  A fit returned by `fit_survival_meta()`.

- time, event, lp:

  Outcome and linear predictor of the training samples.

- stack:

  A `pipeml_survival_stack` object.

- data:

  New samples (features).

- times:

  Times at which the survival probabilities are predicted.

## Value

`fit_survival_meta()`: a list with `center`, `scale` and `weights`, or
`NULL` if it cannot be fitted (fewer than 2 events).
`survival_meta_lp()`, `stack_linear_predictor()`: numeric vectors
(higher = higher risk). `breslow_cumhaz()`: a data frame (`time`,
`cumhaz`). `stack_survival()`: a list with one tibble (`.eval_time`,
`.pred_survival`) per sample.
