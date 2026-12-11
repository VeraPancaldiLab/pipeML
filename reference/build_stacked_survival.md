# Build a stacked ensemble of the trained survival models

Internal function used by
[`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md)
when `stacking = TRUE`. The meta-learner is a Cox model with
non-negative coefficients and a small ridge penalty (`glmnet`,
`family = "cox"`, `alpha = 0`, `lambda = 0.001`, `lower.limits = 0`) on
the risk scores of the base models, each centred and scaled (the models'
risk scores are on different scales), so the ensemble is a weighted
combination of the base models.

## Usage

``` r
build_stacked_survival(models, outcome, tunable = FALSE)
```

## Arguments

- models:

  Named list of the final survival models (output of
  [`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md)),
  with their out-of-fold risk scores in `$pred` and the fitted workflow
  in `$finalModel`.

- outcome:

  Data frame with the `time` and `event` of the training samples (rows =
  `rowIndex`).

- tunable:

  Logical. `TRUE` if the fold construction function had tunable
  arguments: the base models may then use different features, so no
  ensemble is built.

## Value

A model (same structure as the other survival models, `model = "STACK"`)
whose `finalModel` is a `pipeml_survival_stack` (base workflows,
meta-learner, baseline hazard), with the weights of the base models in
`$Stack_weights`; or `NULL` (with a warning) when no ensemble can be
built.

## Details

As in classification
([`build_stacked_model()`](https://verapancaldilab.github.io/pipeML/reference/build_stacked_model.md)),
the meta-learner is trained on the out-of-fold risk scores of the base
models (selected hyperparameters), and its cross-validation C-index is
estimated on the same resamples: for each resample, it is trained on the
out-of-fold risk scores of the other samples of the same repeat. This
estimate is slightly optimistic, because the base models'
hyperparameters were selected on these resamples.

The final ensemble combines the base models trained on all training
samples with a meta-learner trained on the out-of-fold risk scores of
all samples (averaged over the repeats). Its survival probabilities come
from the Breslow estimate of the baseline cumulative hazard on these
out-of-fold scores: `S(t | x) = exp(-H0(t) exp(lp(x)))`.
