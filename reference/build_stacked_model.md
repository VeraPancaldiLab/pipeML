# Build a stacked ensemble of the trained classification models

Internal function used by
[`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md)
when `stacking = TRUE`. A meta-learner combines the predicted
probabilities of the base models (the models kept after the
constant-prediction filter). It is a logistic regression with
non-negative coefficients and a small ridge penalty (`glmnet`,
`alpha = 0`, `lambda = 0.001`, `lower.limits = 0`), so the ensemble is a
weighted combination of the base models.

## Usage

``` r
build_stacked_model(base_models, target, final_data, metric, tunable = FALSE)
```

## Arguments

- base_models:

  Named list of the final caret `train` objects of the base models, with
  their out-of-fold predictions in `$pred` and the selected
  hyperparameters in `$bestTune`.

- target:

  Factor (`"no"`/`"yes"`) with the outcome of the training samples,
  indexed by the `rowIndex` of the predictions.

- final_data:

  Data frame on which the base models were trained (features and
  `target`).

- metric:

  Passed to
  [`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md).

- tunable:

  Logical. `TRUE` if the fold construction function had tunable
  arguments: each base model may then use different features, so no
  ensemble is built.

## Value

A caret `train` object with `method = "stack"`, the cross-validation
results of the ensemble in `$pred`, `$resample` and `$results`, and the
weights of the base models in `$Stack_weights`; or `NULL` (with a
warning) when no ensemble can be built.

## Details

The meta-learner is trained on the out-of-fold predictions of the base
models (with their selected hyperparameters), never on predictions of
samples they were trained on. Its cross-validation performance is
estimated with the same resamples as the base models: for each resample,
the meta-learner is trained on the out-of-fold predictions of the other
samples of the same repeat and predicts the samples of that resample. As
in H2O's stacked ensembles, this estimate is slightly optimistic,
because the base models' hyperparameters were also selected on these
resamples.

The final ensemble combines the base models trained on all training
samples with a meta-learner trained on the out-of-fold predictions of
all samples (averaged over the repeats).
