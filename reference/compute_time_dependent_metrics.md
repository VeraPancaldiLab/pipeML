# Time-dependent AUC, Brier score and integrated Brier score of survival predictions (Internal)

Evaluates the predicted survival probabilities of a model at given
times, with yardstick:

- AUC(t)
  ([`yardstick::roc_auc_survival()`](https://yardstick.tidymodels.org/reference/roc_auc_survival.html)):
  how well the model separates the samples with an event by time t from
  those still event-free at t;

- Brier score at t
  ([`yardstick::brier_survival()`](https://yardstick.tidymodels.org/reference/brier_survival.html)):
  squared difference between the predicted survival probability at t and
  the observed status at t (0 = perfect; it measures calibration and
  discrimination);

- integrated Brier score (IBS,
  [`yardstick::brier_survival_integrated()`](https://yardstick.tidymodels.org/reference/brier_survival_integrated.html)):
  Brier score averaged over a grid of `n_grid` times from 0 to the
  largest of `eval_times`.

Censored samples are weighted by the inverse probability of censoring,
estimated on the training samples of the model
([`parsnip::.censoring_weights_graf()`](https://parsnip.tidymodels.org/reference/censoring_weights.html)).
The IBS of the Kaplan-Meier curve of the training samples (the same
prediction for every sample) is the reference: a useful model has a
lower IBS. 95% confidence intervals come from `n_boot` bootstrap
resamples stratified by event (as
[`compute_cindex_ci()`](https://verapancaldilab.github.io/pipeML/reference/compute_cindex_ci.md)),
drawn from the random numbers of the session.

## Usage

``` r
compute_time_dependent_metrics(
  model_fit,
  data,
  train_data,
  eval_times = NULL,
  n_boot = 1000,
  n_grid = 20
)
```

## Arguments

- model_fit:

  Fitted survival workflow (`$finalModel` of a survival model of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).

- data:

  Data frame with the features and the columns `time` and `event` of the
  samples to evaluate.

- train_data:

  Training data of the model (`$trainingData`, with `time` and `event`).

- eval_times:

  Numeric vector of times (in the unit of `time`). `NULL`: the 25th,
  50th and 75th percentiles of the event times of the training samples.

- n_boot:

  Integer. Number of bootstrap resamples. Default: 1000.

- n_grid:

  Integer. Number of times of the IBS grid. Default: 20.

## Value

A list with `time_metrics` (data frame: `eval_time`, `auc`, `auc_lower`,
`auc_upper`, `brier`, `brier_lower`, `brier_upper`; `NaN` at a time
without events or without event-free samples), `ibs`, `ibs_lower`,
`ibs_upper` and `ibs_reference` (IBS of the Kaplan-Meier curve of the
training samples) and `ibs_pvalue` (one-sided paired bootstrap p-value
of the IBS against that reference,
`(1 + #resamples where the model is not better) / (n_boot + 1)`).
