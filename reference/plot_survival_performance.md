# Kaplan-Meier curves and time-dependent AUC of survival predictions

Draws, for one or several survival models on test data, the Kaplan-Meier
curves of the predicted risk groups (with the number of samples at risk,
the log-rank test and the C-index with its 95% confidence interval) and
the time-dependent AUC at the evaluation times of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
(with its 95% confidence intervals). For classification predictions, use
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md).

## Usage

``` r
plot_survival_performance(
  x,
  models = NULL,
  cohort = NULL,
  n_groups = 2,
  threshold = NULL,
  output_dir = NULL
)
```

## Arguments

- x:

  Survival output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (one model),
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
  (several models on the same test set) or
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  (several held-out cohorts). The observed times and events of the test
  samples are taken from `x`.

- models:

  Character vector. Names of the models to draw (in any case). With the
  output of
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md):
  `NULL` (default) draws all the models. With the output of
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
  a single model, drawn in every held-out cohort; with `cohort`, the
  models drawn in that cohort. Not used with the output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (one model).

- cohort:

  Character. Only with the output of
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
  the name of one held-out cohort, whose predictions are drawn for every
  model (or the models of `models`). With neither `models` nor `cohort`,
  the selected model of each held-out cohort is drawn (`x$Predictions`).

- n_groups:

  Integer. Number of risk groups of the Kaplan-Meier curves (default 2).
  It must be at least 2 and not larger than the number of samples. With
  2 groups and no `threshold`, the groups of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  are drawn (`$Threshold_metrics$Threshold`: the threshold chosen by
  `train_models(threshold = )`, or the median risk score of the test
  samples). With more groups, the groups are quantiles of the predicted
  risk scores, labelled Low/Medium/High risk (3 groups) or Group 1
  (lowest risk) to Group n (highest risk).

- threshold:

  Number. Optional risk score separating the low-risk and high-risk
  groups (samples with a risk score of at least `threshold` are high
  risk), the same for every model drawn. With `threshold`, `n_groups` is
  not used. `NULL` (default): see `n_groups`.

- output_dir:

  Character. Optional folder where the plots are saved (created if
  needed): `Survival_KM.pdf` (`Survival_KM_<model or cohort>.pdf` with
  several predictions) and `Time_AUC.pdf`. `NULL` (default): nothing is
  saved; the plots are only returned.

## Value

Invisibly, a list with:

- `KM`:

  The Kaplan-Meier curves: a `km_plot` object (a list of two ggplot
  objects that can be customized, `plot`, the curves, and `table`, the
  number at risk; printing it draws both together), or with several
  predictions a list of them named by model or cohort.

- `AUC`:

  The time-dependent AUC (ggplot object), one line per model or cohort;
  the dashed line is a random prediction.

## Details

The risk groups are formed from the predicted risk scores: a higher risk
score means the event is expected sooner (see "Survival risk score" in
[`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
so the curve of the high-risk group is expected to drop faster.

When the predictions take few distinct values (e.g. tree-based models)
and some quantiles are equal, samples with the same prediction are kept
in the same group. Fewer groups than `n_groups` can then be formed (with
a message). When the risk groups cannot be formed (all samples predicted
with the same risk, or all on the same side of the threshold), that
model has no Kaplan-Meier curves (`NULL`, with a warning). Samples
without a prediction (`NA`) are left out of the Kaplan-Meier curves,
with a message.

## See also

[`plot_classification_performance`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
for classification predictions.

## Examples

``` r
if (FALSE) { # \dontrun{
# res_survival: output of train_models(task_type = "survival")
pred <- compute_prediction(model = res_survival,
                           test_data = X_test,
                           time_var = time_test,
                           event_var = event_test)
plots <- plot_survival_performance(pred)
plots$KM
plots$AUC
plot_survival_performance(pred, n_groups = 3)$KM

pred_models <- compute_prediction_models(res_survival, X_test, time_var = time_test, event_var = event_test)
plot_survival_performance(pred_models)$AUC # one line per model
} # }
```
