# Compute Prediction Metrics for a Trained Machine Learning Model

Applies a trained model to a test set and evaluates it. For
classification, it computes AUROC and AUPRC with bootstrap confidence
intervals, and Accuracy, Sensitivity, Specificity, Precision, Recall, F1
score and MCC at each probability threshold. For survival, it predicts
risk scores and computes the C-index, the time-dependent AUC and Brier
scores, and compares the low-risk and high-risk groups.

## Usage

``` r
compute_prediction(
  model,
  test_data,
  target_var = NULL,
  time_var = NULL,
  event_var = NULL,
  eval_times = NULL,
  output_dir = NULL
)
```

## Arguments

- model:

  The output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (e.g. `res`). The task (classification or survival), the positive
  class and the decision threshold are taken from it.

- test_data:

  Data frame or matrix of the test samples (samples in rows, features in
  columns): the same kind of table as `features_train` of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  with the same columns; other columns are ignored. With
  `custom_features` (e.g.
  [`prepare_pca_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_pca_folds.md)),
  give the table the fold function received at training (e.g. the gene
  expression of the test samples), not the features it built (e.g. the
  principal components): `compute_prediction()` builds them with what
  was learned on the training samples. If `custom_features` has no
  `test` function, give the built features instead.

- target_var:

  Character, factor or numeric vector of true labels for the test set,
  in the order of the rows of `test_data`, with the values used in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (classification): without missing values, and with samples of both the
  positive class (given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md))
  and the other classes.

- time_var:

  Numeric vector of survival/follow-up times of the test samples, in the
  order of the rows of `test_data` (survival).

- event_var:

  Numeric vector of 0/1 event indicators of the test samples (1 = event,
  0 = censored; survival).

- eval_times:

  Numeric vector of follow-up times (survival only, in the unit of
  `time_var`) at which the time-dependent AUC and Brier score are
  computed. `NULL` (default): the 25th, 50th and 75th percentiles of the
  event times of the training samples. The integrated Brier score is
  computed from 0 to the largest time.

- output_dir:

  Character. Optional folder where the plots are saved (created if
  needed): ROC and precision-recall curves for classification,
  Kaplan-Meier curves of the risk groups for survival. `NULL` (default):
  nothing is saved.

## Value

A list with the same elements for classification and survival (and one
more for each):

- `Performance`:

  Data frame with one row per metric: `Metric`, its value on the test
  samples (`Estimate`), its 95% bootstrap confidence interval (`Lower`,
  `Upper`) and `Baseline`, the value of a model without information.
  Classification: `AUROC`, `AUPRC` (the higher, the better), `Brier` and
  `LogLoss` (the lower, the better: they measure how close the
  probabilities are to the observed classes); the baseline model gives
  every sample the proportion of positives of the test samples (AUROC
  0.5, AUPRC = that proportion). Survival: `CINDEX` (C-index, the
  higher, the better; baseline 0.5) and `IBS` (integrated Brier score of
  the predicted survival probabilities, from 0 to the largest of
  `eval_times`; the lower, the better); the baseline model gives every
  sample the Kaplan-Meier curve of the training samples. A useful model
  beats its baseline. `Chance_pvalue` is the one-sided p-value of the
  model being no better than its baseline (below 0.05: better than the
  baseline). AUROC, AUPRC and C-index: the outcomes of the test samples
  are shuffled 1000 times (the predictions are kept), which gives on
  average the baseline, and the p-value is the share of shuffles at
  least as good as the observed value. Brier, LogLoss and IBS: shuffled
  outcomes would score worse than the baseline, so the p-value comes
  from the 1000 bootstrap resamples of the interval: the share of
  resamples where the model is not better than the baseline (IBS: paired
  with the baseline on the same resamples). These p-values are those of
  one model; with several models
  ([`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md),
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)),
  their `Chance_pvalue` also accounts for the number of models compared.

- `Predictions`:

  Data frame with one row per test sample (in the order of `test_data`).
  Classification: the probability of each class (`no`, `yes`), the
  predicted class at the model's threshold (`group`) and the observed
  class (`observed`). Survival: the risk score (`risk`: a higher value
  means the event is expected sooner; its scale depends on the model,
  see "Survival risk score" in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
  the risk group at the model's threshold (`group`: `"Low risk"` or
  `"High risk"`) and the observed `time` and `event`.

- `Threshold_metrics`:

  Performance at the model's decision threshold (see
  `train_models(threshold = )`). Classification: the `Threshold` (0.5 by
  default; a sample with a probability of at least the threshold is
  predicted positive), and the sensitivity, specificity, positive and
  negative predictive values (PPV, NPV), balanced accuracy, F1 score and
  Matthews correlation coefficient (MCC), one per row (`Metric`,
  `Estimate`), with their 95% bootstrap confidence intervals (`Lower`,
  `Upper`). Survival: the `Threshold` separating the high-risk samples
  (risk score of at least the threshold, the median risk score of the
  training samples by default) from the low-risk ones, their numbers
  (`N_low`, `N_high`), the hazard ratio of the high-risk group (`HR`,
  Cox model) with its 95% confidence interval and the log-rank p-value
  (`Logrank_pvalue`).

- `Confusion`:

  Classification only: the `Threshold` and the numbers of true positives
  (`TP`), false negatives (`FN`), true negatives (`TN`) and false
  positives (`FP`).

- `Time_metrics`:

  Survival only: at each time of `eval_times` (`Time`), the
  time-dependent AUC (`AUC`: samples with an event by that time against
  those still event-free; 0.5 is random) and the Brier score of the
  predicted survival probabilities (`Brier`: 0 is perfect), with their
  95% bootstrap confidence intervals (`_lower`, `_upper`).

- `Baseline_comparison`:

  Only for models trained with `train_models(baselines = )`: one row for
  the main model (`Model = "Main"`) and one per baseline, with the model
  selected for each (`Selected_model`), the test AUROC (survival:
  C-index) with its 95% bootstrap interval (`Estimate`, `Lower`,
  `Upper`), and the difference between the main model and the baseline
  (`Difference`: positive when the main model is better), with its 95%
  interval (`Difference_lower`, `Difference_upper`) and two-sided
  p-value (`Difference_pvalue`, twice the share of resamples on the
  other side of 0). All come from the same 1000 bootstrap resamples of
  the test samples for all the models (paired), stratified by class
  (survival: by event), drawn after the other results. The test data
  must contain the variables of the baselines. Draw it with
  [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md).

- `Label_shuffle`:

  Only for models trained with `train_models(shuffle_labels = TRUE)`:
  the `Summary` and `Null_distribution` of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  with the test AUROC (survival: C-index) of the model selected in each
  shuffle (`Test_AUROC`, `Test_CINDEX`) and its p-value. Draw it with
  [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md).

For classification, the points of the ROC and precision-recall curves
(attribute `"metrics"`) and their 95% bootstrap bands (attribute
`"curve_bands"`) are kept for
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md).

## Details

Confidence intervals of AUROC and AUPRC come from 1000 bootstrap
resamples of the test samples, stratified by class (positives and
negatives resampled separately, so every resample has both), and the
confidence interval of the C-index from 1000 bootstrap resamples
stratified by event. The resamples are drawn from the random numbers of
the session: call [`set.seed()`](https://rdrr.io/r/base/Random.html)
before this function for reproducible intervals.

The decision threshold is the one stored in the model by
`train_models(threshold = )`, chosen on its out-of-fold predictions (0.5
by default). Sensitivity and specificity at that threshold are
bootstrapped by resampling the positives and the negatives separately,
as AUROC. A warning is given when the predicted probabilities are nearly
constant (SD below 0.05): the AUROC is then unstable.

The chance level answers whether the test AUROC (C-index) could be
reached without any signal: the outcomes of the test samples are
shuffled and the metric of the same predictions recomputed. With few
test samples, a high AUROC can be reached by chance. The shuffles are
drawn after the bootstrap resamples, from the random numbers of the
session.

Survival models can predict a linear predictor, a survival time or a
survival probability. The modelling library returns all three so that
higher values mean longer survival (also the linear predictor of Cox
models); they are reversed, so that higher predictions always mean
higher risk.

## See also

[`plot_classification_performance`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
(ROC and precision-recall curves),
[`plot_survival_performance`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
(Kaplan-Meier curves and time-dependent AUC)

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123) # folds and random models are drawn from the random numbers of the session
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
# One model and few folds, so that the example runs in seconds (by default, 16 models are compared)
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained
pred <- compute_prediction(model = res,
                           test_data = X[-train_idx, ],
                           target_var = y[-train_idx])
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
pred$Performance
#>    Metric   Estimate      Lower      Upper  Baseline Chance_pvalue
#> 1   AUROC 0.99440053 0.98550450 1.00000000 0.5000000   0.000999001
#> 2   AUPRC 0.98616397 0.96378288 1.00000000 0.3235294   0.000999001
#> 3   Brier 0.02802839 0.01505544 0.04364656 0.2188581   0.000999001
#> 4 LogLoss 0.11475932 0.07915126 0.15723591 0.6295013   0.000999001
plot_classification_performance(pred)
```
