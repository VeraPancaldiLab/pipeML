# Decision threshold chosen from the out-of-fold predictions

Internal helpers of `train_models(threshold = )`. The threshold is
chosen on the out-of-fold predictions of the model (its selected
hyperparameters and feature parameters, every repeat), so the test
samples are not used.

## Usage

``` r
fit_threshold(model, threshold)

fit_survival_threshold(model, threshold)

check_threshold(threshold, task_type)
```

## Arguments

- model:

  A model of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (a caret `train` object, or a survival model).

- threshold:

  Classification: a number between 0 and 1 (returned as it is),
  `"youden"` (maximum of sensitivity + specificity - 1),
  `c(sensitivity = x)` (highest threshold with a sensitivity of at least
  `x`) or `c(specificity = x)` (lowest threshold with a specificity of
  at least `x`). Survival: a number, `"median"` or `"logrank"` (see
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).

- task_type:

  Character. `"classification"` or `"survival"`.

## Value

The threshold (a number).

## Details

Classification: out-of-fold predicted probabilities (calibrated if the
model has a calibration curve); a sample is predicted as positive if its
probability is at least the threshold. The candidate thresholds are the
midpoints between consecutive distinct out-of-fold probabilities (and
the midpoints between 0 and the lowest, and between the highest and 1).
Survival (`fit_survival_threshold()`): risk scores have no common scale
between models fitted on different samples (the fold models and the
final model), so the threshold is chosen as a percentile: `"logrank"`
picks, on the out-of-fold risk scores (averaged over the repeats for
each sample), the percentile (10th to 90th, by 5) with the largest
log-rank statistic, and `"median"` is the 50th percentile; the threshold
is that percentile of the final model's risk scores on the training
samples. A sample is high risk if its risk score is at least the
threshold.
