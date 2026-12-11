# Calculate Cross-Validated Metrics for Machine Learning Models

This function computes cross-validated performance metrics for a trained
machine learning model, including AUROC, AUPRC, Accuracy, and other
threshold-based metrics derived from out-of-fold predictions. It also
handles hyperparameter tuning by selecting the optimal parameter set
based on a specified metric.

## Usage

``` r
calculate_cv_metrics(ml_model, metric, hyperparameters)
```

## Arguments

- ml_model:

  A trained machine learning model object containing `Prediction_folds`
  (out-of-fold predictions), `Results_folds` and `Resample_matrix`.

- metric:

  Character string specifying the metric to optimize when selecting
  hyperparameters: `"AUROC"`, `"AUPRC"`, `"Brier"` or `"LogLoss"` (Brier
  and LogLoss are minimized).

- hyperparameters:

  Character vector of hyperparameter column names of `Prediction_folds`
  to evaluate. For a model without hyperparameters (treebag),
  `"parameter"` is used: the column that holds `"none"`.

## Value

A list containing:

- `Prediction_folds`:

  Data frame of out-of-fold predictions with computed metrics for each
  resample and hyperparameter combination, sorted by resample,
  hyperparameters and decreasing predicted probability.

- `Resample_matrix`:

  Data frame of per-resample performance metrics (AUROC, AUPRC,
  Accuracy, and those of Brier and LogLoss) for the tuned model.

- `Results_folds`:

  Mean across resamples (one value per resample, each weighted equally)
  of the AUROC, AUPRC, Accuracy, Brier score and log-loss of each
  hyperparameter combination.

- `bestTune`:

  Optimal hyperparameter configuration based on the selected metric
  (`parameter = "none"` for a model without hyperparameters).

## Details

The function performs the following steps:

1.  Calculates AUROC and AUPRC for each resample in `Prediction_folds`
    using
    [`calculate_auc_roc_resample()`](https://verapancaldilab.github.io/pipeML/reference/calculate_auc_roc_resample.md)
    and
    [`calculate_auc_prc_resample()`](https://verapancaldilab.github.io/pipeML/reference/calculate_auc_prc_resample.md).

2.  Computes threshold-based metrics (Accuracy, Sensitivity,
    Specificity, Precision, F1-score, MCC) for each resample using
    [`get_sensitivity_specificity()`](https://verapancaldilab.github.io/pipeML/reference/get_sensitivity_specificity.md).

3.  Aggregates the metrics across resamples per hyperparameter
    combination, selects the best combination by `metric`, and keeps the
    metrics of each resample for that combination.

4.  Updates `Resample_matrix` and returns all relevant components.

This workflow ensures robust cross-validation evaluation and
hyperparameter tuning in a reproducible way.
