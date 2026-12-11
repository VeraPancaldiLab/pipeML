# Internal: Compute Cross-Validated Metrics for ML Models

Internal function to summarize the cross-validated metrics of a list of
trained machine learning models: mean and SD across resamples (each
resample weighted equally) of every metric, and optional bar plots.

## Usage

``` r
compute_cv_AUC(
  models,
  AUC_type = "AUROC",
  return = TRUE,
  output_dir = "Results"
)
```

## Arguments

- models:

  Named list of trained ML models. Each model must contain a `$resample`
  data frame with the columns of `classification_metrics` (and, to save
  the plots, `$trainingData` with the outcome in `.outcome`).

- AUC_type:

  Character. Metric used to select the top-performing model: `"AUROC"`,
  `"AUPRC"`, `"Brier"` or `"LogLoss"`.

- return:

  Logical. If `TRUE`, saves barplots of AUROC and AUPRC values in
  `output_dir` (`AUROC_CV_methods.pdf` and `AUPRC_CV_methods.pdf`):
  models sorted from best to worst, selected model highlighted, error
  bars of one SD and a dashed line for a random classifier
  ([`plot_cv_metric()`](https://verapancaldilab.github.io/pipeML/reference/plot_cv_metric.md),
  also used for the survival C-index).

- output_dir:

  Character. Folder of the plots (created if needed). Default:
  `"Results"`.

## Value

A list containing:

- `Top_model`:

  Character string: the model with the best mean value of `AUC_type`.

- `CV_metrics`:

  Data frame with one row per model: `model`, then the mean and SD
  across resamples of every metric (`Mean_AUROC`, `SD_AUROC`,
  `Mean_AUPRC`, ...), sorted by `AUC_type` (Brier and LogLoss: the
  lower, the better; ties: a base model before the stacked ensemble).
