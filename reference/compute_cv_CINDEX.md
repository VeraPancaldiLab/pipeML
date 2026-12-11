# Summarize and Visualize C-index from Survival Model Cross-Validation (Internal)

Aggregates and visualizes C-index (concordance index) results from
cross-validation of multiple survival models. Computes the mean and SD
of the per-resample C-index of each model, identifies the top-performing
model, and optionally generates a bar plot summarizing performance.

## Usage

``` r
compute_cv_CINDEX(models, plot_results = TRUE, output_dir = "Results")
```

## Arguments

- models:

  Named list of survival model objects (from
  [`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md)).
  Each element contains a `Resample_matrix` data frame with one row per
  test sample of each resample (for the selected configuration), with
  columns:

  `c_index`

  :   C-index of the resample, repeated on each of its rows.

  `Resample`

  :   Resample identifier (e.g., "Fold1.Rep1").

  Excluded models are `NULL` and are ignored.

- plot_results:

  Logical (default = TRUE). If `TRUE`, saves a bar plot of the mean
  C-index +/- SD of each model, with the same layout as the
  classification AUROC/AUPRC plots
  ([`plot_cv_metric()`](https://verapancaldilab.github.io/pipeML/reference/plot_cv_metric.md)):
  models sorted from best to worst, selected model in blue, values above
  the bars and a dashed line at 0.5 (random prediction).

- output_dir:

  Character. Folder of the plot (created if needed). Default:
  `"Results"`.

## Value

A list with:

- `CINDEX_summary`:

  Tibble with one row per model (`model`, `Mean_CINDEX`, `SD_CINDEX`),
  sorted from best to worst.

- `All_folds`:

  Tibble with the rows of all models (`model`, `c_index`, `Resample`):
  one row per test sample of each resample.

- `Top_model`:

  Character string of the model with the highest mean C-index.

## Details

- The mean and SD are computed over one C-index per resample, so every
  resample weighs the same, as for the classification metrics.

- Models without cross-validation results (excluded because they could
  not be fitted) are ignored.

- The optional plot displays model performance with error bars +/- SD
  (see `plot_results`).

## See also

[`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md),
[`predict_and_evaluate_survival()`](https://verapancaldilab.github.io/pipeML/reference/predict_and_evaluate_survival.md)
