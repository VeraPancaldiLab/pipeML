# Get performance curves

This function generates and saves the Receiver Operating Characteristic
(ROC) curve and Precision-Recall curve based on the provided metrics. It
also includes the AUC values for both curves in the plot legends.

## Usage

``` r
get_curves(
  data,
  spec = "Specificity",
  sens = "Sensitivity",
  reca = "Recall",
  prec = "Precision",
  color,
  auc_roc,
  auc_prc,
  LODO = FALSE,
  roc_band = NULL,
  prc_band = NULL,
  output_dir = NULL
)
```

## Arguments

- data:

  A data frame containing the prediction metrics at each threshold, as
  returned in the attribute `"metrics"` of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (sorted by decreasing predicted probability within each curve).

- spec:

  The name of the column containing the specificity values.

- sens:

  The name of the column containing the sensitivity values.

- reca:

  The name of the column containing the recall values.

- prec:

  The name of the column containing the precision values.

- color:

  The name of the column that identifies each curve (e.g. `"model"` for
  the output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
  or the column with the cohort names). Each value will have a
  corresponding color in the plot. Several curves (several values in
  this column) are only supported with `LODO = TRUE`.

- auc_roc:

  A list with elements `estimate`, `lower` and `upper` giving the AUROC
  and its confidence interval, as returned in
  `compute_prediction()$Performance`. When `LODO = TRUE`, each element
  is a vector with one value per cohort, named to match the values of
  the `color` column.

- auc_prc:

  Same structure as `auc_roc`, for the AUPRC
  (`compute_prediction()$Performance`).

- LODO:

  Logical. If TRUE, the function assumes the data contains stacked
  predictions from multiple cohorts and assigns AUROC/AUPRC per cohort
  (default = FALSE). `auc_roc` and `auc_prc` must then hold named
  vectors, with the names of the cohorts.

- roc_band:

  Optional data frame with columns `fpr`, `lower`, `upper` (as in
  `attr(compute_prediction(), "curve_bands")$ROC`). If supplied and
  `LODO = FALSE`, it is drawn as a shaded pointwise confidence band
  around the ROC curve.

- prc_band:

  Optional data frame with columns `recall`, `lower`, `upper` (as in
  `attr(compute_prediction(), "curve_bands")$PRC`), drawn around the
  precision-recall curve in the same way.

- output_dir:

  Optional folder where the two plots are saved as `ROC_curve.pdf` and
  `PRC_curve.pdf` (created if needed). `NULL` (default): nothing is
  saved.

## Value

Invisibly, a list with the two ggplot objects, `ROC` and `PRC`. Draw the
curves of the output of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
or
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
with
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md).

## Details

The ROC curve is drawn from the point (0, 0), and the precision-recall
curve from recall 0 with the precision of its first point, which are the
starting points used to calculate AUROC and AUPRC.
