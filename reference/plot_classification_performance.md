# ROC and precision-recall curves of classification predictions

Draws the ROC and precision-recall curves of one or several
classification models on test data. With a single curve, its pointwise
95% bootstrap confidence band is drawn too; the legend gives the AUROC
or AUPRC of each curve with its 95% confidence interval. For survival
predictions, use
[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md).

## Usage

``` r
plot_classification_performance(
  x,
  models = NULL,
  cohort = NULL,
  output_dir = NULL
)
```

## Arguments

- x:

  Classification output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (one model),
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
  (several models on the same test set) or
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  (several held-out cohorts).

- models:

  Character vector. Names of the models to draw (in any case). With the
  output of
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md):
  `NULL` (default) draws all the models, one curve each. With the output
  of
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
  a single model, drawn in every held-out cohort (one curve per cohort);
  with `cohort`, the models drawn in that cohort. Not used with the
  output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (one model).

- cohort:

  Character. Only with the output of
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md),
  which predicts every held-out cohort with every model: the name of one
  held-out cohort, whose curves are drawn for every model (one curve per
  model, or the models of `models`). With neither `models` nor `cohort`,
  the curves of the selected model in each held-out cohort are drawn
  (`x$Predictions`).

- output_dir:

  Character. Optional folder where the plots are saved as
  `ROC_curve.pdf` and `PRC_curve.pdf` (created if needed). `NULL`
  (default): nothing is saved; the plots are only returned.

## Value

Invisibly, a list with the ggplot objects `ROC` and `PRC`.

## See also

[`plot_survival_performance`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
for survival predictions.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = c("LASSO", "CART"), k_folds = 3, n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained
pred_models <- compute_prediction_models(res, X[-train_idx, ], y[-train_idx])
curves <- plot_classification_performance(pred_models)          # both models
curves$PRC

curves <- plot_classification_performance(pred_models, models = "CART") # one model, with its confidence band
curves$ROC

```
