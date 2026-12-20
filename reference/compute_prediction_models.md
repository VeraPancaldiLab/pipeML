# Predict test samples with several of the trained models

Applies each trained model (`res$ML_Models`, or those named in `models`)
to the test samples, as
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
does for the selected model, and compares their cross-validation and
test performance. A model whose cross-validation performance was close
to the selected one may predict new samples as well or better:
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
or
[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
draw their curves, and
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
makes one of them the selected model. See "Choosing a model from its
test performance" in
[`?select_model`](https://verapancaldilab.github.io/pipeML/reference/select_model.md).

## Usage

``` r
compute_prediction_models(
  res,
  test_data,
  target_var = NULL,
  time_var = NULL,
  event_var = NULL,
  models = NULL
)
```

## Arguments

- res:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- test_data:

  Data frame or matrix of the test samples (samples in rows, features in
  columns), as `test_data` of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md):
  the same kind of table as `features_train` (with `custom_features`,
  the input of the fold function, e.g. gene expression, not the features
  it built).

- target_var:

  Character, factor or numeric vector. Class of each test sample, in the
  order of the rows of `test_data`, with the values used in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (classification). The positive class is the one given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- time_var, event_var:

  Numeric vectors. Survival time and event indicator (1 = event, 0 =
  censored) of the test samples, in the order of the rows of `test_data`
  (survival).

- models:

  Character vector. Names of the models to apply
  (`names(res$ML_Models)`, in any case). `NULL` (default): all the
  trained models.

## Value

A list with:

- `Summary`:

  Sorted by cross-validation performance (as `summary(res)`), one row
  per model: `Model`, `Selected` (the model selected in `res`), the
  cross-validation performance (mean across resamples, as in
  `res$CV_metrics`: `CV_AUROC` and `CV_AUPRC`; survival `CV_CINDEX`),
  the test performance with its 95% bootstrap interval (`Test_AUROC`,
  `Test_AUPRC`, each with `_lower` and `_upper`; survival `Test_CINDEX`
  and `Test_IBS`), `Chance_pvalue` (permutation p-value of the test
  AUROC (C-index) against chance, adjusted for the number of models
  compared, max-T), the decision `Threshold` with `Test_Sensitivity` and
  `Test_Specificity` at that threshold and their 95% intervals
  (survival: the risk-group `Threshold`, `Test_HR`, the hazard ratio of
  the high-risk group, with its 95% interval and `Test_Logrank_pvalue`;
  see
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)),
  `N_features` and `Prediction_SD` (SD of the predictions: near 0, the
  model predicts almost the same value for every sample). The same
  columns as `compute_lodo()$Performance`.

- `Predictions`:

  Output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  for each model.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = c("LASSO", "CART", "KNN"), k_folds = 3, n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained
pred_models <- compute_prediction_models(res, X[-train_idx, ], y[-train_idx])
pred_models$Summary
#>   Model Selected  CV_AUROC  CV_AUPRC Test_AUROC Test_AUROC_lower
#> 1 LASSO     TRUE 0.9952908 0.9910317  0.9944005        0.9853892
#> 2   KNN    FALSE 0.9918162 0.9854407  0.9936320        0.9822121
#> 3  CART    FALSE 0.9613660 0.9203233  0.9425231        0.9008550
#>   Test_AUROC_upper Test_AUPRC Test_AUPRC_lower Test_AUPRC_upper Chance_pvalue
#> 1        1.0000000  0.9861640        0.9637231        1.0000000   0.000999001
#> 2        1.0000000  0.9773882        0.9329073        1.0000000   0.000999001
#> 3        0.9783816  0.9343747        0.8824323        0.9754986   0.000999001
#>   Threshold Test_Sensitivity Test_Sensitivity_lower Test_Sensitivity_upper
#> 1       0.5        0.8939394              0.8030303              0.9545455
#> 2       0.5        0.9545455              0.8939394              1.0000000
#> 3       0.5        0.8636364              0.7875000              0.9393939
#>   Test_Specificity Test_Specificity_lower Test_Specificity_upper N_features
#> 1        0.9782609              0.9492754                      1          9
#> 2        0.9782609              0.9492754                      1          9
#> 3        0.9782609              0.9492754                      1          9
#>   Prediction_SD
#> 1     0.4064052
#> 2     0.4437958
#> 3     0.4239108
curves <- plot_classification_performance(pred_models)
curves$ROC

```
