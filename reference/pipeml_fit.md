# Methods for models trained by pipeML

[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
returns an object of class `pipeml_fit`: the same named list as before
(`$Model`, `$ML_Models`, `$CV_metrics`, ...) with these methods:

- [`print()`](https://rdrr.io/r/base/print.html): task, selected model,
  its cross-validation performance and the number of samples and
  features.

- [`summary()`](https://rdrr.io/r/base/summary.html): cross-validation
  performance of every model, `$CV_metrics` (classification: all
  metrics; survival: mean and SD of the C-index across resamples).

- [`predict()`](https://rdrr.io/r/stats/predict.html): predictions of
  the selected model for new samples (probability of the positive class
  for classification, calibrated with `calibrate = TRUE`; risk score for
  survival, where higher means the event is expected sooner, see
  "Survival risk score" in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
  with the test features built as at training (see `custom_features` in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).

- `autoplot()`: cross-validation performance of every model, as the
  plots saved with `output_dir` (needs ggplot2 attached, or call
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)).

[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md),
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
and
[`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md)
also accept a `pipeml_fit` (they use its selected model and task type).

## Usage

``` r
# S3 method for class 'pipeml_fit'
print(x, ...)

# S3 method for class 'pipeml_fit'
summary(object, ...)

# S3 method for class 'pipeml_fit'
predict(object, newdata, ...)

# S3 method for class 'pipeml_fit'
autoplot(object, metric = "AUROC", ...)
```

## Arguments

- x, object:

  A `pipeml_fit` returned by
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- ...:

  Not used.

- newdata:

  Data frame or matrix of the features of the new samples (samples in
  rows, features in columns), with the same columns as the training
  features (with `custom_features` and its `test` function, the raw
  features, from which the features are built as in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)).
  Their outcome is not needed.

- metric:

  Character. Classification metric plotted by `autoplot()`: `"AUROC"` or
  `"AUPRC"`. Default: `"AUROC"`.

## Value

[`print()`](https://rdrr.io/r/base/print.html): `x`, invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html): a data frame with
one row per model. [`predict()`](https://rdrr.io/r/stats/predict.html):
a numeric vector named by sample. `autoplot()`: a ggplot object.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
res <- train_models(features_train = X, target_var = y, task_type = "classification",
                    positive_class = "1", methods = c("LASSO", "CART"), k_folds = 3, n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained
res
#> pipeML model (classification)
#> Selected model: LASSO - trained on 683 samples and 9 features
#> Cross-validation AUROC (mean over 3 resamples): 0.995 (SD 0.002)
#> 2 models compared: see summary() and autoplot()
summary(res)
#>   model Mean_AUROC    SD_AUROC Mean_AUPRC    SD_AUPRC Mean_Brier   SD_Brier
#> 1 LASSO  0.9953170 0.002066564  0.9903044 0.004401446 0.03044072 0.00498293
#> 2  CART  0.9568736 0.002770052  0.9224129 0.023731010 0.04509582 0.00860571
#>   Mean_LogLoss SD_LogLoss
#> 1    0.1277987 0.01210337
#> 2    0.3609685 0.12770700
predict(res, X[1:5, ])
#>          1          2          3          4          5 
#> 0.07676863 0.75978243 0.06541075 0.76960969 0.06872531 
ggplot2::autoplot(res)

```
