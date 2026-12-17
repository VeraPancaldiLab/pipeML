# Plot the comparison with the baseline models

Bars of the test AUROC (survival: C-index) of the main model and of each
baseline of `train_models(baselines = )`, with their 95% bootstrap
intervals, and the difference between the main model and each baseline
with its p-value. For survival, also the Kaplan-Meier curves of the
low-risk and high-risk test samples of each model (split at the
threshold of each model, as in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)).
For
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md),
one panel per held-out cohort, and the mean over the cohorts (`Pooled`).

## Usage

``` r
plot_baselines(x)
```

## Arguments

- x:

  Output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  or
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  for models trained with `baselines`.

## Value

A ggplot object; for survival, a list with `CINDEX` (the bars) and `KM`
(the Kaplan-Meier curves, one panel per model).

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1,
                    baselines = list(thickness = "Cl.thickness"))
#> Training the baseline 'thickness'...
#> Best ML model found:  LASSO 
#> Returning model trained
#> Best ML model found:  LASSO 
#> Returning model trained
pred <- compute_prediction(res, X[-train_idx, ], target_var = y[-train_idx])
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
pred$Baseline_comparison
#>       Model Selected_model Metric  Estimate     Lower    Upper Difference
#> 1      Main          LASSO  AUROC 0.9944005 0.9852849 1.000000         NA
#> 2 thickness          LASSO  AUROC 0.9182587 0.8626167 0.959047 0.07614185
#>   Difference_lower Difference_upper Difference_pvalue
#> 1               NA               NA                NA
#> 2       0.03419933        0.1323026       0.001998002
plot_baselines(pred)
```
