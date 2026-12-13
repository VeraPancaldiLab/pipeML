# Plot the comparison with the baseline models

Test AUROC (survival: C-index) of the main model and of each baseline of
`train_models(baselines = )`, with their 95% bootstrap intervals, and
the difference between the main model and each baseline with its
p-value. For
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

A ggplot object.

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
#>       Model Selected_model Metric  Estimate     Lower     Upper Difference
#> 1      Main          LASSO  AUROC 0.9944005 0.9859464 1.0000000         NA
#> 2 thickness          LASSO  AUROC 0.9182587 0.8635046 0.9608037 0.07614185
#>   Difference_lower Difference_upper Difference_pvalue
#> 1               NA               NA                NA
#> 2        0.0339221        0.1320858       0.001998002
plot_baselines(pred)
```
