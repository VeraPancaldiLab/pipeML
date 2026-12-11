# SHAP summary plot

One row per feature, sorted by mean absolute SHAP value (global
importance), with one point per sample: its SHAP value (impact on the
model output) coloured by its value of the feature (from low, blue, to
high, red). It shows both how much each feature matters and in which
direction.

## Usage

``` r
plot_shap_summary(shap_values, top_n = 20)
```

## Arguments

- shap_values:

  Output of
  [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md).

- top_n:

  Integer. Number of features shown (the most important ones). Default:
  20.

## Value

A ggplot object.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123) # folds and random models are drawn from the random numbers of the session
train_idx <- caret::createDataPartition(y, p = 0.2, list = FALSE) # few samples, so that SHAP runs in seconds
# One model and few folds, so that the example runs in seconds (by default, 16 models are compared)
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained
shap <- compute_shap_values(res)
#> Computing SHAP values of the final model on 137 training samples and 9 features...
#> Warning: SHAP values did not converge for 2 samples.
#> SHAP analysis finished! 
#> 
plot_shap_summary(shap, top_n = 10)

```
