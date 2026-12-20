# SHAP plots

Plots of the SHAP values of
[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md):

- `"beeswarm"` (default): one row per feature, sorted by mean absolute
  SHAP value, with one point per sample: its SHAP value coloured by its
  value of the feature (from low, blue, to high, red). It shows both how
  much each feature matters and in which direction.

- `"bar"`: mean absolute SHAP value of each feature (global importance,
  without direction).

- `"waterfall"`: one sample. Starting from the average prediction of the
  model, each bar adds the SHAP value of one feature (red: raises the
  prediction, blue: lowers it) until the prediction of the sample.

- `"dependence"`: one feature. Its value (x) against its SHAP value (y),
  one point per sample: the shape of its effect on the prediction.

## Usage

``` r
plot_shap_summary(
  shap_values,
  top_n = 20,
  type = c("beeswarm", "bar", "waterfall", "dependence"),
  sample = 1,
  feature = NULL
)
```

## Arguments

- shap_values:

  Output of
  [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md).

- top_n:

  Integer. Number of features shown (the most important ones; in a
  waterfall plot, the largest SHAP values of the sample, the others
  summed in one bar). Default: 20.

- type:

  Character. `"beeswarm"`, `"bar"`, `"waterfall"` or `"dependence"`.

- sample:

  Character or integer. Waterfall plot: name (row name of `shap_values`)
  or row number of the sample. Default: the first sample.

- feature:

  Character. Dependence plot: name of the feature. Default: the most
  important feature.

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

plot_shap_summary(shap, type = "bar")

plot_shap_summary(shap, type = "waterfall", sample = 1)

plot_shap_summary(shap, type = "dependence", feature = "Cl.thickness")

```
