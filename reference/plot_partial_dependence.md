# Partial dependence plot

Shows how the prediction of the final model changes with one feature, on
average over the training samples: the feature is set to the same value
for all samples, and their predictions are averaged, for values spanning
the range of the feature. The other features keep their values, so with
strongly correlated features the plot also averages over combinations
that do not occur in the data.

## Usage

``` r
plot_partial_dependence(model_trained, features, grid_size = 20)
```

## Arguments

- model_trained:

  The output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  or the trained model it returns as `$Model` (see
  [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)).

- features:

  Character vector of the features to plot (names as in the model).

- grid_size:

  Integer. Number of values of each feature (quantiles of its training
  values). Default: 20.

## Value

A ggplot object (one panel per feature; tick marks at the bottom show
the values of the training samples). Its data (`$data`) has the columns
`feature`, `value` and `prediction`.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123) # folds and random models are drawn from the random numbers of the session
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
# One model and few folds, so that the example runs in seconds (by default, 16 models are compared)
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained
plot_partial_dependence(res, features = c("Cl.thickness", "Bare.nuclei"))

```
