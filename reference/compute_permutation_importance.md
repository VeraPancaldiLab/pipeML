# Permutation importance of the features of the final model

The values of one feature are shuffled across samples, which breaks its
link with the outcome, and the drop in performance of the final model is
measured (AUROC for classification, C-index for survival). The larger
the drop, the more the model relies on that feature. It works with any
model and needs only predictions, so it is much faster than SHAP values.

## Usage

``` r
compute_permutation_importance(
  model_trained,
  test_data = NULL,
  target_var = NULL,
  time_var = NULL,
  event_var = NULL,
  n_rep = 10
)
```

## Arguments

- model_trained:

  The output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  or the trained model it returns as `$Model` (see
  [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)).

- test_data:

  Optional data frame of test samples (rows) and features (columns). If
  given, the importance is measured on these samples, which is
  recommended: on the training samples, a model that overfits relies on
  features that do not generalize. `NULL` (default): the training
  samples of the final model. Same format as `test_data` of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (with `custom_features`, the input of the fold function, not the
  features it built).

- target_var:

  Character, factor or numeric vector. Classification with `test_data`:
  class of each test sample, in the order of its rows (the positive
  class is the one given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).

- time_var, event_var:

  Numeric vectors. Survival with `test_data`: follow-up time and event
  (1 = event, 0 = censored) of the test samples, in the order of the
  rows of `test_data`.

- n_rep:

  Integer. Number of shuffles of each feature. Default: 10. The shuffles
  are drawn from the random numbers of the session
  ([`set.seed()`](https://rdrr.io/r/base/Random.html)).

## Value

A data frame with one row per feature, sorted from most to least
important: `Feature`, `Importance` (mean drop in AUROC or C-index across
the shuffles) and `SD`. The performance without shuffling is stored in
the attribute `"baseline"`. Features whose importance is close to 0 (or
negative) are not used by the model, or are redundant with other
features: shuffling one of two correlated features leaves the other one,
so both can look unimportant.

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
imp <- compute_permutation_importance(res, test_data = X[-train_idx, ], target_var = y[-train_idx])
head(imp)
#>           Feature   Importance           SD
#> 1     Bare.nuclei 0.0273056653 0.0050724823
#> 2    Cl.thickness 0.0060496267 0.0018970618
#> 3       Cell.size 0.0012955643 0.0025538911
#> 4     Bl.cromatin 0.0012296882 0.0010006688
#> 5 Normal.nucleoli 0.0011528327 0.0007157666
#> 6      Cell.shape 0.0007905138 0.0012937228
```
