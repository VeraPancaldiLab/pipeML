# Use another of the trained models

[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
selects the model with the best cross-validation performance. Several
models often perform similarly, and `select_model()` makes another of
them (`names(res$ML_Models)`) the selected one: it becomes `res$Model`,
with the function building the features of new samples (custom features,
covariates, imputation, scaling) and, if `calibrate` or `threshold` were
used, its own calibration curve and decision threshold, so
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
and the other functions use it. With the output of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md),
the model is used for every held-out cohort: its predictions become
`$Predictions`, and `$Performance$Selected` marks its rows.

## Usage

``` r
select_model(x, model)
```

## Arguments

- x:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  or of
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).

- model:

  Character. Name of the model to use, one of `names(res$ML_Models)`
  (e.g. `"RF"`, or `"STACK"` for the stacked ensemble), in any case.

## Value

`x`, with `model` as the selected model.

## Choosing a model from its test performance

The performance on test data (or on held-out cohorts) is an unbiased
estimate only for a model chosen before looking at it, for example by
cross-validation. If the model is chosen because it predicts the test
samples best, its test performance is optimistic, as the
cross-validation performance of the best of many models is: the test set
has then been used for model selection. Report it with the performance
of all the models
([`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)),
use `Chance_pvalue`, which accounts for having compared all the models,
and confirm the chosen model on other data. In
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md),
choose one model for all the cohorts rather than the best model of each
cohort.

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
res_cart <- select_model(res, "CART")
res_cart
#> pipeML model (classification)
#> Selected model: CART - trained on 683 samples and 9 features
#> Cross-validation AUROC (mean over 3 resamples): 0.957 (SD 0.003)
#> 2 models compared: see summary() and autoplot()
predict(res_cart, X[1:5, ])
#>          1          2          3          4          5 
#> 0.01219512 0.87037037 0.01219512 0.98275862 0.01219512 
```
