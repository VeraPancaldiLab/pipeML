# Prediction function of a final model

Internal helper of
[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md),
[`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
and
[`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md):
the fitted model, the features of its training samples and a function
that predicts new samples (probability of the positive class for
classification, risk score for survival).

## Usage

``` r
get_model_predictor(model_trained, task_type = "classification")
```

## Arguments

- model_trained:

  A model of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (see
  [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)).

- task_type:

  Character. `"classification"` or `"survival"`.

## Value

A list with `fit`, `X` (features of the training samples) and `pred_fun`
(`function(object, newdata)`).
