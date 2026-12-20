# Predictions to draw

Internal helper of
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
and
[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md):
the outputs of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
contained in `x`, selected by `models` and `cohort`.

## Usage

``` r
prediction_list(x, models = NULL, cohort = NULL)
```

## Arguments

- x:

  Classification output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (one model),
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
  (several models on the same test set) or
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  (several held-out cohorts).

- models:

  Character vector. Names of the models to draw (in any case). With the
  output of
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md):
  `NULL` (default) draws all the models, one curve each. With the output
  of
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
  a single model, drawn in every held-out cohort (one curve per cohort);
  with `cohort`, the models drawn in that cohort. Not used with the
  output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (one model).

- cohort:

  Character. Only with the output of
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md),
  which predicts every held-out cohort with every model: the name of one
  held-out cohort, whose curves are drawn for every model (one curve per
  model, or the models of `models`). With neither `models` nor `cohort`,
  the curves of the selected model in each held-out cohort are drawn
  (`x$Predictions`).

## Value

A named list of outputs of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
(named by model or by cohort).
