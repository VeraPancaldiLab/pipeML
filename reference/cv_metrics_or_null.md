# CV metrics of a model, or NULL when none of its hyperparameter combinations has class probabilities in every fold

Such a model (e.g. an SVM whose probabilities cannot be fitted in small
folds) is excluded with a warning instead of stopping the run; any other
error still stops it.

## Usage

``` r
cv_metrics_or_null(model, metric, hyperparameters, name)
```
