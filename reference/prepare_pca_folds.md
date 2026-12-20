# Principal components computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the principal components of the features, learned on the training
samples of each fold
([`stats::prcomp()`](https://rdrr.io/r/stats/prcomp.html); features
constant in these samples are left out), and the other samples projected
on them. Computed on all the samples before the cross-validation, the
components would be defined with the validation samples too.

## Usage

``` r
prepare_pca_folds(n_components = 5, scale = TRUE, tunable = list())
```

## Arguments

- n_components:

  Integer. Number of components kept. Default 5.

- scale:

  Logical; whether each feature is scaled to unit variance (with the SD
  of the training samples) before the PCA. Default TRUE.

- tunable:

  Named list of candidate values of `n_components` or `scale`, tuned
  with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features` and `pca` (the
`prcomp` object).

## Details

The features are numeric, samples x features.

## Examples

``` r
# \donttest{
data <- pipeML::data_example_classification
X <- data[, setdiff(colnames(data), "target")]
set.seed(123)
res <- train_models(X, target_var = data$target, task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1,
                    custom_features = prepare_pca_folds(n_components = 3))
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
# }
```
