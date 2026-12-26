# MOFA factors computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the factors of a multi-omics factor analysis (MOFA2) of one or several
views (omics layers) of the features, learned on the training samples of
each fold. MOFA learns the weights of each view (features x factors) on
the training samples, with the features centred on the training means
(and each view scaled with `scale_views`). The factor values of every
sample, training or new, are then the posterior mean of its factors
given these weights, `(W'TW + I)^-1 W'T x`, where `x` are its centred
features and `T` the precision of each feature (inverse of the variance
of its training residuals): the same computation for all the samples,
and a new sample does not depend on the others. Missing values are
allowed (left out of the sums). Requires the MOFA2 package (which runs
mofapy2 through basilisk).

## Usage

``` r
prepare_mofa_folds(
  views = NULL,
  n_factors = 10,
  scale_views = FALSE,
  tunable = list()
)
```

## Arguments

- views:

  Named list of character vectors: column names of the features, one
  element per view (e.g. `list(rna = genes, methylation = cpgs)`).
  Default: one view with all the features.

- n_factors:

  Integer. Maximum number of factors (MOFA drops the factors that
  explain little variance). Default 10.

- scale_views:

  Logical; whether each view is scaled to unit variance (`scale_views`
  of MOFA). Default FALSE.

- tunable:

  Named list of candidate values of `n_factors` or `scale_views`, tuned
  with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features`, `weights` (features
x factors), `center`, `scale`, `precision` and `Z` (MOFA's factors of
the training samples).

## Details

The features are numeric, samples x features (all the views side by
side).

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(cbind(rna, methylation), target_var = response, task_type = "classification",
                    positive_class = "R",
                    custom_features = prepare_mofa_folds(views = list(rna = colnames(rna),
                                                                      methylation = colnames(methylation))))
compute_prediction(res, cbind(rna_test, methylation_test), target_var = response_test)
} # }
```
