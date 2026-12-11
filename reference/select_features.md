# Feature selection on the training samples

Feature selection on the training samples

## Usage

``` r
select_features(
  X,
  target,
  method = c("auc", "lasso", "boruta"),
  n_features = 20
)
```

## Arguments

- X:

  Features of the training samples.

- target:

  Outcome (`"yes"` = positive class, as in pipeML).

- method:

  `"auc"`: the `n_features` features with the largest univariate effect
  (\|AUROC - 0.5\|, Wilcoxon). `"lasso"`: features with a non-zero
  coefficient in a lasso logistic regression (glmnet, lambda from 5-fold
  cross-validation). `"boruta"`: features confirmed or tentative in
  Boruta.

- n_features:

  Number of features kept with `"auc"`.

## Value

Names of the selected features. If fewer than 2 are selected, the 2 with
the largest univariate effect are kept instead (several algorithms need
at least 2 features), with a warning.
