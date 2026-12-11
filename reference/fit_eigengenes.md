# Learn the eigengene of each module on the training samples

Internal helper of
[`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md)
and
[`prepare_wtcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wtcna_folds.md):
for each module, the means and SDs of its features in the training
samples and the loadings of the first principal component of the
standardized features, with the sign that makes the eigengene positively
correlated with the mean of the module.

## Usage

``` r
fit_eigengenes(x, modules)
```

## Arguments

- x:

  Matrix (samples x features) of the training samples.

- modules:

  Named list of feature names.

## Value

A list with `center`, `scale` (named vectors) and `loadings` (list per
module).
