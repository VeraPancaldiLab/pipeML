# caret's spls model, without the features that are constant in the training samples

[`spls::spls()`](https://rdrr.io/pkg/spls/man/spls.html) stops when a
column has zero variance, which is common in omics data (genes not
expressed in any training sample of a fold). This definition fits
caret's `"spls"` model on the non-constant columns of its training
samples and predicts with the same columns. Only this model is affected:
pipeML does not filter the features.

## Usage

``` r
spls_model()
```

## Value

A caret model definition (list), used by
[`caret_train()`](https://verapancaldilab.github.io/pipeML/reference/caret_train.md)
in place of `method = "spls"`.
