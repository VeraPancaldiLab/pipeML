# easier scores of samples with what was learned on the training samples

Internal helper of
[`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md).

## Usage

``` r
easier_scores(fitted, x, training = FALSE)
```

## Arguments

- fitted:

  The fitted list of
  [`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md).

- x:

  TPM (samples x genes).

- training:

  Whether `x` are the training samples (Davoli_IS: ranks among
  themselves, as easier).

## Value

Data frame (samples x scores).
