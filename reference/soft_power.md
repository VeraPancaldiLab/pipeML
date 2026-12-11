# Soft-thresholding power of a WGCNA network

Internal helper of
[`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md):
the lowest power whose scale-free fit R^2 reaches 0.85, or the power
with the best fit.

## Usage

``` r
soft_power(x, network_type)
```

## Arguments

- x:

  Matrix (samples x genes).

- network_type:

  Network type.

## Value

A number.
