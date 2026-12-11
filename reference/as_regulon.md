# Regulatory network as a viper regulon

Internal helper of
[`prepare_msviper_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_msviper_folds.md).

## Usage

``` r
as_regulon(network, genes, min_size)
```

## Arguments

- network:

  Data frame with `source`, `target`, `mor`.

- genes:

  Genes measured.

- min_size:

  Minimum number of measured targets.

## Value

A `regulon` object (list per TF of `tfmode` and `likelihood`).
