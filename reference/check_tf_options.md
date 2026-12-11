# Check the options of the differentially active TFs and load the network

Internal helper of
[`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md)
and
[`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md).

## Usage

``` r
check_tf_options(network, method, statistic, tunable)
```

## Arguments

- network:

  `"CollecTRI"` or a data frame with `source`, `target`, `mor`.

- method, statistic, tunable:

  See
  [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md).

## Value

The network: data frame with `source`, `target`, `mor`.
