# MOON scores of the nodes of the network learned on the training samples

Internal helper of
[`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md).

## Usage

``` r
run_moon(fitted, anchors)
```

## Arguments

- fitted:

  List with `compressed`, `network`, `n_steps`.

- anchors:

  Named vector of anchor values.

## Value

Named vector of MOON scores (original node names).
