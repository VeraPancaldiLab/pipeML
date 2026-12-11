# Components of the custom_features argument

Internal helper: `custom_features` is a fold construction function, or a
list with `build`, `test`, `fixed`, `tunable` and `cohort_arg` (see
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).

## Usage

``` r
parse_custom_features(custom_features)
```

## Arguments

- custom_features:

  A function, a list or `NULL`.

## Value

A list with the five elements (`NULL` when not given).
