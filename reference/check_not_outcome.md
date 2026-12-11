# Stop if a feature is a copy of the outcome

Internal helper of
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md).

## Usage

``` r
check_not_outcome(features, outcome, label)
```

## Arguments

- features:

  Data frame of the features built by fit().

- outcome:

  Data frame with `target`, or `time` and `event`, of the same samples.

- label:

  Fold and parameters, for the error message.

## Value

`NULL`, invisibly.
