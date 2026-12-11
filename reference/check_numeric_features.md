# Check that the features are numeric

Internal check of the training features (before 2026-12-09,
`preprocess_features()` also removed near-constant and highly correlated
features; these filters were removed at the user's request, so the
models receive every feature given).

## Usage

``` r
check_numeric_features(data)
```

## Arguments

- data:

  A data frame with the features only (no outcome column).

## Value

`NULL`, invisibly; stops if a feature is not numeric.
