# Fill missing values with medians

Fill missing values with medians

## Usage

``` r
impute_median(X, medians)
```

## Arguments

- X:

  Data frame.

- medians:

  Named numeric vector: median of each column, learned on the training
  samples.

## Value

`X` with the missing values of these columns filled.
