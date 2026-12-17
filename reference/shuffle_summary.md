# Summary of the values reached on shuffled labels

Summary of the values reached on shuffled labels

## Usage

``` r
shuffle_summary(null, observed)
```

## Arguments

- null:

  One row per shuffle: `Shuffle`, `Selected_model` and one column per
  metric.

- observed:

  Named vector: observed value of each metric.

## Value

A list with `Summary` (one row per metric: `Observed`, the mean, SD,
2.5th, 50th and 97.5th percentiles of the shuffles, and
`Pvalue = (1 + #shuffles >= observed) / (#shuffles + 1)`) and
`Null_distribution` (`null`).
