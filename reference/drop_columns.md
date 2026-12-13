# Columns of the data-frame baselines

The variables given as data frames in `baselines` are not used by the
main model: they are removed from the test data before the main model
predicts it.

## Usage

``` r
drop_columns(data, columns)
```

## Arguments

- data:

  Data frame.

- columns:

  Names of the columns to remove (`attr(res, "baseline_columns")`).

## Value

`data` without these columns.
