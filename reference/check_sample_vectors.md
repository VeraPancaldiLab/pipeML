# Check that per-sample vectors match the rows of the features

Internal helper: each vector given (outcome, time, event, cohort) must
have one value per row of `data`. If a vector has names and `data` has
row names (not the automatic 1, 2, ... of a data frame), the names must
be the same samples in the same order: vectors are matched to the rows
by position, so a vector in another order would pair samples with the
wrong values.

## Usage

``` r
check_sample_vectors(data, ..., data_name = "the features")
```

## Arguments

- data:

  The features (data frame or matrix).

- ...:

  Named vectors to check (`NULL` ones are skipped), e.g.
  `target_var = target_var`.

- data_name:

  Name of `data` in the error messages.

## Value

`NULL`, invisibly; stops with an error otherwise.
