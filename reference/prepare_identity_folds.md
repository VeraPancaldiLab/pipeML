# Fold construction function that keeps the features as they are

Used by
[`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
when no fold construction function is given.

## Usage

``` r
prepare_identity_folds(data, folds = NULL, bestune = NULL)
```

## Arguments

- data:

  Features plus the outcome: a `target` column (classification), or
  `time` and `event` (survival, kept in the validation table, where the
  C-index needs them).

- folds:

  List of training row indices, one element per fold.

- bestune:

  Not `NULL` for the final model (all samples).

## Value

Fold mode: `NULL`, invisibly (the folds are saved in `Results/`). Final
mode: a list with `data`, the features and `bestune`.
