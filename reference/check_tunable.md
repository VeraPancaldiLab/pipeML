# Stop if an argument that takes no single value is given in tunable

Internal helper of the `prepare_*_folds()` functions.

## Usage

``` r
check_tunable(tunable, can_tune, fun)
```

## Arguments

- tunable:

  Named list given as `tunable`.

- can_tune:

  Names of the arguments that can be tuned.

- fun:

  Name of the function, for the error message.

## Value

`TRUE`, invisibly.
