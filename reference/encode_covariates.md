# Code the covariates as numbers

Numeric covariates are kept as they are. A categorical covariate
(character, factor or logical) becomes one 0/1 column per level except
the first (the reference level: the first level of a factor, otherwise
the first in alphabetical order), named `<covariate>_<level>`. The
levels are learned on the training samples and used as they are for new
samples.

## Usage

``` r
encode_covariates(covariates, levels = NULL)
```

## Arguments

- covariates:

  Data frame of covariates.

- levels:

  Levels of each covariate (output of a previous call), or `NULL` to
  learn them.

## Value

A list with `data` (numeric data frame) and `levels`. Stops if a
categorical covariate has missing values or a level not seen in the
training samples.
