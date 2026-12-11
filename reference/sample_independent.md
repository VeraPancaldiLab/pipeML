# Features that each sample gets from its own data alone

Internal helper of the `prepare_*_folds()` functions: computes the
features on all the samples of `x` and on the first half of them (same
random numbers); a feature is independent of the other samples if each
sample of the first half has the same value both times. Such features
have no leakage and are computed once, before the folds (`per_sample` of
[`build_fold_features()`](https://verapancaldilab.github.io/pipeML/reference/build_fold_features.md)).

## Usage

``` r
sample_independent(fun, x)
```

## Arguments

- fun:

  Function of `x` returning one row per sample.

- x:

  Samples x variables (two samples or more).

## Value

The names of the columns of `fun(x)` that are independent of the other
samples.
