# Restrict an object with one entry per sample to some samples

Internal helper of
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md).

## Usage

``` r
sample_subset(obj, samples, all_samples, name)
```

## Arguments

- obj:

  Vector, matrix or data frame.

- samples:

  Sample names to keep, in this order.

- all_samples:

  Names of all the samples (rows of the features), for unnamed vectors.

- name:

  Name of the object, for the error messages.

## Value

`obj` restricted to `samples`.
