# Probability of "yes" predicted by the stacked ensemble

Probability of "yes" predicted by the stacked ensemble

## Usage

``` r
stack_probability(modelFit, newdata)
```

## Arguments

- modelFit:

  The `finalModel` of the stacked ensemble: `base` (base models) and
  `meta`.

- newdata:

  Features of the samples to predict.

## Value

Numeric vector.
