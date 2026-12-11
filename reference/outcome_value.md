# Outcome given to fit()

Internal helper of
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md):
a factor (`"no"`, `"yes"`) for classification, a
[`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) object
for survival.

## Usage

``` r
outcome_value(outcome)
```

## Arguments

- outcome:

  Data frame with `target`, or `time` and `event`.

## Value

The outcome.
