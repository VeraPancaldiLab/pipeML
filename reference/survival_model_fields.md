# Element names of a survival model

Internal helper: renames the cross-validation results of a survival
model (output of
[`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md))
as in a caret model of classification: `pred` (out-of-fold predictions),
`results` (one row per configuration), `bestTune` and `resample`
(C-index of the selected configuration in each resample, one row per
resample, columns `CINDEX` and `Resample`).

## Usage

``` r
survival_model_fields(x)
```

## Arguments

- x:

  One element of the output of `aggregate_results(task = "survival")`,
  or `NULL`.

## Value

A list, or `NULL`.
