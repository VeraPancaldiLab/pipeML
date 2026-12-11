# Out-of-fold predictions of a model at its selected configuration

Internal helper: the rows of the cross-validation predictions of a model
(`$pred` of a caret model, or `$pred` of a survival model) with its
selected hyperparameters (`bestTune`) and feature parameters
(`Feature_parameters`), in every repeat.

## Usage

``` r
oof_rows(model)
```

## Arguments

- model:

  A model of `res$ML_Models`.

## Value

A data frame (classification: `yes`, `rowIndex`, `Resample`, ...;
survival: `risk` (risk score), `rowIndex`, `Resample`, ...).
