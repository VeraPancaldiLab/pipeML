# Apply the imputation, feature selection and scaling learned on the training samples to new samples

Apply the imputation, feature selection and scaling learned on the
training samples to new samples

## Usage

``` r
prepare_test_features(test_data, custom_output, cohort = NULL)
```

## Arguments

- test_data:

  Data frame of the features of the new samples (samples in rows), with
  the covariate columns if any: the raw features if no fold function was
  given to
  [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md),
  otherwise the features built for the new samples (for example by the
  `test` function of `custom_features`).

- custom_output:

  Custom output of a function made by
  [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
  (`Custom_output` of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
  with `Selected_features`, `Scaling` and, if used, `Imputation` and
  `Covariates`.

- cohort:

  Cohort of each new sample, for within-cohort scaling and ComBat.
  `NULL`: the new samples are one new cohort, scaled with their own mean
  and SD (ComBat: their own location and scale).

## Value

The selected features and the covariates of the new samples, with
missing values filled and scaled.
