# Add feature selection and scaling to a fold construction function

Wraps a fold construction function so that, after it builds the
features, feature selection and then scaling are learned on the training
samples of each fold and applied unchanged to its validation samples.
For the final model they are learned on all the training samples, and
kept in the custom output to be applied to new samples with
[`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md):
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
stores this step with the selected model, so that
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
applies it to the test samples. Classification and survival (the data
then has `time` and `event` columns instead of `target`).

## Usage

``` r
with_fold_processing(
  fold_fun = NULL,
  scaling = c("pooled", "within_cohort", "combat", "none"),
  feature_selection = c("none", "auc", "lasso", "boruta"),
  impute = c("none", "median"),
  covariates = NULL,
  independent = NULL
)
```

## Arguments

- fold_fun:

  Your fold construction function (see `custom_features` in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
  run first; the processing is applied to the features it builds. `NULL`
  (default): the features are used as they are.

- scaling:

  `"pooled"` (default): each feature is centred and scaled with the mean
  and SD of the training samples of each fold, applied to its validation
  samples (and, for the final model, the mean and SD of all the training
  samples, applied to new samples). `"within_cohort"`: each cohort is
  centred and scaled with its own mean and SD; a cohort not seen in
  training uses its own mean and SD. It needs the cohort of each sample:
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  gives `batch_var`. A feature with an SD of 0 is only centred.
  `"combat"`: batch effects between the cohorts removed by ComBat
  (parametric empirical Bayes, as
  [`sva::ComBat()`](https://rdrr.io/pkg/sva/man/ComBat.html)), learned
  on the training samples; a cohort not seen in training gets its own
  location and scale, estimated from its features only. The corrected
  features are centred and scaled with the mean and SD of the training
  samples. `"none"`: no scaling.

- feature_selection:

  `"none"`: all the features are kept. `"auc"`: the 20 features with the
  largest univariate effect, \|AUROC - 0.5\| (survival: \|C-index -
  0.5\|), so that features associated in either direction are kept.
  `"lasso"`: the features with a non-zero coefficient in a LASSO model
  (logistic, or Cox for survival) whose penalty is chosen by 5-fold
  cross-validation
  ([`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html),
  `lambda.min`). `"boruta"` (classification only, needs the Boruta
  package): the features confirmed or tentative in
  [`Boruta::Boruta()`](https://rdrr.io/pkg/Boruta/man/Boruta.html). If
  fewer than 2 features are kept, the 2 with the largest univariate
  effect are used, with a warning. Covariates are never removed.
  Default: `"none"`.

- impute:

  `"none"` or `"median"`: missing values are filled with the median of
  each feature (and numeric covariate) in the training samples, before
  selection and scaling. A feature without any value in the training
  samples is dropped.

- covariates:

  Names of covariate columns of the features (numeric:
  `train_models(covariates = )` codes categorical covariates as 0/1
  columns before calling the function). `NULL` (default): none. They are
  not given to `fold_fun`, are added back to the features it builds
  (matched by row), are never removed by feature selection, and are
  scaled with the features.

- independent:

  Character. Names of features that are not given to `fold_fun` either,
  but are added back as ordinary features (imputed, selected and scaled
  as the features built by `fold_fun`). `NULL` (default): none.

## Value

A fold construction function (class `pipeml_fold_processing`). Its
custom output for the final model is a list with `Features` (the custom
output of `fold_fun`), `Selected_features`, `Scaling`, `Imputation`
(medians) and `Covariates`.

## Details

The wrapped function takes an extra argument `cohort` (cohort of each
row of `data`), needed for `scaling = "within_cohort"` and `"combat"`:
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
gives it `batch_var`.
