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
  covariates = NULL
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

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
# Scaling, and selection of the 20 features with the highest univariate AUROC,
# learned inside each fold
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1,
                    custom_features = with_fold_processing(scaling = "pooled",
                                                           feature_selection = "auc"))
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
res$Custom_output$Selected_features
#> [1] "Cell.size"       "Cell.shape"      "Bare.nuclei"     "Bl.cromatin"    
#> [5] "Epith.c.size"    "Cl.thickness"    "Marg.adhesion"   "Normal.nucleoli"
#> [9] "Mitoses"        
# compute_prediction() applies the same selection and scaling, learned on all training samples
pred <- compute_prediction(res, X[-train_idx, ], target_var = y[-train_idx])
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
pred$Performance
#>    Metric   Estimate      Lower      Upper  Baseline Chance_pvalue
#> 1   AUROC 0.99440053 0.98528491 1.00000000 0.5000000   0.000999001
#> 2   AUPRC 0.98616397 0.96391916 1.00000000 0.3235294   0.000999001
#> 3   Brier 0.02802924 0.01547530 0.04319632 0.2188581   0.000999001
#> 4 LogLoss 0.11475930 0.07891716 0.15648256 0.6295013   0.000999001
```
