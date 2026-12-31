# Leave-one-dataset-out (LODO) training and prediction

Outer loop of a nested leave-one-dataset-out validation: each cohort is
held out in turn, the models are trained and selected on the other
cohorts with
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(inner cross-validation), and every trained model predicts the held-out
cohort once (the one selected by the inner cross-validation is marked
`Selected`). Everything learned from the data (custom features,
imputation, feature selection, scaling) is learned on the training
cohorts only and then applied to the held-out cohort. Classification
(give `target_var` and `positive_class`) or survival (give `time_var`
and `event_var`).

## Usage

``` r
compute_lodo(
  features,
  target_var = NULL,
  positive_class = NULL,
  cohort,
  time_var = NULL,
  event_var = NULL,
  custom_features = NULL,
  independent_features = NULL,
  scaling = c("within_cohort", "pooled", "combat", "none"),
  feature_selection = c("none", "auc", "lasso", "boruta"),
  covariates = NULL,
  impute = c("none", "median"),
  save_dir = NULL,
  ...
)
```

## Arguments

- features:

  Data frame or matrix of numeric features (rows = samples of all
  cohorts, columns = features; with `custom_features`, the input of the
  fold function, e.g. gene expression), with the covariate columns if
  `covariates` is given. Missing values are allowed with
  `impute = "median"`.

- target_var:

  Character, factor or numeric vector with the class of each sample
  (same order as the rows of `features`), for classification, without
  missing values.

- positive_class:

  A single value of `target_var` (same type), the positive class
  (classification); all other values form the negative class.

- cohort:

  Character or factor vector with the cohort of each sample (same order
  as the rows of `features`). This and the other per-sample vectors must
  have one value per row; if they have names and `features` has row
  names, the names must be the same samples in the same order (otherwise
  an error).

- time_var, event_var:

  Numeric vectors. Survival time and event indicator (1 = event, 0 =
  censored) of each sample, in the order of the rows of `features`, for
  survival. Give either `target_var` and `positive_class`
  (classification) or `time_var` and `event_var` (survival).

- custom_features:

  Optional features built inside the folds (see
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)):
  a list with `build` (fold construction function), `test` (function
  `function(custom_output, test_data)` building the features of the
  held-out samples with the custom output of `build` learned on the
  training cohorts, e.g.
  `function(out, x) multideconv::replicate_deconvolution_subgroups(out, x)`;
  required with `build`), `fixed` (list of fixed arguments of `build`)
  and `cohort_arg` (name of an argument of `build` that receives the
  cohort of the training samples of each split, e.g. `"batch"` for a
  fold construction function with a `batch` argument).

- independent_features:

  Character. Only with `custom_features`: names of numeric columns of
  `features` measured on each sample alone (e.g. the expression of
  PD-L1, `"CD274"`), which skip the fold construction function and are
  used as ordinary features. See
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).
  `NULL` (default): none.

- scaling:

  Character. `"within_cohort"` (default): each cohort is centred and
  scaled with its own mean and SD, so that differences of scale between
  cohorts are removed; a cohort not seen in training (the held-out
  cohort, or the validation cohort of leave-one-cohort-out) uses its own
  mean and SD (computed from its features only, never its outcome). A
  feature with an SD of 0 is only centred. `"pooled"`: each feature is
  centred and scaled with the mean and SD of all the training samples,
  and these values are applied to the validation samples of each fold
  and to the held-out cohort. `"combat"`: batch effects between the
  cohorts removed by ComBat (parametric empirical Bayes, as
  [`sva::ComBat()`](https://rdrr.io/pkg/sva/man/ComBat.html)), learned
  on the training samples; a cohort not seen in training gets its own
  location and scale, estimated from its features only. The corrected
  features are centred and scaled with the mean and SD of the training
  samples. `"none"`: no scaling. Learned inside each fold, after
  `custom_features`.

- feature_selection:

  Character. Feature selection learned on the training samples of each
  fold (and, for the model that predicts a held-out cohort, on all its
  training cohorts). `"none"`: all the features are kept. `"auc"`: the
  20 features with the largest univariate effect, \|AUROC - 0.5\|
  (survival: \|C-index - 0.5\|), so that features associated in either
  direction are kept. `"lasso"`: the features with a non-zero
  coefficient in a LASSO model (logistic, or Cox for survival) whose
  penalty is chosen by 5-fold cross-validation
  ([`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html),
  `lambda.min`). `"boruta"` (classification only, needs the Boruta
  package): the features confirmed or tentative in
  [`Boruta::Boruta()`](https://rdrr.io/pkg/Boruta/man/Boruta.html). If
  fewer than 2 features are kept, the 2 with the largest univariate
  effect are used, with a warning. Covariates are never removed.
  Default: `"none"`.

- covariates:

  Character. Names of clinical covariate columns of `features` (e.g.
  age, sex, stage), always kept as predictors and not penalized by the
  glmnet models; categorical covariates are coded as 0/1 columns. See
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).
  `NULL` (default): no covariates.

- impute:

  Character. `"none"` (default): stops if a feature has missing values.
  `"median"`: missing values are filled with the median of the training
  samples of each fold, and the held-out cohort with the medians of its
  training cohorts.

- save_dir:

  Character. Folder where the results of each held-out cohort are saved
  (`<cohort>.rds`) as soon as it finishes. A cohort whose file is
  already there is read instead of trained again, so a run that was
  stopped continues where it stopped (with the same arguments). Each
  cohort then uses its own random seed, drawn at the start, so the
  results do not depend on where the run stopped. The trained models are
  then kept only in these files (`readRDS(<file>)$Model`), not in
  memory: `Models` is `NULL`. `NULL` (default): nothing is saved.

- ...:

  Other arguments of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (for example `inner_cv`, `k_folds`, `n_rep`, `methods`, `threshold`,
  `ncores`). With `output_dir`, the plots of each held-out cohort are
  saved in its subfolder `out_<cohort>`.

## Value

A list with `Performance`, `Predictions` (output of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
of the selected model, per cohort), `Model_predictions` (output of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
per cohort and model), `Models` (output of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
per cohort; `NULL` with `save_dir`) and `Pooled_metrics` (each model
over all held-out cohorts).

`Performance` has the columns of `compute_prediction_models()$Summary`,
with `Cohort` first (the held-out cohort is the test set) and one row
per model: `Model`, `Selected`, the cross-validation performance (mean
across resamples, as in `res$CV_metrics`: `CV_AUROC` and `CV_AUPRC`;
survival `CV_CINDEX`), the test performance with its 95% bootstrap
interval (`Test_AUROC`, `Test_AUPRC`, each with `_lower` and `_upper`;
survival `Test_CINDEX` and `Test_IBS`), `Chance_pvalue` (permutation
p-value of the test AUROC (C-index) against chance, adjusted for the
number of models compared, max-T), the decision `Threshold` with
`Test_Sensitivity` and `Test_Specificity` at that threshold and their
95% intervals (survival: the risk-group `Threshold`, `Test_HR`, the
hazard ratio of the high-risk group, with its 95% interval and
`Test_Logrank_pvalue`; see
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)),
`N_features` and `Prediction_SD` (SD of the predictions: near 0, the
model predicts almost the same value for every sample). `Selected` marks
the model selected by the inner cross-validation (or by
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)).
The chance level comes from 1000 shuffles of the outcome of each
held-out cohort. Use
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
or
[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
to draw them and
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
to use one model for all the cohorts (see "Choosing a model from its
test performance" in
[`?select_model`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)).

`Pooled_metrics`: each model (column `Model`) over all held-out cohorts
together. Classification: sensitivity, specificity, predictive values,
balanced accuracy, F1 and MCC from the sums of its true and false
positives and negatives in the cohorts (each cohort classified at the
threshold of the model trained without it; `Threshold` is `NA` if they
differ), with 95% bootstrap confidence intervals. Survival: hazard ratio
of its high-risk group over all held-out cohorts (Cox model stratified
by cohort) and stratified log-rank p-value.

`Baseline_comparison`: only with `baselines` (passed to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
through `...`; give categorical covariates by their names, and data
frames for all the samples): the columns of
`compute_prediction()$Baseline_comparison` with `Cohort` first, for the
model selected in each held-out cohort and each baseline, and
`Cohort = "Pooled"`: the mean over the cohorts (each cohort weighs the
same), with intervals and p-values from the means of the bootstrap
resamples of the cohorts. Draw it with
[`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md).
The baselines are trained without the scaling of `compute_lodo()`.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
# Three cohorts, for the example
cohort <- rep(c("A", "B", "C"), length.out = nrow(X))
set.seed(123)
lodo <- compute_lodo(X, target_var = y, positive_class = "1", cohort = cohort,
                     methods = "LASSO", k_folds = 3, n_rep = 1)
#> Held-out cohort: A
#> 
#> Running 1 models in 3 folds
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Held-out cohort: B
#> 
#> Running 1 models in 3 folds
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Held-out cohort: C
#> 
#> Running 1 models in 3 folds
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
lodo$Performance
#>   Cohort Model Selected  CV_AUROC  CV_AUPRC Test_AUROC Test_AUROC_lower
#> 1      A LASSO     TRUE 0.9949297 0.9895306  0.9954125        0.9900603
#> 2      B LASSO     TRUE 0.9957274 0.9917232  0.9936655        0.9841216
#> 3      C LASSO     TRUE 0.9948374 0.9892830  0.9961735        0.9903040
#>   Test_AUROC_upper Test_AUPRC Test_AUPRC_lower Test_AUPRC_upper Chance_pvalue
#> 1        0.9992375  0.9910783        0.9806040        0.9986031   0.000999001
#> 2        0.9997466  0.9860917        0.9642815        0.9995282   0.000999001
#> 3        1.0000000  0.9918741        0.9797466        1.0000000   0.000999001
#>   Threshold Test_Sensitivity Test_Sensitivity_lower Test_Sensitivity_upper
#> 1       0.5        0.9113924              0.8481013              0.9620253
#> 2       0.5        0.9375000              0.8750000              0.9875000
#> 3       0.5        0.9625000              0.9125000              1.0000000
#>   Test_Specificity Test_Specificity_lower Test_Specificity_upper N_features
#> 1        0.9798658              0.9530201                      1          9
#> 2        0.9797297              0.9527027                      1          9
#> 3        0.9863946              0.9659864                      1          9
#>   Prediction_SD
#> 1     0.3707107
#> 2     0.4506982
#> 3     0.4043524
```
