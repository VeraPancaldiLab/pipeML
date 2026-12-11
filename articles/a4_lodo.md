# Multi-cohort validation (LODO)

``` r

library(pipeML)
library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
```

## **Leave-One-Dataset-Out analysis**

When samples come from several cohorts, a model should be evaluated on a
cohort it has never seen. In a **Leave-One-Dataset-Out (LODO)**
analysis, each cohort is left out in turn: the models are trained on the
other cohorts and tested on the left-out one.

Inside the training cohorts, give the cohort of each sample in
`batch_var`: the cross-validation folds are then stratified by cohort
and outcome, so every fold contains samples of every training cohort in
the same proportions. The cohort is only used to build the folds; it is
not used as a predictor. For classification, each training cohort needs
at least `k_folds` samples.

Alternatively, with `inner_cv = "leave_one_cohort_out"` (an argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
also passed by
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)),
each fold of the inner cross-validation is one training cohort: the
models are validated on a cohort they have not seen, as the held-out
cohort will be, so the model selected is the one that best predicts a
new cohort rather than new samples of the training cohorts. See
[Cross-validation
folds](https://verapancaldilab.github.io/pipeML/articles/a1_classification.html#cross-validation-folds)
for the difference between the two options.

## **Classification**

Simulate 90 samples from three cohorts, with 15 features:

``` r

set.seed(123)

traitData <- data.frame(
  Sample = paste0("Sample", 1:90),
  Response = sample(c("R", "NR"), 90, replace = TRUE),
  Cohort = rep(paste0("Cohort", 1:3), each = 30)
)
rownames(traitData) <- traitData$Sample

features_all <- as.data.frame(matrix(runif(90 * 15), nrow = 90, ncol = 15))
rownames(features_all) <- traitData$Sample
colnames(features_all) <- paste0("Feature", 1:15)
```

Leave each cohort out in turn:

``` r

prediction <- list()

for (cohort in unique(traitData$Cohort)) {

  # Test cohort
  traitData_test <- traitData %>% dplyr::filter(Cohort == cohort)
  features_test <- features_all[rownames(traitData_test), ]

  # Training cohorts
  traitData_train <- traitData %>% dplyr::filter(Cohort != cohort)
  features_train <- features_all[rownames(traitData_train), ]

  # Training, with folds stratified by cohort
  res_lodo <- train_models(features_train = features_train,
                           target_var = traitData_train$Response,
                           task_type = "classification",
                           positive_class = "R",
                           metric = "AUROC",
                           k_folds = 3,
                           n_rep = 1,
                           batch_var = traitData_train$Cohort,
                           ncores = 2)

  # Test on the left-out cohort
  prediction[[cohort]] <- compute_prediction(model = res_lodo,
                                             test_data = features_test,
                                             target_var = traitData_test$Response)
}
#> Registered S3 methods overwritten by 'spls':
#>   method         from 
#>   predict.splsda caret
#>   print.splsda   caret
#> Warning: `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> Registered S3 methods overwritten by 'spls':
#>   method         from 
#>   predict.splsda caret
#>   print.splsda   caret
#> Registered S3 methods overwritten by 'spls':
#>   method         from 
#>   predict.splsda caret
#>   print.splsda   caret
#> 1Number of variables: 15 
#> Number of observations: 60 
#> Number of classes: 2 
#> 
#> Estimating optimal shrinkage intensity lambda.freq (frequencies): 0.5932 
#> Estimating variances (pooled across classes)
#> Estimating optimal shrinkage intensity lambda.var (variance vector): 0.6906 
#> 
#> Prediction uses 15 features.
#> Best ML model found:  PAM 
#> Returning model trained
#> Predicting target variable using provided ML model.................................................
#> Warning: Near-constant predictions on the test set (SD of the predicted
#> probabilities = 0.013, below 0.05): the AUROC is unstable and threshold-based
#> metrics are not meaningful.
#> 
#> Prediction finished!.................................................
#> Warning: `trials` should be <= 3 for this object.
#> ℹ Predictions generated using 3 trials.
#> Warning: `trials` should be <= 3 for this object.
#> ℹ Predictions generated using 3 trials.
#> `trials` should be <= 3 for this object.
#> ℹ Predictions generated using 3 trials.
#> `trials` should be <= 3 for this object.
#> ℹ Predictions generated using 3 trials.
#> Warning: `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> Registered S3 methods overwritten by 'spls':
#>   method         from 
#>   predict.splsda caret
#>   print.splsda   caret
#> Registered S3 methods overwritten by 'spls':
#>   method         from 
#>   predict.splsda caret
#>   print.splsda   caret
#> 1Number of variables: 15 
#> Number of observations: 60 
#> Number of classes: 2 
#> 
#> Estimating optimal shrinkage intensity lambda.freq (frequencies): 1 
#> Estimating variances (pooled across classes)
#> Estimating optimal shrinkage intensity lambda.var (variance vector): 0.7189 
#> 
#> 
#> Computing inverse correlation matrix (pooled across classes)
#> Specified shrinkage intensity lambda (correlation matrix): 0.5 
#> Prediction uses 15 features.
#> Best ML model found:  GLMNET 
#> Returning model trained
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Warning: `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> `trials` should be <= 1 for this object.
#> ℹ Predictions generated using 1 trials.
#> Registered S3 methods overwritten by 'spls':
#>   method         from 
#>   predict.splsda caret
#>   print.splsda   caret
#> Registered S3 methods overwritten by 'spls':
#>   method         from 
#>   predict.splsda caret
#>   print.splsda   caret
#> 1Number of variables: 15 
#> Number of observations: 60 
#> Number of classes: 2 
#> 
#> Estimating optimal shrinkage intensity lambda.freq (frequencies): 0.4068 
#> Estimating variances (pooled across classes)
#> Estimating optimal shrinkage intensity lambda.var (variance vector): 0.9011 
#> 
#> 
#> Computing inverse correlation matrix (pooled across classes)
#> Specified shrinkage intensity lambda (correlation matrix): 0.1 
#> Prediction uses 15 features.
#> Best ML model found:  PAM 
#> Returning model trained
#> Predicting target variable using provided ML model.................................................
#> Warning: Near-constant predictions on the test set (SD of the predicted
#> probabilities = 0.031, below 0.05): the AUROC is unstable and threshold-based
#> metrics are not meaningful.
#> 
#> Prediction finished!.................................................
```

AUROC of each left-out cohort:

``` r

sapply(prediction, function(x) x$Performance$Estimate[x$Performance$Metric == "AUROC"])
#>   Cohort1   Cohort2   Cohort3 
#> 0.6289593 0.5980861 0.7589286
```

## **`compute_lodo()`: the whole loop in one call**

[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
runs the same loop: for each cohort, it trains the models on the other
cohorts (with folds stratified by cohort), predicts the held-out cohort
with every trained model and computes the chance level of its AUROC by
permuting the labels. `Performance` has one row per held-out cohort and
model: `Selected` marks the model selected by the inner
cross-validation, and `Chance_pvalue` (chance level of the AUROC)
accounts for the number of models compared. The features of this example
are random, so the AUROCs are close to 0.5:

``` r

set.seed(123)
lodo <- compute_lodo(features_all,
                     target_var = traitData$Response,
                     positive_class = "R",
                     cohort = traitData$Cohort,
                     methods = c("LASSO", "CART", "KNN"),
                     k_folds = 3,
                     n_rep = 1,
                     threshold = "youden")
#> Held-out cohort: Cohort1
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> 
#> Running CART ....................
#> 
#> Running KNN ....................
#> Best ML model found:  LASSO 
#> Returning model trained
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Held-out cohort: Cohort2
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> 
#> Running CART ....................
#> 
#> Running KNN ....................
#> Best ML model found:  LASSO 
#> Returning model trained
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Held-out cohort: Cohort3
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> 
#> Running CART ....................
#> 
#> Running KNN ....................
#> Best ML model found:  LASSO 
#> Returning model trained
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> Warning: Near-constant predictions on the test set (SD of the predicted
#> probabilities = 0.019, below 0.05): the AUROC is unstable and threshold-based
#> metrics are not meaningful.
#> 
#> Prediction finished!.................................................
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
lodo$Performance[, c("Cohort", "Model", "Selected", "CV_AUROC", "Test_AUROC", "Chance_pvalue")]
#>    Cohort Model Selected  CV_AUROC Test_AUROC Chance_pvalue
#> 1 Cohort1 LASSO     TRUE 0.7509158  0.6561086   0.154845155
#> 2 Cohort1   KNN    FALSE 0.6863877  0.4185520   0.961038961
#> 3 Cohort1  CART    FALSE 0.6249306  0.4208145   0.960039960
#> 4 Cohort2 LASSO     TRUE 0.7399916  0.5980861   0.310689311
#> 5 Cohort2   KNN    FALSE 0.6013657  0.5526316   0.496503497
#> 6 Cohort2  CART    FALSE 0.5859428  0.5478469   0.517482517
#> 7 Cohort3 LASSO     TRUE 0.5347222  0.8080357   0.006993007
#> 8 Cohort3   KNN    FALSE 0.5052083  0.6741071   0.123876124
#> 9 Cohort3  CART    FALSE 0.4340278  0.6852679   0.109890110
```

`Performance` has the same columns as
`compute_prediction_models()$Summary` (see the [classification
article](https://verapancaldilab.github.io/pipeML/articles/a1_classification.md)),
plus `Cohort`. The full
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
output of each model in each held-out cohort is in
`lodo$Model_predictions[["<cohort>"]][["<model>"]]` (its own
`Performance$Chance_pvalue` is not adjusted for the number of models),
the trained models in `lodo$Models`.

Arguments of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):

- **cohort**: the cohort of each sample, in the order of the rows of
  `features` (as `target_var`, `time_var` and `event_var`; named vectors
  must have the same samples in the same order);
- **scaling**: `"pooled"` (default) centres and scales each feature with
  the mean and SD of the training samples (inside each fold, then of all
  the training cohorts for the held-out cohort); `"within_cohort"`
  scales each cohort with its own mean and SD, so a held-out cohort is
  scaled with its own values (features only, the outcome is not used);
  `"combat"` removes the batch effects between the training cohorts with
  ComBat, and corrects the held-out cohort with its own location and
  scale (features only); `"none"` keeps the features as given;
- **feature_selection**, **covariates**, **impute**: as in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  learned on the training samples of each fold and of each split;
- **custom_features**: features built inside the folds, as in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (see [Custom
  folds](https://verapancaldilab.github.io/pipeML/articles/a5_custom_folds.md)).
  Its `test` function is required: it builds the features of the
  held-out cohort from what was learned on the training cohorts.
  `cohort_arg` names an argument of the fold function that receives the
  cohort of the training samples;
- **…**: other arguments of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (`methods`, `metric`, `k_folds`, `n_rep`, `inner_cv`, `threshold`,
  `calibrate`, `stacking`, `ncores`, …).

[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
draws the ROC and precision-recall curves of the selected model of each
held-out cohort:

``` r

plot_classification_performance(lodo)$ROC
```

![Figure 1. ROC curves of each held-out cohort (model selected by the
inner cross-validation).](a4_lodo_files/figure-html/fig1-1.png)

Figure 1. ROC curves of each held-out cohort (model selected by the
inner cross-validation).

With `threshold = "youden"` (passed to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
the decision threshold of each model is chosen on the out-of-fold
predictions of the training cohorts and applied unchanged to the
held-out cohort, so its sensitivity and specificity show whether the
decision rule, not only the ranking, transfers to a new cohort. With
`inner_cv = "leave_one_cohort_out"`, the out-of-fold predictions come
from models that did not see their cohort, as the held-out cohort.
`Pooled_metrics` gives, for each model, its metrics over all the
held-out cohorts together (the sums of its true and false positives and
negatives in the cohorts):

``` r

lodo$Performance[, c("Cohort", "Model", "Threshold", "Test_Sensitivity", "Test_Specificity")]
#>    Cohort Model Threshold Test_Sensitivity Test_Specificity
#> 1 Cohort1 LASSO 0.5333848        0.7647059        0.3076923
#> 2 Cohort1   KNN 0.5000000        0.5882353        0.3846154
#> 3 Cohort1  CART 0.5683761        0.5882353        0.2307692
#> 4 Cohort2 LASSO 0.5303553        0.5789474        0.3636364
#> 5 Cohort2   KNN 0.4090909        0.8947368        0.1818182
#> 6 Cohort2  CART 0.6864035        0.7894737        0.3636364
#> 7 Cohort3 LASSO 0.5506341        1.0000000        0.0000000
#> 8 Cohort3   KNN 0.3303571        1.0000000        0.2142857
#> 9 Cohort3  CART 0.2380952        0.8750000        0.3571429
lodo$Pooled_metrics
#>    Model Threshold           Metric    Estimate       Lower     Upper
#> 1  LASSO        NA      Sensitivity  0.76923077  0.65384615 0.8653846
#> 2  LASSO        NA      Specificity  0.21052632  0.07894737 0.3421053
#> 3  LASSO        NA              PPV  0.57142857  0.51428571 0.6290599
#> 4  LASSO        NA              NPV  0.40000000  0.20000000 0.6000000
#> 5  LASSO        NA BalancedAccuracy  0.48987854  0.39878543 0.5809717
#> 6  LASSO        NA               F1  0.65573770  0.57627119 0.7213459
#> 7  LASSO        NA              MCC -0.02404930 -0.24049304 0.1912460
#> 8    KNN        NA      Sensitivity  0.82692308  0.71153846 0.9230769
#> 9    KNN        NA      Specificity  0.26315789  0.13157895 0.3947368
#> 10   KNN        NA              PPV  0.60563380  0.55404886 0.6619718
#> 11   KNN        NA              NPV  0.52631579  0.33333333 0.7333333
#> 12   KNN        NA BalancedAccuracy  0.54504049  0.46457490 0.6301240
#> 13   KNN        NA               F1  0.69918699  0.63247863 0.7619048
#> 14   KNN        NA              MCC  0.10902361 -0.08067856 0.3244024
#> 15  CART        NA      Sensitivity  0.75000000  0.63461538 0.8653846
#> 16  CART        NA      Specificity  0.31578947  0.18421053 0.4736842
#> 17  CART        NA              PPV  0.60000000  0.53968254 0.6615385
#> 18  CART        NA              NPV  0.48000000  0.31818182 0.6400000
#> 19  CART        NA BalancedAccuracy  0.53289474  0.44534413 0.6225076
#> 20  CART        NA               F1  0.66666667  0.58925945 0.7343917
#> 21  CART        NA              MCC  0.07254763 -0.11994783 0.2734487
```

It also draws the curves of all the models in one held-out cohort
(`cohort`), or of one model in every held-out cohort (`models`):

``` r

plot_classification_performance(lodo, cohort = "Cohort1")$ROC
```

![Figure 2. ROC curves of each model in the held-out cohort
Cohort1.](a4_lodo_files/figure-html/fig3-1.png)

Figure 2. ROC curves of each model in the held-out cohort Cohort1.

[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
uses one model for all the held-out cohorts.

``` r

lodo_lasso <- select_model(lodo, "LASSO")
plot_classification_performance(lodo_lasso)$ROC
```

![Figure 3. ROC curves of the LASSO model in each held-out
cohort.](a4_lodo_files/figure-html/fig4-1.png)

Figure 3. ROC curves of the LASSO model in each held-out cohort.

## **Survival**

[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
also works for survival tasks, with `time_var` and `event_var` instead
of `target_var` and `positive_class`. The cross-validation folds are
then stratified by cohort and event, and `Performance` gives the C-index
of each held-out cohort with its confidence interval and chance level,
the inner C-index, and the hazard ratio and log-rank p-value of the
high-risk group (split at the median risk of the training cohorts, or at
the `threshold` given to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).
`Pooled_metrics` gives, for each model, the hazard ratio of all the
held-out cohorts together, from a Cox model stratified by cohort.
Simulate survival times for the same samples:

``` r

set.seed(123)
traitData$time <- stats::rexp(90, rate = exp(features_all$Feature1 - 0.5) / 365)
traitData$event <- stats::rbinom(90, 1, 0.7)

lodo_survival <- compute_lodo(features_all,
                              time_var = traitData$time,
                              event_var = traitData$event,
                              cohort = traitData$Cohort,
                              methods = c("cox_ph_survival", "proportional_hazards_glmnet"),
                              k_folds = 3,
                              n_rep = 1)
lodo_survival$Performance
lodo_survival$Pooled_metrics
```
