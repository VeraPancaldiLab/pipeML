# Multi-cohort analysis

``` r

library(pipeML)
library(dplyr)
```

## **Leave-One-Dataset-Out analysis**

When samples come from several cohorts, a model should be evaluated on a
cohort it has never seen. In a **Leave-One-Dataset-Out (LODO)**
analysis, each cohort is left out in turn: the models are trained on the
other cohorts and tested on the left-out one.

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

## **`compute_lodo()`**

[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
runs the whole analysis in one call: for each cohort, it trains the
models on the other cohorts (with folds stratified by cohort), predicts
the held-out cohort with every trained model and computes the chance
level of its AUROC by permuting the labels. `Performance` has one row
per held-out cohort and model: `Selected` marks the model selected by
the inner cross-validation, and `Chance_pvalue` (chance level of the
AUROC) accounts for the number of models compared. The features of this
example are random, so the AUROCs vary around 0.5: with 30 samples per
cohort, a held-out cohort can reach a high AUROC by chance.

`inner_cv` decides how the model and its hyperparameters are selected
inside each split. With `"kfold"` (default), the training cohorts are
split into `k_folds` folds stratified by cohort and outcome, so every
fold contains samples of every training cohort in the same proportions
(each training cohort needs at least `k_folds` samples); the cohort is
only used to build the folds, not as a predictor:

``` r

set.seed(123)
lodo <- compute_lodo(features_all,
                     target_var = traitData$Response,
                     positive_class = "R",
                     cohort = traitData$Cohort,
                     inner_cv = "kfold",
                     methods = c("LASSO", "CART", "KNN"),
                     k_folds = 3,
                     n_rep = 1,
                     threshold = "youden")
#> Warning: Near-constant predictions on the test set (SD of the predicted
#> probabilities = 0.02, below 0.05): the AUROC is unstable and threshold-based
#> metrics are not meaningful.
lodo$Performance[, c("Cohort", "Model", "Selected", "CV_AUROC", "Test_AUROC", "Chance_pvalue")]
#>    Cohort Model Selected  CV_AUROC Test_AUROC Chance_pvalue
#> 1 Cohort1 LASSO     TRUE 0.7759278  0.6606335   0.179820180
#> 2 Cohort1   KNN    FALSE 0.6767307  0.4977376   0.862137862
#> 3 Cohort1  CART    FALSE 0.6294076  0.6221719   0.341658342
#> 4 Cohort2 LASSO     TRUE 0.7405008  0.5885167   0.371628372
#> 5 Cohort2  CART    FALSE 0.6170202  0.3923445   0.968031968
#> 6 Cohort2   KNN    FALSE 0.6107828  0.5287081   0.630369630
#> 7 Cohort3 LASSO     TRUE 0.5241953  0.8080357   0.002997003
#> 8 Cohort3   KNN    FALSE 0.4052304  0.6160714   0.320679321
#> 9 Cohort3  CART    FALSE 0.3991402  0.7165179   0.040959041
```

Whatever the value of `inner_cv`, the held-out cohort plays no part in
selecting the model: the cross-validation score of the selected model
(`CV_AUROC`) is optimistic, since it was the best of many candidates on
the training samples, while the held-out cohorts (`Test_AUROC`) give the
honest estimate.

`Performance` has the same columns as
`compute_prediction_models()$Summary` (see the [classification
article](https://verapancaldilab.github.io/pipeML/articles/a1_classification.md)),
plus `Cohort`. The full
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
output of each model in each held-out cohort is in
`lodo$Model_predictions[["<cohort>"]][["<model>"]]` (its own
`Performance$Chance_pvalue` is not adjusted for the number of models),
the trained models in `lodo$Models`.

`cohort` gives the cohort of each sample, in the order of the rows of
`features` (as `target_var`). The other arguments of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(`methods`, `metric`, `k_folds`, `n_rep`, `inner_cv`, `threshold`,
`calibrate`, `stacking`, `ncores`…) are passed on to it. With
`save_dir`, each held-out cohort is saved as soon as it finishes, and a
stopped run continues where it stopped; the trained models are then kept
in these files only (`lodo$Models` is `NULL`).

With `inner_cv = "leave_one_cohort_out"`, each fold of the inner
cross-validation is one training cohort: the models are validated on a
cohort they have not seen, as the held-out cohort will be, so the model
selected is the one that best predicts a new cohort rather than new
samples of the training cohorts (`k_folds` and `n_rep` are not used).
Inside each split, the model and its hyperparameters are then selected
across the training cohorts: cohorts are left out both outside, to test,
and inside, to select (**nested LODO**). The final model is selected the
same way, on all the cohorts (see [After
LODO](#after-lodo-the-final-model)):

``` r

set.seed(123)
lodo_loco <- compute_lodo(features_all,
                          target_var = traitData$Response,
                          positive_class = "R",
                          cohort = traitData$Cohort,
                          inner_cv = "leave_one_cohort_out",
                          methods = c("LASSO", "CART", "KNN"))
lodo_loco$Performance[lodo_loco$Performance$Selected, c("Cohort", "Model", "CV_AUROC", "Test_AUROC")]
#>    Cohort Model  CV_AUROC Test_AUROC
#> 1 Cohort1   KNN 0.6661505  0.4977376
#> 4 Cohort2 LASSO 0.7051046  0.5789474
#> 7 Cohort3   KNN 0.6174630  0.5982143
```

Cohorts often differ in scale (sequencing platform, normalization), so
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
scales the features inside each split with `scaling`:

- `"within_cohort"` (default): each cohort is scaled with its own mean
  and SD, so the held-out cohort uses its own values (from its features
  only, never its outcome). Use it when the cohorts differ by a shift or
  a scale factor. New data must then come as a cohort:
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) scale all the
  samples they are given together, so they cannot predict single
  patients. Centring each cohort also removes real differences between
  cohorts (e.g. different proportions of responders).
- `"pooled"`: each feature is centred and scaled with the mean and SD of
  the training samples, and the held-out cohort with those of the
  training cohorts. Use it when the cohorts are on comparable scales. It
  can predict single patients, as long as the new data are on the same
  scale as the training cohorts.
- `"combat"`: the batch effects between the training cohorts are removed
  with ComBat, and the held-out cohort is corrected with its own
  location and scale (features only). Use it for stronger batch effects
  that differ between features. New data must come as a cohort, as with
  `"within_cohort"`.
- `"none"`: the features are kept as given, when they are already
  comparable (e.g. proportions).

Choose the scaling before looking at the results, from how the final
model will be used.

`feature_selection`, `covariates` and `impute` work as in
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see the [classification
article](https://verapancaldilab.github.io/pipeML/articles/a1_classification.md)):
they are learned on the training samples of each fold and of each split,
never on the held-out cohort.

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
negatives in the cohorts); here its sensitivity and specificity (it also
has PPV, NPV, balanced accuracy, F1 and MCC):

``` r

lodo$Performance[, c("Cohort", "Model", "Threshold", "Test_Sensitivity", "Test_Specificity")]
#>    Cohort Model Threshold Test_Sensitivity Test_Specificity
#> 1 Cohort1 LASSO 0.6433322        0.4705882       0.84615385
#> 2 Cohort1   KNN 0.1666667        0.8823529       0.07692308
#> 3 Cohort1  CART 0.6643357        0.4705882       0.69230769
#> 4 Cohort2 LASSO 0.5406818        0.5263158       0.45454545
#> 5 Cohort2  CART 0.2666667        0.7894737       0.09090909
#> 6 Cohort2   KNN 0.5000000        0.8421053       0.27272727
#> 7 Cohort3 LASSO 0.5505556        1.0000000       0.00000000
#> 8 Cohort3   KNN 0.1666667        0.9375000       0.21428571
#> 9 Cohort3  CART 0.1250000        0.9375000       0.21428571
pooled <- lodo$Pooled_metrics
pooled[pooled$Metric %in% c("Sensitivity", "Specificity"), ]
#>    Model Threshold      Metric  Estimate      Lower     Upper
#> 1  LASSO        NA Sensitivity 0.6538462 0.51923077 0.7697115
#> 2  LASSO        NA Specificity 0.4210526 0.26315789 0.5789474
#> 8    KNN        NA Sensitivity 0.8846154 0.78846154 0.9615385
#> 9    KNN        NA Specificity 0.1842105 0.07894737 0.3157895
#> 15  CART        NA Sensitivity 0.7307692 0.61538462 0.8461538
#> 16  CART        NA Specificity 0.3421053 0.21052632 0.5000000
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

## **After LODO: the final model**

[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
does not produce the model to use in other studies: it estimates how
well the **whole procedure** (features, scaling, candidate models,
selection rule) predicts a cohort it has never seen. The models in
`lodo$Models` are by-products of that estimate, each trained without one
cohort: do not choose one of them for future use (the best one on its
held-out cohort is partly best by chance, and it never saw that cohort).
The model to use is the same procedure trained on **all** the cohorts,
and the LODO results are the estimate of its performance on a new
cohort.

### Training the final model

Train the final model on all the cohorts with **the same settings** as
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
`custom_features`, `scaling`, `methods`, `covariates`, `inner_cv`. Note
that `scaling` is `"within_cohort"` by default in
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
but `"none"` in
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
and that `"within_cohort"` needs `batch_var`:

``` r

set.seed(123)
final <- train_models(features_all,
                      target_var = traitData$Response,
                      task_type = "classification",
                      positive_class = "R",
                      batch_var = traitData$Cohort,
                      inner_cv = "leave_one_cohort_out",
                      scaling = "within_cohort",
                      methods = c("LASSO", "CART", "KNN"))
final
#> pipeML model (classification)
#> Selected model: LASSO - trained on 90 samples and 15 features
#> Cross-validation AUROC (mean over 3 resamples): 0.686 (SD 0.112)
#> 3 models compared: see summary() and autoplot()
```

Save it (`saveRDS(final, "final_model.rds")`) and use it unchanged in
other studies with
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
or [`predict()`](https://rdrr.io/r/stats/predict.html). Report the
results of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
(per cohort and `Pooled_metrics`) as its expected performance on a new
cohort, not its own cross-validation score, and confirm it on an
independent cohort that was used for nothing else.
