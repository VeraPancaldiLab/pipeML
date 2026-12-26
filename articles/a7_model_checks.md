# Baselines comparisons

A model built on omics features is useful only if it predicts better
than what is already available. A **baseline** is such a simpler
reference model: one built on a few known variables, such as clinical
variables (age, stage) or a published signature.
`train_models(baselines = )` trains each baseline in the same way as the
main model, and
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
compares them on the same test samples. The objective is to know whether
the omics model adds something: if a baseline does as well, the omics
features are not needed.

A **covariate** is different: it is a variable added to the features of
the main model (`train_models(covariates = )`, see [Classification
tasks](https://verapancaldilab.github.io/pipeML/articles/a1_classification.md)),
so the main model uses it together with the omics features. Covariates
and baselines can be combined: see the end of the next section.

``` r

library(pipeML)
data <- pipeML::data_example_classification
X <- data[, setdiff(colnames(data), "target")]
y <- data$target
set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
```

## **Baselines**

`baselines` is a named list. Each element is either column names of the
features (here one or two cell features, as a “signature”), or a data
frame of other variables of the same samples (e.g. clinical variables),
which the main model does not use. Each baseline is trained with the
same folds, models, tuning and selection rule as the main model:

``` r

set.seed(1)
res <- train_models(features_train = X[train_idx, ],
                    target_var = y[train_idx],
                    task_type = "classification",
                    positive_class = "1",
                    methods = c("LASSO", "CART", "KNN"),
                    k_folds = 3,
                    n_rep = 1,
                    baselines = list(thickness = "Cl.thickness",
                                     size = c("Cell.size", "Cell.shape")))
```

[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
then adds `Baseline_comparison`: the test AUROC of the main model and of
each baseline with its 95% bootstrap interval, and the difference with
the main model (`Difference`, positive when the main model is better)
with its interval and p-value. All the models are evaluated on the same
1000 bootstrap resamples of the test samples (stratified by class);
`Difference_pvalue` is two-sided: twice the share of resamples in which
the difference is on the other side of 0.

``` r

pred <- compute_prediction(res, X[-train_idx, ], target_var = y[-train_idx])
pred$Baseline_comparison[, c("Model", "Estimate", "Lower", "Upper", "Difference", "Difference_pvalue")]
#>       Model  Estimate     Lower     Upper Difference Difference_pvalue
#> 1      Main 0.9944005 0.9852877 1.0000000         NA                NA
#> 2 thickness 0.9182587 0.8682477 0.9615942 0.07614185       0.001998002
#> 3      size 0.9816096 0.9635993 0.9940231 0.01279095       0.001998002
```

[`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
returns two plots: the test AUROC of each model (`AUROC`) and their ROC
curves (`ROC`), with 95% pointwise bands from the same bootstrap
resamples. In `AUROC`, a bracket from the main model to each baseline
gives the difference and its significance. A difference can be
significant and small: the test asks whether the main model is better in
nearly every resample, not by how much.

``` r

plots <- plot_baselines(pred)
plots$AUROC
```

![Figure 1. Test AUROC of the main model and of the
baselines.](a7_model_checks_files/figure-html/fig-baselines-1.png)

Figure 1. Test AUROC of the main model and of the baselines.

``` r

plots$ROC
```

![Figure 2. ROC curves of the main model and of the baselines on the
test set, with 95% bootstrap
bands.](a7_model_checks_files/figure-html/fig-baselines-roc-1.png)

Figure 2. ROC curves of the main model and of the baselines on the test
set, with 95% bootstrap bands.

With clinical variables that are not features of the main model, give
them as a data frame; the test data must contain the same columns:

``` r

res <- train_models(X_train, task_type = "classification", target_var = y_train, positive_class = "1",
                    baselines = list(clinical = clinical_train[, c("age", "stage")]))
pred <- compute_prediction(res, cbind(X_test, clinical_test[, c("age", "stage")]), target_var = y_test)
```

To test whether the omics features add to the clinical variables, put
the clinical variables in the main model as covariates and use them as
the baseline:
`covariates = c("age", "stage"), baselines = list(clinical = c("age", "stage"))`.
The main model then uses the clinical variables plus the omics features,
the baseline only the clinical variables; a positive `Difference` means
that the omics features add information.

## **Several cohorts**

[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
passes `baselines` to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
for each held-out cohort. `Baseline_comparison` has one block per cohort
and the mean over the cohorts (`Pooled`):

``` r

cohort <- rep(c("A", "B", "C"), length.out = nrow(X))
set.seed(2)
lodo <- compute_lodo(X, target_var = y, positive_class = "1", cohort = cohort,
                     methods = "LASSO", k_folds = 3, n_rep = 1,
                     baselines = list(thickness = "Cl.thickness"))
```

``` r

plots_lodo <- plot_baselines(lodo)
plots_lodo$AUROC
```

![Figure 3. Main model and baseline in each held-out cohort, and their
mean.](a7_model_checks_files/figure-html/fig-baselines-lodo-1.png)

Figure 3. Main model and baseline in each held-out cohort, and their
mean.

``` r

plots_lodo$ROC
```

![Figure 4. ROC curves in each held-out
cohort.](a7_model_checks_files/figure-html/fig-baselines-lodo-roc-1.png)

Figure 4. ROC curves in each held-out cohort.

## **Survival**

For survival, the comparison uses the C-index (`CINDEX`), and
[`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
draws the Kaplan-Meier curves (`KM`) of the low-risk and high-risk test
samples of each model, split at the threshold of each model, with their
95% confidence bands:

``` r

data_surv <- pipeML::data_example_survival
X_surv <- data_surv[, setdiff(colnames(data_surv), c("time", "status"))]
set.seed(123)
train_surv <- caret::createDataPartition(data_surv$status, p = 0.7, list = FALSE)
res_survival <- train_models(X_surv[train_surv, ], task_type = "survival",
                             time_var = data_surv$time[train_surv], event_var = data_surv$status[train_surv],
                             methods = "cox_ph_survival", k_folds = 3, n_rep = 1,
                             baselines = list(clinical = c("age", "ph.ecog")))
pred_survival <- compute_prediction(res_survival, X_surv[-train_surv, ],
                                    time_var = data_surv$time[-train_surv],
                                    event_var = data_surv$status[-train_surv])
plots <- plot_baselines(pred_survival)
```

``` r

plots$CINDEX
```

![Figure 5. Test C-index of the main model and of the clinical
baseline.](a7_model_checks_files/figure-html/fig-baselines-cindex-1.png)

Figure 5. Test C-index of the main model and of the clinical baseline.

``` r

plots$KM
```

![Figure 6. Kaplan-Meier curves (95% confidence bands) of the risk
groups of each model on the test
set.](a7_model_checks_files/figure-html/fig-baselines-km-1.png)

Figure 6. Kaplan-Meier curves (95% confidence bands) of the risk groups
of each model on the test set.
