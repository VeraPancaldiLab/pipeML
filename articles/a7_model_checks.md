# Baselines comparisons

Clinical variables or a published signature may predict as well as a
model built on omics features. `train_models(baselines = )` trains them
as baseline models, and
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
compares them with the main model on the same test samples.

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
#> Best ML model found:  LASSO 
#> Returning model trained
#> Best ML model found:  LASSO 
#> Returning model trained
#> Best ML model found:  LASSO 
#> Returning model trained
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
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
pred$Baseline_comparison[, c("Model", "Estimate", "Lower", "Upper", "Difference", "Difference_pvalue")]
#>       Model  Estimate     Lower     Upper Difference Difference_pvalue
#> 1      Main 0.9944005 0.9852877 1.0000000         NA                NA
#> 2 thickness 0.9182587 0.8682477 0.9615942 0.07614185       0.001998002
#> 3      size 0.9816096 0.9635993 0.9940231 0.01279095       0.001998002
```

``` r

plot_baselines(pred)
```

![Figure 1. Test AUROC of the main model and of the
baselines.](a7_model_checks_files/figure-html/fig-baselines-1.png)

Figure 1. Test AUROC of the main model and of the baselines.

With clinical variables that are not features of the main model, give
them as a data frame; the test data must contain the same columns:

``` r

res <- train_models(X_train, task_type = "classification", target_var = y_train, positive_class = "1",
                    baselines = list(clinical = clinical_train[, c("age", "stage")]))
pred <- compute_prediction(res, cbind(X_test, clinical_test[, c("age", "stage")]), target_var = y_test)
```

To test whether the omics features add to the clinical variables, put
the clinical variables in the main model as `covariates` and use them as
the baseline:
`covariates = c("age", "stage"), baselines = list(clinical = c("age", "stage"))`.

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
#> Best ML model found:  LASSO 
#> Returning model trained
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
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Best ML model found:  LASSO 
#> Returning model trained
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
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
#> Best ML model found:  LASSO 
#> Returning model trained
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
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
```

``` r

plot_baselines(lodo)
```

![Figure 2. Main model and baseline in each held-out cohort, and their
mean.](a7_model_checks_files/figure-html/fig-baselines-lodo-1.png)

Figure 2. Main model and baseline in each held-out cohort, and their
mean.

## **Survival**

For survival, the comparison uses the C-index, and
[`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
also draws the Kaplan-Meier curves of the low-risk and high-risk test
samples of each model, split at the threshold of each model:

``` r

data_surv <- pipeML::data_example_survival
X_surv <- data_surv[, setdiff(colnames(data_surv), c("time", "status"))]
set.seed(123)
train_surv <- caret::createDataPartition(data_surv$status, p = 0.7, list = FALSE)
res_survival <- train_models(X_surv[train_surv, ], task_type = "survival",
                             time_var = data_surv$time[train_surv], event_var = data_surv$status[train_surv],
                             methods = "cox_ph_survival", k_folds = 3, n_rep = 1,
                             baselines = list(clinical = c("age", "ph.ecog")))
#> Creating stratified v-fold CV (stratified by event rate only)
#> Running cox_ph_survival
#> Best ML model found:  cox_ph_survival 
#> Returning model trained
#> Creating stratified v-fold CV (stratified by event rate only)
#> Running cox_ph_survival 
#> Best ML model found:  cox_ph_survival 
#> Returning model trained
pred_survival <- compute_prediction(res_survival, X_surv[-train_surv, ],
                                    time_var = data_surv$time[-train_surv],
                                    event_var = data_surv$status[-train_surv])
#> Predicting survival outcomes using provided ML model...
#> 
#> Prediction finished!.................................................
plots <- plot_baselines(pred_survival)
```

``` r

plots$CINDEX
```

![Figure 3. Test C-index of the main model and of the clinical
baseline.](a7_model_checks_files/figure-html/fig-baselines-cindex-1.png)

Figure 3. Test C-index of the main model and of the clinical baseline.

``` r

plots$KM
```

![Figure 4. Kaplan-Meier curves of the risk groups of each model on the
test set.](a7_model_checks_files/figure-html/fig-baselines-km-1.png)

Figure 4. Kaplan-Meier curves of the risk groups of each model on the
test set.
