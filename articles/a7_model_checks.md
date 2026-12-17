# Model checks: shuffled labels and baselines

A good AUROC answers neither of two questions:

1.  **Is it better than chance?** With many features, few samples and
    many models, the best model can reach a high cross-validation AUROC
    on noise.
    [`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md)
    runs the whole pipeline again on shuffled labels.
2.  **Is it better than something simpler?** Clinical variables or a
    published signature may predict as well.
    `train_models(baselines = )` trains them as baselines, and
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

`baselines` is a named list. Each element is either:

- column names of the features (here one or two cell features, as a
  “signature”), or
- a data frame of other variables of the same samples (e.g. clinical
  variables), which the main model does not use.

Each baseline is trained with the same folds, models, tuning and
selection rule as the main model:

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
#> Training the baseline 'thickness'...
#> Best ML model found:  LASSO 
#> Returning model trained
#> Training the baseline 'size'...
#> Best ML model found:  LASSO 
#> Returning model trained
#> Best ML model found:  LASSO 
#> Returning model trained
res$Baselines$size$CV_metrics
#>   model Mean_AUROC    SD_AUROC Mean_AUPRC    SD_AUPRC Mean_Brier    SD_Brier
#> 1 LASSO  0.9825461 0.005663056  0.9736672 0.007377434 0.03942631 0.006268528
#> 2   KNN  0.9789247 0.009395958  0.9642665 0.011739874 0.03924581 0.006364016
#> 3  CART  0.9228611 0.059598792  0.8889675 0.040399648 0.06795145 0.033226984
#>   Mean_LogLoss SD_LogLoss
#> 1    0.1595517 0.02125030
#> 2    0.3370863 0.02528469
#> 3    0.2736983 0.11759811
```

[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
then adds `Baseline_comparison`: the test AUROC of the main model and of
each baseline with 95% bootstrap intervals, and the paired difference
(`Difference`, positive when the main model is better) with its interval
and p-value. All the models are evaluated on the same 1000 bootstrap
resamples of the test samples.

``` r

pred <- compute_prediction(res, X[-train_idx, ], target_var = y[-train_idx])
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
pred$Baseline_comparison
#>       Model Selected_model Metric  Estimate     Lower     Upper Difference
#> 1      Main          LASSO  AUROC 0.9944005 0.9852877 1.0000000         NA
#> 2 thickness          LASSO  AUROC 0.9182587 0.8682477 0.9615942 0.07614185
#> 3      size          LASSO  AUROC 0.9816096 0.9635993 0.9940231 0.01279095
#>   Difference_lower Difference_upper Difference_pvalue
#> 1               NA               NA                NA
#> 2      0.033260595       0.12716293       0.001998002
#> 3      0.003949824       0.02510019       0.001998002
```

``` r

plot_baselines(pred)
```

![Figure 1. Test AUROC of the main model and of the baselines, with the
paired
difference.](a7_model_checks_files/figure-html/fig-baselines-1.png)

Figure 1. Test AUROC of the main model and of the baselines, with the
paired difference.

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

## **Baselines in leave-one-dataset-out**

[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
passes `baselines` to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
in each held-out cohort. `Baseline_comparison` has one block per cohort
and the mean over the cohorts (`Pooled`):

``` r

cohort <- rep(c("A", "B", "C"), length.out = nrow(X))
set.seed(2)
lodo <- compute_lodo(X, target_var = y, positive_class = "1", cohort = cohort,
                     methods = "LASSO", k_folds = 3, n_rep = 1,
                     baselines = list(thickness = "Cl.thickness"))
#> Held-out cohort: A
#> Training the baseline 'thickness'...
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
#> Held-out cohort: B
#> Training the baseline 'thickness'...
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
#> Held-out cohort: C
#> Training the baseline 'thickness'...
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
lodo$Baseline_comparison[, c("Cohort", "Model", "Estimate", "Difference", "Difference_pvalue")]
#>   Cohort     Model  Estimate Difference Difference_pvalue
#> 1      A      Main 0.9952425         NA                NA
#> 2      A thickness 0.8811486 0.11409396       0.001998002
#> 3      B      Main 0.9931588         NA                NA
#> 4      B thickness 0.9344595 0.05869932       0.001998002
#> 5      C      Main 0.9978741         NA                NA
#> 6      C thickness 0.9089711 0.08890306       0.001998002
#> 7 Pooled      Main 0.9954252         NA                NA
#> 8 Pooled thickness 0.9081930 0.08723212       0.001998002
```

``` r

plot_baselines(lodo)
```

![Figure 2. Main model and baseline in each held-out cohort, and their
mean.](a7_model_checks_files/figure-html/fig-baselines-lodo-1.png)

Figure 2. Main model and baseline in each held-out cohort, and their
mean.

## **Shuffled training labels**

[`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md)
takes the output of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and its training features, shuffles the training labels 100 times
(within each cohort when `batch_var` was given), and reruns everything:
all models, tuning and selection. It records the cross-validation AUROC
of the selected model and, with test data, its test AUROC. The p-value
is the share of shuffles at least as good as the real model; with 100
shuffles it cannot be below 1/101. Each shuffle takes the time of one
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
so here the model is LASSO only:

``` r

set.seed(3)
res_lasso <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                          task_type = "classification", positive_class = "1",
                          methods = "LASSO", k_folds = 3, n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained
shuffled <- compute_label_shuffle(res_lasso, X[train_idx, ],
                                  test_data = X[-train_idx, ], target_var = y[-train_idx])
shuffled$Summary
#>       Metric  Observed Null_mean    Null_SD Null_lower Null_median Null_upper
#> 1   CV_AUROC 0.9955715 0.5231379 0.02247493 0.50000000   0.5201231  0.5823484
#> 2 Test_AUROC 0.9936320 0.5052613 0.24684238 0.03942413   0.5000000  0.9737127
#>       Pvalue
#> 1 0.00990099
#> 2 0.00990099
head(shuffled$Null_distribution)
#>   Shuffle Selected_model  CV_AUROC Test_AUROC
#> 1       1          LASSO 0.5151725 0.02426438
#> 2       2           none 0.5000000 0.50000000
#> 3       3          LASSO 0.5125277 0.09557532
#> 4       4          LASSO 0.5208420 0.35869565
#> 5       5           none 0.5000000 0.50000000
#> 6       6          LASSO 0.5572330 0.47167325
```

``` r

plot_label_shuffle(shuffled)
```

![Figure 3. AUROC of the pipeline with shuffled training labels (grey)
and with the real labels
(blue).](a7_model_checks_files/figure-html/fig-shuffle-1.png)

Figure 3. AUROC of the pipeline with shuffled training labels (grey) and
with the real labels (blue).

Here the cross-validation AUROC with shuffled labels stays close to 0.5:
with 9 features and one model, the pipeline barely fits noise (a shuffle
where LASSO keeps no feature predicts a constant, AUROC 0.5). With
thousands of omics features and 16 models, this distribution can move
well above 0.5, and the observed AUROC must be read against it. The test
AUROC of the shuffles spreads widely because the two classes of this
dataset form two clusters, which a model fitted to noise can follow in
either direction.

## **Survival**

Both work the same way for survival, with the C-index:

``` r

res_survival <- train_models(X_train, task_type = "survival", time_var = time_train, event_var = event_train,
                             baselines = list(clinical = c("age", "ph.ecog")))
pred_survival <- compute_prediction(res_survival, X_test, time_var = time_test, event_var = event_test)
plot_baselines(pred_survival)
shuffled <- compute_label_shuffle(res_survival, X_train, X_test, time_var = time_test, event_var = event_test)
```
