# Classification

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

## **Data**

`data_example_classification` is the Breast Cancer Wisconsin dataset: 9
cell features per sample and a `target` column (`1` = malignant, `0` =
benign). We split it into a training and a test set:

``` r

data <- pipeML::data_example_classification
X <- data %>% dplyr::select(-target)
y <- data$target

set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
X_train <- X[train_idx, ]
X_test  <- X[-train_idx, ]
y_train <- y[train_idx]
y_test  <- y[-train_idx]
```

## **Train models**

[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
tunes 16 classification algorithms with repeated stratified k-fold
cross-validation and selects the best one (the list is in
[`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md);
a model whose package is missing is skipped with a warning).

- **target_var**, **positive_class**: the outcome of each sample (in the
  order of the rows) and its positive value
- **metric**: tuning and selection metric: `"AUROC"` (default),
  `"AUPRC"`, `"Brier"` or `"LogLoss"`
- **k_folds**, **n_rep**: folds and repetitions of the cross-validation
- **ncores**, **output_dir**: parallel cores, folder where the plots are
  saved

``` r

set.seed(123)
res <- train_models(features_train = X_train,
                    target_var = y_train,
                    task_type = "classification",
                    positive_class = "1",
                    metric = "AUROC",
                    k_folds = 3,
                    n_rep = 1)
#> Registered S3 methods overwritten by 'spls':
#>   method         from 
#>   predict.splsda caret
#>   print.splsda   caret
#> 1Number of variables: 9 
#> Number of observations: 479 
#> Number of classes: 2 
#> 
#> Estimating optimal shrinkage intensity lambda.freq (frequencies): 0.025 
#> Estimating variances (pooled across classes)
#> Estimating optimal shrinkage intensity lambda.var (variance vector): 0.121 
#> 
#> 
#> Computing inverse correlation matrix (pooled across classes)
#> Specified shrinkage intensity lambda (correlation matrix): 0.5 
#> Prediction uses 9 features.
#> Best ML model found:  RIDGE 
#> Returning model trained
```

``` r

res
#> pipeML model (classification)
#> Selected model: RIDGE - trained on 479 samples and 9 features
#> Cross-validation AUROC (mean over 3 resamples): 0.996 (SD 0.003)
#> 16 models compared: see summary() and autoplot()
summary(res)                # cross-validation performance of every model (= res$CV_metrics)
#>          model Mean_AUROC     SD_AUROC Mean_AUPRC    SD_AUPRC Mean_Brier
#> 1        RIDGE  0.9957989 0.0026216780  0.9921415 0.005095525 0.02509571
#> 2          SDA  0.9957949 0.0021884679  0.9921775 0.003983863 0.03090039
#> 3   SVM_radial  0.9957425 0.0025244003  0.9919902 0.004950273 0.02272958
#> 4       GLMNET  0.9957416 0.0025170804  0.9919461 0.004964265 0.02414006
#> 5       SPLSDA  0.9955073 0.0026080348  0.9914250 0.004710398 0.09807997
#> 6          PAM  0.9954025 0.0014272447  0.9914595 0.002600658 0.02768900
#> 7   SVM_linear  0.9953471 0.0011677457  0.9910373 0.002269574 0.02319440
#> 8        LASSO  0.9948914 0.0018321311  0.9902231 0.003370721 0.03043202
#> 9       RANGER  0.9937082 0.0014522574  0.9877339 0.002647712 0.02553228
#> 10 NAIVE_BAYES  0.9930341 0.0018972045  0.9860556 0.003490167 0.02558265
#> 11         KNN  0.9918849 0.0058677943  0.9847318 0.013728841 0.02319492
#> 12          RF  0.9903028 0.0012454517  0.9794010 0.001238926 0.02841136
#> 13     XGboost  0.9890593 0.0005326123  0.9753560 0.002907957 0.03104149
#> 14         C50  0.9842453 0.0010159676  0.9643006 0.017091776 0.03645663
#> 15         BAG  0.9832850 0.0031105967  0.9592859 0.008772653 0.03256499
#> 16        CART  0.9428797 0.0409931311  0.9121324 0.030392337 0.06143901
#>       SD_Brier Mean_LogLoss SD_LogLoss
#> 1  0.009591702   0.10296838 0.02507692
#> 2  0.013020390   0.19752101 0.07622307
#> 3  0.009296847   0.08549115 0.02334423
#> 4  0.009320984   0.09397708 0.02381952
#> 5  0.007162945   0.36872988 0.01604372
#> 6  0.010549187   0.09681752 0.02531976
#> 7  0.008515816   0.08764922 0.01784303
#> 8  0.010199530   0.12882163 0.02491396
#> 9  0.007360907   0.09786765 0.01720644
#> 10 0.011692820   0.33281415 0.07090552
#> 11 0.010576148   0.20665551 0.14398656
#> 12 0.010083120   0.10823779 0.02514673
#> 13 0.014784238   0.11473892 0.03381774
#> 14 0.010298721   0.32186676 0.16865895
#> 15 0.010781814   0.37063086 0.20552593
#> 16 0.032638088   0.24866834 0.12027643
predict(res, X_test[1:5, ]) # probability of the positive class
#>          1          2          3          9         15 
#> 0.05175109 0.82120711 0.04336938 0.03587981 0.98912959
```

The selected model is `res$Model`, a `caret` `train` object trained on
all training samples with its selected hyperparameters (`bestTune`);
every model is in `res$ML_Models`. `res$Model$resample`, `$results` and
`$pred` hold its performance per resample, per hyperparameter
combination, and its out-of-fold predictions:

``` r

res$Model$bestTune
#>   alpha lambda
#> 1     0  0.001
head(res$Model$resample)
#>       AUROC     AUPRC  Accuracy      Brier    LogLoss   Resample
#> 1 0.9940838 0.9882944 0.7500000 0.02827953 0.11434122 Fold1.Rep1
#> 2 0.9988168 0.9979205 0.7500000 0.01431694 0.07422018 Fold2.Rep1
#> 3 0.9944960 0.9902098 0.7484277 0.03269064 0.12034373 Fold3.Rep1
head(res$Model$pred)
#>     Resample       yes rowIndex alpha lambda
#> 1 Fold1.Rep1 0.9998658      419     0  0.001
#> 2 Fold1.Rep1 0.9998503      199     0  0.001
#> 3 Fold1.Rep1 0.9998376      210     0  0.001
#> 4 Fold1.Rep1 0.9997970      467     0  0.001
#> 5 Fold1.Rep1 0.9994001      198     0  0.001
#> 6 Fold1.Rep1 0.9993432      444     0  0.001
```

`ggplot2::autoplot(res)` plots the cross-validation performance of every
model (mean and SD across resamples; the selected model in blue):

``` r

ggplot2::autoplot(res)
```

![Figure 1. Cross-validation AUROC of the trained
models.](a1_classification_files/figure-html/fig1-1.png)

Figure 1. Cross-validation AUROC of the trained models.

``` r

ggplot2::autoplot(res, metric = "AUPRC")
```

![Figure 2. Cross-validation AUPRC (the blue bar is still the model
selected by AUROC).](a1_classification_files/figure-html/fig1b-1.png)

Figure 2. Cross-validation AUPRC (the blue bar is still the model
selected by AUROC).

## **Predict on test data**

[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
applies the selected model to the test set (`target_var` in the order of
the rows of `test_data`, with both classes):

``` r

pred <- compute_prediction(model = res,
                           test_data = X_test,
                           target_var = y_test)
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
```

- `Performance`: AUROC, AUPRC, Brier score and log-loss, with 95%
  bootstrap intervals, the value of a model without information
  (`Baseline`) and the p-value of being no better than it
  (`Chance_pvalue`).
- `Predictions`: probabilities, predicted class (`group`, at the model’s
  threshold) and observed class of each sample.
- `Threshold_metrics`, `Confusion`: sensitivity, specificity, PPV, NPV,
  balanced accuracy, F1 and MCC at the threshold, and the counts behind
  them.

``` r

pred$Performance
#>    Metric   Estimate      Lower      Upper  Baseline Chance_pvalue
#> 1   AUROC 0.99516908 0.98770037 0.99978041 0.5000000   0.000999001
#> 2   AUPRC 0.98891282 0.97263252 0.99955104 0.3235294   0.000999001
#> 3   Brier 0.02559412 0.01352199 0.04113899 0.2188581   0.000999001
#> 4 LogLoss 0.10414896 0.07137703 0.14601103 0.6295013   0.000999001
head(pred$Predictions)
#>            no        yes group observed
#> 1  0.94824891 0.05175109    no       no
#> 2  0.17879289 0.82120711   yes       no
#> 3  0.95663062 0.04336938    no       no
#> 9  0.96412019 0.03587981    no       no
#> 15 0.01087041 0.98912959   yes      yes
#> 17 0.96460814 0.03539186    no       no
pred$Threshold_metrics
#>   Threshold           Metric  Estimate     Lower     Upper
#> 1       0.5      Sensitivity 0.9393939 0.8787879 0.9848485
#> 2       0.5      Specificity 0.9782609 0.9492754 1.0000000
#> 3       0.5              PPV 0.9538462 0.8985507 1.0000000
#> 4       0.5              NPV 0.9712230 0.9436620 0.9927536
#> 5       0.5 BalancedAccuracy 0.9588274 0.9249012 0.9855072
#> 6       0.5               F1 0.9465649 0.9051095 0.9777778
#> 7       0.5              MCC 0.9213545 0.8643496 0.9673302
```

[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
draws the ROC and precision-recall curves, with pointwise 95% bootstrap
bands:

``` r

curves <- plot_classification_performance(pred)
curves$ROC
```

![Figure 3. ROC curve on the test
set.](a1_classification_files/figure-html/fig2-1.png)

Figure 3. ROC curve on the test set.

``` r

curves$PRC
```

![Figure 4. Precision-recall curve on the test
set.](a1_classification_files/figure-html/fig3-1.png)

Figure 4. Precision-recall curve on the test set.

## **Compare and choose the models**

With a few dozen samples, the differences between the best models are
often within the noise.
[`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
tests the difference of each model with the selected one
(`Difference_pvalue`) and its chance level (`Chance_pvalue`, out-of-fold
AUROC against 1000 label shuffles):

``` r

compute_leaderboard(res, metric = "AUROC")
#>          Model Mean_AUROC     SD_AUROC Difference_pvalue Chance_pvalue
#> 1        RIDGE  0.9957989 0.0026216780                NA   0.000999001
#> 2          SDA  0.9957949 0.0021884679        0.99739238   0.000999001
#> 3   SVM_radial  0.9957425 0.0025244003        0.59175171   0.000999001
#> 4       GLMNET  0.9957416 0.0025170804        0.77906806   0.000999001
#> 5       SPLSDA  0.9955073 0.0026080348        0.87350119   0.000999001
#> 6          PAM  0.9954025 0.0014272447        0.79111795   0.000999001
#> 7   SVM_linear  0.9953471 0.0011677457        0.78936500   0.000999001
#> 8        LASSO  0.9948914 0.0018321311        0.81434763   0.000999001
#> 9       RANGER  0.9937082 0.0014522574        0.22152419   0.000999001
#> 10 NAIVE_BAYES  0.9930341 0.0018972045        0.25080858   0.000999001
#> 11         KNN  0.9918849 0.0058677943        0.32360763   0.000999001
#> 12          RF  0.9903028 0.0012454517        0.06480467   0.000999001
#> 13     XGboost  0.9890593 0.0005326123        0.08385219   0.000999001
#> 14         C50  0.9842453 0.0010159676        0.01804138   0.000999001
#> 15         BAG  0.9832850 0.0031105967        0.01482868   0.000999001
#> 16        CART  0.9428797 0.0409931311        0.27248197   0.000999001
```

[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
applies every model to the test set (`Chance_pvalue` adjusted for the
number of models):

``` r

pred_models <- compute_prediction_models(res, X_test, y_test)
pred_models$Summary[, c("Model", "Selected", "CV_AUROC", "Test_AUROC", "Test_AUROC_lower",
                        "Test_AUROC_upper", "Chance_pvalue")]
#>          Model Selected  CV_AUROC Test_AUROC Test_AUROC_lower Test_AUROC_upper
#> 1        RIDGE     TRUE 0.9957989  0.9951691        0.9885787        0.9998902
#> 2          SDA    FALSE 0.9957949  0.9944005        0.9858366        1.0000000
#> 3   SVM_radial    FALSE 0.9957425  0.9945103        0.9861660        0.9997804
#> 4       GLMNET    FALSE 0.9957416  0.9954985        0.9886885        0.9997804
#> 5       SPLSDA    FALSE 0.9955073  0.9948397        0.9867150        1.0000000
#> 6          PAM    FALSE 0.9954025  0.9939614        0.9855018        0.9995608
#> 7   SVM_linear    FALSE 0.9953471  0.9959376        0.9900060        1.0000000
#> 8        LASSO    FALSE 0.9948914  0.9936320        0.9845164        0.9998902
#> 9       RANGER    FALSE 0.9937082  0.9942907        0.9861633        0.9998902
#> 10 NAIVE_BAYES    FALSE 0.9930341  0.9935222        0.9849555        0.9995608
#> 11         KNN    FALSE 0.9918849  0.9921498        0.9790253        0.9997804
#> 12          RF    FALSE 0.9903028  0.9933026        0.9844038        0.9995608
#> 13     XGboost    FALSE 0.9890593  0.9929732        0.9845191        0.9995608
#> 14         C50    FALSE 0.9842453  0.9954985        0.9888011        0.9996706
#> 15         BAG    FALSE 0.9832850  0.9929183        0.9841335        0.9995608
#> 16        CART    FALSE 0.9428797  0.9425231        0.9040679        0.9765042
#>    Chance_pvalue
#> 1    0.000999001
#> 2    0.000999001
#> 3    0.000999001
#> 4    0.000999001
#> 5    0.000999001
#> 6    0.000999001
#> 7    0.000999001
#> 8    0.000999001
#> 9    0.000999001
#> 10   0.000999001
#> 11   0.000999001
#> 12   0.000999001
#> 13   0.000999001
#> 14   0.000999001
#> 15   0.000999001
#> 16   0.000999001
```

``` r

curves_models <- plot_classification_performance(pred_models, models = pred_models$Summary$Model[1:5])
curves_models$ROC
```

![Figure 5. ROC curves of the five best models in cross-validation, on
the test set.](a1_classification_files/figure-html/fig-models-1.png)

Figure 5. ROC curves of the five best models in cross-validation, on the
test set.

``` r

curves_models$PRC
```

![Figure 6. Precision-recall curves of the same
models.](a1_classification_files/figure-html/fig-models-prc-1.png)

Figure 6. Precision-recall curves of the same models.

[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
makes another trained model the selected one, for
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`predict()`](https://rdrr.io/r/stats/predict.html), SHAP and the other
functions:

``` r

res_second <- select_model(res, pred_models$Summary$Model[2]) # second best in cross-validation
res_second
#> pipeML model (classification)
#> Selected model: SDA - trained on 479 samples and 9 features
#> Cross-validation AUROC (mean over 3 resamples): 0.996 (SD 0.002)
#> 16 models compared: see summary() and autoplot()
```

Choosing a model because it predicts the test set best makes its test
performance optimistic. To keep it honest:

- choose the selection rule (`metric`, inner cross-validation) before
  training, from the training data only;
- among models whose cross-validation performance is within the noise
  ([`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)),
  take the simplest one (e.g. LASSO before XGBoost);
- report every model tried
  ([`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)),
  not only the chosen one;
- if you switch to another model because of its test results, confirm it
  on a new cohort.

To check that the model beats chance and simpler models (shuffled
labels, clinical or signature baselines), see the [model checks
article](https://verapancaldilab.github.io/pipeML/articles/a7_model_checks.md).

## **Options of `train_models()`**

Each option is an argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and can be combined with the others
([`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).

### **Cross-validation folds**

|  | `inner_cv = "kfold"` (default) | `inner_cv = "leave_one_cohort_out"` |
|----|----|----|
| Folds | `k_folds` random folds, repeated `n_rep` times | One per cohort of `batch_var` |
| Validation samples | From the same cohorts as the training samples | From a cohort not seen in training |
| Selects the model that best predicts | New samples of the same cohorts | A new cohort |
| `batch_var` | Optional (folds stratified by cohort) | Required (at least 2 cohorts) |

``` r

# cohort: the cohort of each training sample, in the order of the rows of X_train
res_loco <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                         positive_class = "1", batch_var = cohort, inner_cv = "leave_one_cohort_out")
```

### **Models and hyperparameter grids**

- **methods**: the models to train, by name, in any case
  (e.g. `c("GLMNET", "RF", "PAM")`).
- **custom_models**: other [caret
  models](https://topepo.github.io/caret/available-models.html), as a
  named list.
- **tune_grids**: grids replacing the default grid of some models
  (hyperparameter names in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  Details).
- **random_search**: a number of combinations drawn at random per model,
  instead of the default grids.

``` r

res_choice <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                           positive_class = "1",
                           methods = c("GLMNET", "RF", "KNN", "PAM"),
                           custom_models = list(PLS = list(method = "pls", grid = data.frame(ncomp = 1:4))),
                           tune_grids = list(KNN = data.frame(k = c(5, 11, 21))))
```

### **Stacked ensemble**

`stacking = TRUE` adds `STACK`: a logistic regression with non-negative
weights on the out-of-fold predictions of the models.

``` r

res_stack <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                          positive_class = "1", methods = c("GLMNET", "RF", "KNN"), stacking = TRUE)
res_stack$ML_Models$STACK$Stack_weights
```

### **Decision threshold**

`threshold` chooses the threshold on the out-of-fold predictions of the
selected model (never on the test set): `"youden"`,
`c(sensitivity = 0.9)` or `c(specificity = 0.9)`.
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
applies it unchanged:

``` r

res_thr <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                        positive_class = "1", methods = "LASSO", k_folds = 3, n_rep = 1,
                        threshold = "youden")
#> Best ML model found:  LASSO 
#> Returning model trained
res_thr$Model$Threshold
#> [1] 0.1712831
pred_thr <- compute_prediction(res_thr, X_test, target_var = y_test)
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
pred_thr$Confusion
#>   Threshold TP FN  TN FP
#> 1 0.1712831 66  0 133  5
```

### **Calibrated probabilities**

`calibrate = TRUE` corrects overconfident probabilities by Platt
scaling, fitted on the out-of-fold predictions of the selected model
(AUROC unchanged; Brier, log-loss and threshold change):

``` r

res_cal <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                        positive_class = "1", methods = "KNN", k_folds = 3, n_rep = 1,
                        calibrate = TRUE)
#> Best ML model found:  KNN 
#> Returning model trained
res_cal$Model$Calibration # b < 1: the model was overconfident
#>         a         b 
#> 0.8163748 0.1549949
```

### **Clinical covariates and missing values**

`covariates` names clinical columns of `features_train` (age, sex,
stage…). They are always kept (never removed by feature selection, never
given to a fold construction function), categorical ones become 0/1
columns, and LASSO, RIDGE and GLMNET do not penalize them.
`impute = "median"` fills missing values with medians learned inside
each fold.

``` r

X_train$stage <- factor(clinical_train$stage, levels = c("I", "II", "III"))
X_train$age <- clinical_train$age
res_clin <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                         positive_class = "1", covariates = c("stage", "age"), impute = "median")
```

### **Scaling and feature selection inside the folds**

`scaling` (`"pooled"`, `"within_cohort"`, `"combat"`) and
`feature_selection` (`"auc"`, `"lasso"`, `"boruta"`) are learned on the
training samples of each fold and applied to its validation samples.
Don’t scale, correct batches or select features on all the samples
before
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md):
the validation and test samples would then shape them.

``` r

res_sel <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                        positive_class = "1", scaling = "pooled", feature_selection = "auc")
res_sel$Custom_output$Selected_features
```

## **Explaining the model**

[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
explains the predictions of the selected model, and
[`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md)
shows the most important features, one point per sample coloured by its
value of the feature:

``` r

set.seed(123) # background samples are random
shap <- compute_shap_values(model_trained = res)
#> Computing SHAP values of the final model on 479 training samples and 9 features...
#> Warning: SHAP values did not converge for 358 samples.
#> SHAP analysis finished!
plot_shap_summary(shap, top_n = 9)
```

![Figure 7. SHAP values of the selected
model.](a1_classification_files/figure-html/fig-shap-1.png)

Figure 7. SHAP values of the selected model.

[`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md)
shows how the prediction changes with a feature:

``` r

plot_partial_dependence(res, features = c("Cl.thickness", "Bare.nuclei"))
```

![Figure 8. Partial dependence of the predicted probability on two
features.](a1_classification_files/figure-html/fig-pdp-1.png)

Figure 8. Partial dependence of the predicted probability on two
features.

See the [SHAP
article](https://verapancaldilab.github.io/pipeML/articles/a3_shap.md)
for permutation importance and how to read these plots.
