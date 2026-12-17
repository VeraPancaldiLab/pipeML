# Classification tasks

``` r

library(pipeML)
library(dplyr)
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

The four metrics measure different things, from the predicted
probability of the positive class of each sample:

- **AUROC** (area under the ROC curve): the probability that a random
  positive sample gets a higher probability than a random negative one.
  It only depends on the order of the samples: 0.5 is random, 1 is
  perfect.
- **AUPRC** (area under the precision-recall curve): the average
  precision (share of true positives among the samples predicted
  positive) over all the levels of recall (share of the positives
  found). A random model gets the proportion of positives, so it is more
  informative than the AUROC when positives are rare.
- **Brier score**: the mean squared difference between the predicted
  probability and the outcome (1 for a positive, 0 for a negative). 0 is
  perfect; lower is better.
- **Log-loss**: the mean of -log(probability given to the observed
  class). It punishes confident wrong predictions much more than the
  Brier score. 0 is perfect; lower is better.

AUROC and AUPRC measure how well the model ranks the samples, Brier
score and log-loss how close its probabilities are to the outcomes
(calibration and ranking together).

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
#> Estimating optimal shrinkage intensity lambda.freq (frequencies): 0.025 
#> Estimating variances (pooled across classes)
#> Estimating optimal shrinkage intensity lambda.var (variance vector): 0.121 
#> Computing inverse correlation matrix (pooled across classes)
#> Specified shrinkage intensity lambda (correlation matrix): 0.5 
#> Prediction uses 9 features.
```

Printing the result gives the selected model and its cross-validation
performance:

``` r

res
#> pipeML model (classification)
#> Selected model: RIDGE - trained on 479 samples and 9 features
#> Cross-validation AUROC (mean over 3 resamples): 0.996 (SD 0.003)
#> 16 models compared: see summary() and autoplot()
```

`summary(res)` (the same table as `res$CV_metrics`) gives the
cross-validation performance of every model, from best to worst by the
selection metric: the mean and SD across resamples of each metric:

``` r

knitr::kable(head(summary(res)), digits = 3)
```

| model | Mean_AUROC | SD_AUROC | Mean_AUPRC | SD_AUPRC | Mean_Brier | SD_Brier | Mean_LogLoss | SD_LogLoss |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| RIDGE | 0.996 | 0.003 | 0.992 | 0.005 | 0.025 | 0.010 | 0.103 | 0.025 |
| SDA | 0.996 | 0.002 | 0.992 | 0.004 | 0.031 | 0.013 | 0.198 | 0.076 |
| SVM_radial | 0.996 | 0.003 | 0.992 | 0.005 | 0.023 | 0.009 | 0.085 | 0.023 |
| GLMNET | 0.996 | 0.003 | 0.992 | 0.005 | 0.024 | 0.009 | 0.094 | 0.024 |
| SPLSDA | 0.996 | 0.003 | 0.991 | 0.005 | 0.098 | 0.007 | 0.369 | 0.016 |
| PAM | 0.995 | 0.001 | 0.991 | 0.003 | 0.028 | 0.011 | 0.097 | 0.025 |

[`predict()`](https://rdrr.io/r/stats/predict.html) gives the
probability of the positive class for new samples:

``` r

knitr::kable(data.frame(Probability = predict(res, X_test[1:5, ])), digits = 3)
```

|     | Probability |
|:----|------------:|
| 1   |       0.052 |
| 2   |       0.821 |
| 3   |       0.043 |
| 9   |       0.036 |
| 15  |       0.989 |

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

Each option below is an argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and can be combined with the others
([`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).
For folds built from cohorts (`batch_var`,
`inner_cv = "leave_one_cohort_out"`), see the [multi-cohort
article](https://verapancaldilab.github.io/pipeML/articles/a4_lodo.md).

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

Stacking combines several models into one: a second model (the
meta-learner) learns how much to trust each of them from their
out-of-fold predictions, that is, predictions made on samples the models
did not see during training. `stacking = TRUE` adds the model `STACK`, a
logistic regression with non-negative weights on the out-of-fold
probabilities of the trained models; a weight of 0 leaves a model out of
the ensemble.

``` r

res_stack <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                          positive_class = "1", methods = c("GLMNET", "RF", "KNN"), stacking = TRUE)
res_stack$ML_Models$STACK$Stack_weights
```

### **Decision threshold**

A sample is predicted positive when its probability is at or above the
decision threshold (0.5 by default). `threshold` chooses another
threshold on the out-of-fold predictions of the selected model (never on
the test set), and
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
applies it unchanged:

- `"youden"`: the threshold that maximizes Youden’s index, sensitivity +
  specificity - 1, which weighs the two kinds of errors equally;
- `c(sensitivity = 0.9)` or `c(specificity = 0.9)`: the threshold that
  reaches that sensitivity (or specificity) with the best specificity
  (or sensitivity), when missing one kind of sample costs more than the
  other.

``` r

res_thr <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                        positive_class = "1", methods = "LASSO", k_folds = 3, n_rep = 1,
                        threshold = "youden")
res_thr$Model$Threshold
#> [1] 0.2548768
```

### **Calibrated probabilities**

A model is calibrated when its probabilities match the observed
frequencies: among samples predicted at 0.8, about 80% are positive.
Platt scaling corrects the probabilities with a logistic regression of
the outcome on their log-odds,
`p_calibrated = 1 / (1 + exp(-(a + b * log(p / (1 - p)))))`: `b < 1`
shrinks overconfident probabilities towards the middle, and
`a = 0, b = 1` leaves them unchanged. `calibrate = TRUE` fits it on the
out-of-fold predictions of the selected model. The order of the samples,
and therefore the AUROC, does not change; the Brier score, the log-loss
and the threshold do.

``` r

res_cal <- train_models(features_train = X_train, target_var = y_train, task_type = "classification",
                        positive_class = "1", methods = "KNN", k_folds = 3, n_rep = 1,
                        calibrate = TRUE)
res_cal$Model$Calibration # a and b; b < 1: the model was overconfident
#>         a         b 
#> 0.6746396 0.1432662
```

### **Clinical covariates and missing values**

A covariate is a known variable of each sample that may affect the
outcome on its own, such as age, sex or tumour stage. `covariates` names
such columns of `features_train`, so that the model always uses them
next to the other features; the other features then show what they add
to the known factors. They are always kept (never removed by feature
selection, never given to a fold construction function), categorical
ones become 0/1 columns, and LASSO, RIDGE and GLMNET do not penalize
them. `impute = "median"` fills missing values with medians learned
inside each fold.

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

## **Predict on test data**

[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
applies the selected model to the test set (`target_var` in the order of
the rows of `test_data`, with both classes):

``` r

pred <- compute_prediction(model = res,
                           test_data = X_test,
                           target_var = y_test)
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
#> 1   AUROC 0.99516908 0.98847167 0.99967062 0.5000000   0.000999001
#> 2   AUPRC 0.98891282 0.97345197 0.99930583 0.3235294   0.000999001
#> 3   Brier 0.02559412 0.01234500 0.04028333 0.2188581   0.000999001
#> 4 LogLoss 0.10414896 0.06905871 0.14600611 0.6295013   0.000999001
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
#> 3       0.5              PPV 0.9538462 0.8970588 1.0000000
#> 4       0.5              NPV 0.9712230 0.9440559 0.9927536
#> 5       0.5 BalancedAccuracy 0.9588274 0.9255517 0.9855072
#> 6       0.5               F1 0.9465649 0.9047619 0.9846154
#> 7       0.5              MCC 0.9213545 0.8643496 0.9776021
```

How the intervals and p-values of `Performance` are obtained:

- **95% intervals**: the test samples are resampled with replacement
  1000 times, positives and negatives separately (stratified bootstrap),
  and the metric is computed on each resample; the interval goes from
  the 2.5th to the 97.5th percentile.
- **AUROC and AUPRC**: the observed classes of the test samples are
  shuffled 1000 times, keeping the predictions, which gives the values
  reached by chance (about 0.5 for the AUROC, the proportion of
  positives for the AUPRC).
  `Chance_pvalue = (1 + number of shuffles with a value >= the observed one) / (1000 + 1)`,
  so the smallest possible p-value is 1/1001.
- **Brier score and log-loss**: shuffling the classes gives a worse
  score than a model without information, so they are compared with
  `Baseline`, the score of a model that predicts the proportion of
  positives for every sample (no information about the sample). The 1000
  bootstrap resamples of the intervals give the score of the model on
  each resample, and
  `Chance_pvalue = (1 + number of resamples where the model is not better than Baseline) / (1000 + 1)`;
  lower is better for both scores, so “not better” means a score at
  least as high as `Baseline`.

The decision threshold of `res_thr` ([Decision
threshold](#decision-threshold)) is applied unchanged to the test set:

``` r

pred_thr <- compute_prediction(res_thr, X_test, target_var = y_test)
pred_thr$Confusion
#>   Threshold TP FN  TN FP
#> 1 0.2548768 66  0 134  4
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

## **Explaining the model**

SHAP values split each prediction into the contribution of each feature:
for a sample, the average prediction of the model plus the SHAP values
of its features gives its prediction (see the [SHAP
article](https://verapancaldilab.github.io/pipeML/articles/a3_shap.md)).
[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
computes them for the selected model, and
[`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md)
shows the most important features, one point per sample coloured by its
value of the feature:

``` r

set.seed(123) # background samples are random
shap <- compute_shap_values(model_trained = res)
#> Warning: SHAP values did not converge for 358 samples.
plot_shap_summary(shap, top_n = 9)
```

![Figure 5. SHAP values of the selected
model.](a1_classification_files/figure-html/fig-shap-1.png)

Figure 5. SHAP values of the selected model.

[`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md)
shows how the prediction changes with a feature:

``` r

plot_partial_dependence(res, features = c("Cl.thickness", "Bare.nuclei"))
```

![Figure 6. Partial dependence of the predicted probability on two
features.](a1_classification_files/figure-html/fig-pdp-1.png)

Figure 6. Partial dependence of the predicted probability on two
features.

See the [SHAP
article](https://verapancaldilab.github.io/pipeML/articles/a3_shap.md)
for permutation importance and how to read these plots.

## **Compare and choose the models**

With a few dozen samples, the differences between the best models are
often within the noise.
[`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
compares each model with the selected one in cross-validation:

``` r

compute_leaderboard(res, metric = "AUROC")
#>          Model Mean_AUROC    SD_AUROC Difference_pvalue Chance_pvalue
#> 1        RIDGE  0.9957989 0.002621678                NA   0.000999001
#> 2          SDA  0.9957949 0.002188468        0.99739238   0.000999001
#> 3   SVM_radial  0.9957425 0.002524400        0.59175171   0.000999001
#> 4       GLMNET  0.9957416 0.002517080        0.77906806   0.000999001
#> 5       SPLSDA  0.9955073 0.002608035        0.87350119   0.000999001
#> 6          PAM  0.9954025 0.001427245        0.79111795   0.000999001
#> 7   SVM_linear  0.9953471 0.001167746        0.78936500   0.000999001
#> 8        LASSO  0.9948914 0.001832131        0.81434763   0.000999001
#> 9       RANGER  0.9930845 0.001213003        0.17924014   0.000999001
#> 10 NAIVE_BAYES  0.9930341 0.001897204        0.25080858   0.000999001
#> 11         KNN  0.9918849 0.005867794        0.32360763   0.000999001
#> 12     XGboost  0.9902445 0.001368119        0.07580619   0.000999001
#> 13          RF  0.9900715 0.001880254        0.06053882   0.000999001
#> 14         BAG  0.9851775 0.005463024        0.15172947   0.000999001
#> 15         C50  0.9842453 0.001015968        0.01804138   0.000999001
#> 16        CART  0.9428797 0.040993131        0.27248197   0.000999001
```

- **`Difference_pvalue`**: for each resample, the metric of the model
  minus that of the selected model, tested with the corrected resampled
  t-test (Nadeau and Bengio, 2003). The resamples share most of their
  training samples, so their values are correlated and a plain paired
  t-test would be too optimistic: the variance of the mean difference is
  multiplied by `1/J + n_test/n_train` instead of `1/J` (`J` resamples,
  `n_test` and `n_train` validation and training samples per resample).
  A p-value above 0.05 means the data cannot tell the two models apart.
- **`Chance_pvalue`**: the AUROC of the out-of-fold predictions of each
  model is compared with the AUROC of the same predictions after
  shuffling the outcomes 1000 times. The p-value is the share of
  shuffles in which the best of all the models reaches the observed
  AUROC (max-T), so it accounts for picking the best of several models.

[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
applies every model to the test set. Its `Chance_pvalue` is computed as
in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
(test classes shuffled 1000 times), with the max-T correction for the
number of models:

``` r

pred_models <- compute_prediction_models(res, X_test, y_test)
pred_models$Summary[, c("Model", "Selected", "CV_AUROC", "Test_AUROC", "Test_AUROC_lower",
                        "Test_AUROC_upper", "Chance_pvalue")]
#>          Model Selected  CV_AUROC Test_AUROC Test_AUROC_lower Test_AUROC_upper
#> 1        RIDGE     TRUE 0.9957989  0.9951691        0.9871542        1.0000000
#> 2          SDA    FALSE 0.9957949  0.9944005        0.9862731        0.9996734
#> 3   SVM_radial    FALSE 0.9957425  0.9945103        0.9862676        0.9994538
#> 4       GLMNET    FALSE 0.9957416  0.9954985        0.9890179        0.9997804
#> 5       SPLSDA    FALSE 0.9955073  0.9948397        0.9879227        1.0000000
#> 6          PAM    FALSE 0.9954025  0.9939614        0.9859464        0.9995608
#> 7   SVM_linear    FALSE 0.9953471  0.9959376        0.9898990        0.9998902
#> 8        LASSO    FALSE 0.9948914  0.9936320        0.9847387        1.0000000
#> 9       RANGER    FALSE 0.9930845  0.9950593        0.9875906        1.0000000
#> 10 NAIVE_BAYES    FALSE 0.9930341  0.9935222        0.9848430        0.9993412
#> 11         KNN    FALSE 0.9918849  0.9921498        0.9795784        0.9997255
#> 12     XGboost    FALSE 0.9902445  0.9906675        0.9782554        0.9998902
#> 13          RF    FALSE 0.9900715  0.9933575        0.9831920        0.9998902
#> 14         BAG    FALSE 0.9851775  0.9947299        0.9869304        0.9995622
#> 15         C50    FALSE 0.9842453  0.9954985        0.9885815        0.9995608
#> 16        CART    FALSE 0.9428797  0.9425231        0.8984752        0.9785944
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

![Figure 7. ROC curves of the five best models in cross-validation, on
the test set.](a1_classification_files/figure-html/fig-models-1.png)

Figure 7. ROC curves of the five best models in cross-validation, on the
test set.

``` r

curves_models$PRC
```

![Figure 8. Precision-recall curves of the same
models.](a1_classification_files/figure-html/fig-models-prc-1.png)

Figure 8. Precision-recall curves of the same models.

[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
makes another trained model the selected one, for
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`predict()`](https://rdrr.io/r/stats/predict.html), [SHAP
values](https://verapancaldilab.github.io/pipeML/articles/a3_shap.md)
and the other functions:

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

### **Shuffled training labels**

With many features, few samples and many models, the best model can
reach a high cross-validation AUROC on noise. With
`shuffle_labels = TRUE`,
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
trains the models again 100 times after shuffling the training labels
(within each cohort when `batch_var` is given): all the models, the
tuning and the selection. Shuffled labels carry no information, so these
runs show what the whole pipeline reaches by chance.
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
then also predicts the test samples with the model selected in each
shuffle. Each shuffle takes the time of one training, so here the model
is LASSO only:

``` r

set.seed(3)
res_lasso <- train_models(features_train = X_train, target_var = y_train,
                          task_type = "classification", positive_class = "1",
                          methods = "LASSO", k_folds = 3, n_rep = 1, shuffle_labels = TRUE)
pred_lasso <- compute_prediction(res_lasso, X_test, target_var = y_test)
pred_lasso$Label_shuffle$Summary
#>       Metric  Observed Null_mean    Null_SD Null_lower Null_median Null_upper
#> 1   CV_AUROC 0.9955715 0.5231379 0.02247493 0.50000000   0.5201231  0.5823484
#> 2 Test_AUROC 0.9936320 0.5052613 0.24684238 0.03942413   0.5000000  0.9737127
#>       Pvalue
#> 1 0.00990099
#> 2 0.00990099
```

`Pvalue = (1 + number of shuffles with an AUROC >= the observed one) / (100 + 1)`,
so it cannot be below 1/101. `Null_mean`, `Null_SD` and the percentiles
describe the AUROC reached on shuffled labels.
[`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
draws them:

``` r

plot_baselines(pred_lasso)$Shuffle
```

![Figure 9. AUROC of the pipeline with shuffled training labels (grey)
and with the real labels
(blue).](a1_classification_files/figure-html/fig-shuffle-1.png)

Figure 9. AUROC of the pipeline with shuffled training labels (grey) and
with the real labels (blue).

With 9 features and one model, the AUROC on shuffled labels stays close
to 0.5. With thousands of omics features and 16 models it can move well
above 0.5, and the observed AUROC must be read against it.

To compare the model with clinical variables or a published signature,
see the [baselines
article](https://verapancaldilab.github.io/pipeML/articles/a7_model_checks.md).
