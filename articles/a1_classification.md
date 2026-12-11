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
benign).

``` r

data <- pipeML::data_example_classification
X <- data %>% dplyr::select(-target)
y <- data$target
```

Split the samples into a training and a test set:

``` r

set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)

X_train <- X[train_idx, ]
X_test  <- X[-train_idx, ]
y_train <- y[train_idx]
y_test  <- y[-train_idx]
```

## **Train models**

[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
trains and tunes 16 classification algorithms with repeated stratified
k-fold cross-validation, and selects the best one: bagged trees (`BAG`),
random forest (`RF`, and `RANGER` with the faster ranger
implementation), C5.0 (`C50`), elastic net (`GLMNET`), lasso (`LASSO`),
ridge (`RIDGE`), k-nearest neighbours (`KNN`), CART (`CART`), radial and
linear SVM (`SVM_radial`, `SVM_linear`), XGBoost (`XGboost`), and four
models suited to high-dimensional omics data: nearest shrunken centroids
(`PAM`), sparse PLS discriminant analysis (`SPLSDA`), shrinkage
discriminant analysis (`SDA`) and naive Bayes (`NAIVE_BAYES`). A model
whose package is not installed is skipped with a warning that gives the
command to install it. See [Options of
`train_models()`](#choose-the-models) to train only some of them, add
other models, change their grids or build a stacked ensemble.

Key parameters:

- **target_var**: the outcome of each sample, in the order of the rows
  of `features_train`
- **positive_class**: value of `target_var` considered as the positive
  class
- **metric**: metric used to tune the hyperparameters of each model and
  to select the best model: `"AUROC"` (default), `"AUPRC"`, `"Brier"` or
  `"LogLoss"` (how close the predicted probabilities are to the outcome;
  the lower, the better).
- **k_folds**, **n_rep**: number of folds and repetitions of the
  cross-validation
- **ncores**: number of cores used to run the folds in parallel
- **output_dir**: folder where the plots are saved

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

`res` prints a short summary (task, selected model, its cross-validation
performance, number of samples and features). `summary(res)` gives the
cross-validation performance of every model, `ggplot2::autoplot(res)`
plots it (`metric = "AUROC"` or `"AUPRC"`), and
`predict(res, new_features)` returns the probability of the positive
class for new samples:

``` r

res
#> pipeML model (classification)
#> Selected model: RIDGE - trained on 479 samples and 9 features
#> Cross-validation AUROC (mean over 3 resamples): 0.996 (SD 0.003)
#> 16 models compared: see summary() and autoplot()
summary(res)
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
predict(res, X_test[1:5, ])
#>          1          2          3          9         15 
#> 0.05175109 0.82120711 0.04336938 0.03587981 0.98912959
```

`res` can be given directly to
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md),
[`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
and
[`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md).
The selected model is `res$Model`, a `caret` `train` object, trained on
all training samples with the hyperparameters selected by `metric` (in
`bestTune`):

``` r

res$Model
#> glmnet 
#> 
#> 479 samples
#>   9 predictor
#>   2 classes: 'no', 'yes' 
#> 
#> No pre-processing
#> Resampling: None
res$Model$bestTune
#>   alpha lambda
#> 1     0  0.001
```

``` r

names(res$ML_Models)
#>  [1] "BAG"         "RF"          "C50"         "GLMNET"      "KNN"        
#>  [6] "CART"        "LASSO"       "RIDGE"       "SVM_radial"  "SVM_linear" 
#> [11] "XGboost"     "RANGER"      "PAM"         "SPLSDA"      "SDA"        
#> [16] "NAIVE_BAYES"
```

`res$CV_metrics` (also `summary(res)`) compares the cross-validation
performance of all the algorithms: for each model, the mean and SD
across resamples of the four cross-validation metrics. They are computed
in every resample, whatever `metric` is. The selected model keeps the
cross-validation details of `caret`: `res$Model$resample` has its
performance in each resample (one row per resample, `Resample` names the
fold and repetition), `res$Model$results` the mean and SD across
resamples of each hyperparameter combination (`Mean_AUROC`, `SD_AUROC`,
…), and `res$Model$pred` its out-of-fold predictions (probability `yes`
of the positive class, row of the sample in `rowIndex`, resample and
hyperparameters):

``` r

res$CV_metrics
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
head(res$Model$resample)
#>       AUROC     AUPRC  Accuracy      Brier    LogLoss   Resample
#> 1 0.9940838 0.9882944 0.7500000 0.02827953 0.11434122 Fold1.Rep1
#> 2 0.9988168 0.9979205 0.7500000 0.01431694 0.07422018 Fold2.Rep1
#> 3 0.9944960 0.9902098 0.7484277 0.03269064 0.12034373 Fold3.Rep1
head(res$Model$results)
#>   alpha      lambda Mean_AUROC Mean_AUPRC Mean_Brier Mean_LogLoss    SD_AUROC
#> 1     0 0.001000000  0.9957989  0.9921415 0.02509571    0.1029684 0.002621678
#> 2     0 0.001438450  0.9957989  0.9921415 0.02509571    0.1029684 0.002621678
#> 3     0 0.002069138  0.9957989  0.9921415 0.02509571    0.1029684 0.002621678
#> 4     0 0.002976351  0.9957989  0.9921415 0.02509571    0.1029684 0.002621678
#> 5     0 0.004281332  0.9957989  0.9921415 0.02509571    0.1029684 0.002621678
#> 6     0 0.006158482  0.9957989  0.9921415 0.02509571    0.1029684 0.002621678
#>      SD_AUPRC    SD_Brier SD_LogLoss
#> 1 0.005095525 0.009591702 0.02507692
#> 2 0.005095525 0.009591702 0.02507692
#> 3 0.005095525 0.009591702 0.02507692
#> 4 0.005095525 0.009591702 0.02507692
#> 5 0.005095525 0.009591702 0.02507692
#> 6 0.005095525 0.009591702 0.02507692
head(res$Model$pred)
#>     Resample       yes rowIndex alpha lambda
#> 1 Fold1.Rep1 0.9998658      419     0  0.001
#> 2 Fold1.Rep1 0.9998503      199     0  0.001
#> 3 Fold1.Rep1 0.9998376      210     0  0.001
#> 4 Fold1.Rep1 0.9997970      467     0  0.001
#> 5 Fold1.Rep1 0.9994001      198     0  0.001
#> 6 Fold1.Rep1 0.9993432      444     0  0.001
```

`ggplot2::autoplot(res)` and `ggplot2::autoplot(res, metric = "AUPRC")`
plot both tables (Figures 1 and 2); with `output_dir`, they are also
saved there (`AUROC_CV_methods.pdf` and `AUPRC_CV_methods.pdf`). In each
plot:

![Figure 1. Cross-validation AUROC of the trained
models.](a1_classification_files/figure-html/fig1-1.png)

Figure 1. Cross-validation AUROC of the trained models.

![Figure 2. Cross-validation AUPRC of the trained models. The blue bar
is still the model selected by
AUROC.](a1_classification_files/figure-html/fig1b-1.png)

Figure 2. Cross-validation AUPRC of the trained models. The blue bar is
still the model selected by AUROC.

## **Predict on test data**

[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
applies the selected model to the test set. The test data must contain
the features used for training (the positive class is the one given to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
and `target_var` must be in the order of the rows of `test_data`,
without missing values and with samples of both classes (AUROC and AUPRC
cannot be calculated otherwise):

``` r

pred <- compute_prediction(model = res,
                           test_data = X_test,
                           target_var = y_test)
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
```

`Performance` gives the AUROC and AUPRC, Brier score and log-loss (the
lower, the better: they measure how close the probabilities are to the
observed classes). `Estimate` is the value on all the test samples,
`Lower` and `Upper` its 95% confidence interval from 1000 bootstrap
resamples, and `Baseline` the value of a model without information.

``` r

pred$Performance
#>    Metric   Estimate      Lower      Upper  Baseline Chance_pvalue
#> 1   AUROC 0.99516908 0.98770037 0.99978041 0.5000000   0.000999001
#> 2   AUPRC 0.98891282 0.97263252 0.99955104 0.3235294   0.000999001
#> 3   Brier 0.02559412 0.01352199 0.04113899 0.2188581   0.000999001
#> 4 LogLoss 0.10414896 0.07137703 0.14601103 0.6295013   0.000999001
```

`Predictions` has one row per test sample: the probability of each class
(`yes` is the positive class), the predicted class (`group`: `yes` when
the probability is at least the model’s threshold) and the observed
class:

``` r

head(pred$Predictions)
#>            no        yes group observed
#> 1  0.94824891 0.05175109    no       no
#> 2  0.17879289 0.82120711   yes       no
#> 3  0.95663062 0.04336938    no       no
#> 9  0.96412019 0.03587981    no       no
#> 15 0.01087041 0.98912959   yes      yes
#> 17 0.96460814 0.03539186    no       no
```

`Threshold_metrics` gives the performance at the model’s decision
threshold (0.5, or the threshold chosen with
`train_models(threshold = )`, see [Decision
threshold](#decision-threshold)): sensitivity, specificity, positive and
negative predictive values, balanced accuracy, F1 score and MCC, with
their 95% bootstrap confidence intervals. `Confusion` has the numbers of
true and false positives and negatives behind them:

``` r

pred$Threshold_metrics
#>   Threshold           Metric  Estimate     Lower     Upper
#> 1       0.5      Sensitivity 0.9393939 0.8787879 0.9848485
#> 2       0.5      Specificity 0.9782609 0.9492754 1.0000000
#> 3       0.5              PPV 0.9538462 0.8985507 1.0000000
#> 4       0.5              NPV 0.9712230 0.9436620 0.9927536
#> 5       0.5 BalancedAccuracy 0.9588274 0.9249012 0.9855072
#> 6       0.5               F1 0.9465649 0.9051095 0.9777778
#> 7       0.5              MCC 0.9213545 0.8643496 0.9673302
pred$Confusion
#>   Threshold TP FN  TN FP
#> 1       0.5 62  4 135  3
```

`plot_classification_performance(pred)` draws the ROC and
precision-recall curves (Figures 3 and 4). The shaded areas are
pointwise 95% bootstrap confidence bands.

![Figure 3. ROC curve on the test
set.](a1_classification_files/figure-html/fig2-1.png)

Figure 3. ROC curve on the test set.

![Figure 4. Precision-recall curve on the test
set.](a1_classification_files/figure-html/fig3-1.png)

Figure 4. Precision-recall curve on the test set.

## **Compare and choose the models**

### **Cross-validation leaderboard**

The best model in cross-validation is not necessarily better than the
next ones: with a few dozen samples, the differences between models are
often within the noise.
[`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
gives, for each model:

- the mean and SD of a metric across resamples, and the p-value of its
  difference with the selected model (`Difference_pvalue`).
- the chance level (`Chance_pvalue`): the AUROC of the out-of-fold
  predictions of each model, compared with the AUROC of the same
  predictions after shuffling the labels (1000 times).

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

### **All the models on the test set**

Several models often have a similar cross-validation performance, and
the selected model is not always the one that predicts new samples best.
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
applies every trained model (or those named in `models`) to the test
set, and gives the cross-validation and test performance of each, with
the chance level of its test AUROC (`Chance_pvalue`, adjusted for the
number of models compared).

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

[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
draws the ROC and precision-recall curves of several models (here the
five best in cross-validation), or of a single model with its confidence
band:

``` r

curves_models <- plot_classification_performance(pred_models, models = pred_models$Summary$Model[1:5])
curves_models$ROC
```

![Figure 5. ROC curves of the five best models in cross-validation, on
the test set.](a1_classification_files/figure-html/fig-models-1.png)

Figure 5. ROC curves of the five best models in cross-validation, on the
test set.

[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
makes another trained model the selected one:
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
and the other functions then use it.

``` r

res_second <- select_model(res, pred_models$Summary$Model[2]) # the second best model in cross-validation
res_second
#> pipeML model (classification)
#> Selected model: SDA - trained on 479 samples and 9 features
#> Cross-validation AUROC (mean over 3 resamples): 0.996 (SD 0.002)
#> 16 models compared: see summary() and autoplot()
```

## **Options of `train_models()`**

The examples above use the default settings. Each option below is an
argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
and can be combined with the others. All of them are described in the
help page of the function,
[`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

### **Cross-validation folds**

The hyperparameters and the model are chosen on the folds of the
training samples. Two arguments decide how these folds are made:

- **inner_cv = “kfold”** (default): repeated k-fold cross-validation.
  The samples are split at random into `k_folds` folds, stratified by
  outcome; each fold is predicted by the models trained on the other
  folds, and this is repeated `n_rep` times with new random splits (here
  `k_folds = 5`, `n_rep = 2`: 10 folds). When `batch_var` gives the
  cohort of each sample, the folds are also stratified by cohort, so
  every fold holds samples of every cohort.
- **inner_cv = “leave_one_cohort_out”**: one fold per cohort of
  `batch_var` (required). The models are trained on all the other
  cohorts and validated on the whole left-out cohort, so the validation
  samples always come from a cohort the models have not seen: the model
  selected is the one that best predicts **a new cohort**. Choose it
  when the model will be applied to an external cohort, or inside
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  (see the [multi-cohort
  article](https://verapancaldilab.github.io/pipeML/articles/a4_lodo.md)).

|  | `inner_cv = "kfold"` | `inner_cv = "leave_one_cohort_out"` |
|----|----|----|
| Folds | `k_folds` random folds, repeated `n_rep` times | One per cohort |
| Validation samples | From the same cohorts as the training samples | From a cohort not seen in training |
| Selects the model that best predicts | New samples of the same cohorts | A new cohort |
| `batch_var` | Optional (folds stratified by cohort) | Required (at least 2 cohorts) |

``` r

# cohort: the cohort of each training sample, in the order of the rows of X_train
res_loco <- train_models(features_train = X_train,
                         target_var = y_train,
                         task_type = "classification",
                         positive_class = "1",
                         batch_var = cohort,
                         inner_cv = "leave_one_cohort_out")
```

### **Models and hyperparameter grids**

By default all the models are trained. The following arguments of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
change this:

- **methods**: the models to train, by name, in any case
  (e.g. `c("GLMNET", "RF", "PAM")` or `c("glmnet", "rf", "pam")`):
  `BAG`, `RF`, `C50`, `GLMNET`, `KNN`, `CART`, `LASSO`, `RIDGE`,
  `SVM_radial`, `SVM_linear`, `XGboost`, `RANGER`, `PAM`, `SPLSDA`,
  `SDA`, `NAIVE_BAYES` (survival models in the survival article). The
  list of available models, what each one is and how to write its name
  are in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
- **custom_models**: other [caret
  models](https://topepo.github.io/caret/available-models.html) to train
  as well, as a named list.
- **tune_grids**: grids replacing the default grid of some models, as a
  list of data frames named by model. The columns are the
  hyperparameters of the model, named as listed in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (section Details: for example `k` for KNN, `alpha` and `lambda` for
  GLMNET).
- **random_search**: by default (`NULL`), every combination of the
  default grid of each model is evaluated. Its values are set in pipeML
  (e.g. 20 values of `lambda` from 0.001 to 1 for LASSO, `k` = 3, 5, 7,
  9, 11 for KNN) or computed from the training data (e.g. `mtry` of RF);
  the grids have between 1 (BAG) and 60 (GLMNET) combinations, listed in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  Details. With a number, e.g. `random_search = 5`, each model is tuned
  on 5 **new** combinations drawn at random over the range of each
  hyperparameter by caret’s random search.

``` r

res_choice <- train_models(features_train = X_train,
                           target_var = y_train,
                           task_type = "classification",
                           positive_class = "1",
                           k_folds = 5,
                           n_rep = 2,
                           methods = c("GLMNET", "RF", "KNN", "PAM"),
                           custom_models = list(PLS = list(method = "pls", grid = data.frame(ncomp = 1:4))),
                           tune_grids = list(KNN = data.frame(k = c(5, 11, 21))))
names(res_choice$ML_Models)
```

### **Stacked ensemble**

With `stacking = TRUE`, a stacked ensemble of the trained models is
added as `STACK`: it combines the predicted probabilities of the models
with a logistic regression with non-negative weights, trained on their
out-of-fold predictions (never on predictions of samples a model was
trained on).

``` r

res_stack <- train_models(features_train = X_train,
                          target_var = y_train,
                          task_type = "classification",
                          positive_class = "1",
                          methods = c("GLMNET", "RF", "KNN"),
                          stacking = TRUE)
res_stack$ML_Models$STACK$Stack_weights
```

### **Decision threshold**

Sensitivity and specificity depend on the probability from which a
sample is predicted as positive. 0.5 is often a poor choice, for example
with an unbalanced outcome or with probabilities squeezed towards the
middle, and choosing the threshold on the test set makes its sensitivity
and specificity optimistic. With `threshold`,
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
chooses it on the out-of-fold predictions of the selected model:
`"youden"` maximizes sensitivity + specificity, `c(sensitivity = 0.9)`
keeps a sensitivity of at least 0.9 with the highest specificity, and
`c(specificity = 0.9)` the reverse. The threshold is stored in
`$Model$Threshold` and
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
applies it unchanged to the test samples:

``` r

res_thr <- train_models(features_train = X_train,
                        target_var = y_train,
                        task_type = "classification",
                        positive_class = "1",
                        methods = "LASSO",
                        k_folds = 3,
                        n_rep = 1,
                        threshold = "youden")
#> Best ML model found:  LASSO 
#> Returning model trained
res_thr$Model$Threshold
#> [1] 0.1712831
pred_thr <- compute_prediction(res_thr, X_test, target_var = y_test)
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
pred_thr$Threshold_metrics # sensitivity, specificity, PPV, NPV, balanced accuracy, F1 and MCC with 95% bootstrap intervals
#>   Threshold           Metric  Estimate     Lower     Upper
#> 1 0.1712831      Sensitivity 1.0000000 1.0000000 1.0000000
#> 2 0.1712831      Specificity 0.9637681 0.9275362 0.9927536
#> 3 0.1712831              PPV 0.9295775 0.8684211 0.9850746
#> 4 0.1712831              NPV 1.0000000 1.0000000 1.0000000
#> 5 0.1712831 BalancedAccuracy 0.9818841 0.9637681 0.9963768
#> 6 0.1712831               F1 0.9635036 0.9295775 0.9924812
#> 7 0.1712831              MCC 0.9465184 0.8974921 0.9889067
pred_thr$Confusion
#>   Threshold TP FN  TN FP
#> 1 0.1712831 66  0 133  5
```

### **Calibrated probabilities**

The AUROC only measures how well a model ranks the samples. The
predicted probabilities themselves can be off: some models are
overconfident. With `calibrate = TRUE`,
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
corrects them by Platt scaling: a logistic curve,
`1 / (1 + exp(-(a + b * log(p / (1 - p)))))`, is fitted on the
out-of-fold predictions `p` of the selected model and the observed
outcome, so that a predicted 0.7 means that about 70% of such samples
are positive.
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html) then return
calibrated probabilities.

``` r

res_cal <- train_models(features_train = X_train,
                        target_var = y_train,
                        task_type = "classification",
                        positive_class = "1",
                        methods = "KNN",
                        k_folds = 3,
                        n_rep = 1,
                        calibrate = TRUE)
#> Best ML model found:  KNN 
#> Returning model trained
res_cal$Model$Calibration # a and b: b < 1, the model was overconfident; b > 1, its probabilities were squeezed
#>         a         b 
#> 0.8163748 0.1549949
```

### **Clinical covariates and missing values**

Clinical variables such as age, sex or tumour stage can be added to the
omics features with `covariates`: the names of columns of
`features_train`. Covariates are always kept as predictors: feature
selection never removes them, and a fold construction function does not
receive them. A categorical covariate (character or factor) becomes one
0/1 column per level except the first, the reference level: the first
level of a factor, otherwise the first in alphabetical order. LASSO,
RIDGE and GLMNET do not penalize the covariates: their coefficients are
not shrunk towards 0, and all the 0/1 columns of a categorical covariate
are kept together, so the model is adjusted for them while the omics
features are selected.

By default, missing values stop the training. With `impute = "median"`,
they are filled with the median of the training samples of each fold, so
the validation samples never contribute to the values used to fill them;
the test samples are filled with the medians of all training samples.

``` r

X_train$stage <- factor(clinical_train$stage, levels = c("I", "II", "III"))
X_train$age <- clinical_train$age
res_clin <- train_models(features_train = X_train,
                         target_var = y_train,
                         task_type = "classification",
                         positive_class = "1",
                         covariates = c("stage", "age"),
                         impute = "median")
predict(res_clin, X_test) # X_test needs the same stage and age columns
```

### **Scaling and feature selection inside the folds**

By default (`scaling = "none"`, `feature_selection = "none"`) the models
receive the features as given. Any of these options learns its steps
inside each fold, so the models are then trained on the folds one after
the other, and SHAP values are computed on the scaled features. With
`scaling = "pooled"`, each feature is centred and scaled with the mean
and SD of the training samples of each fold, and the same values are
applied to its validation samples (and, for the final model, to the test
samples). `"within_cohort"` (needs `batch_var`) scales each cohort of
`batch_var` with its own mean and SD. `"combat"` (needs `batch_var`)
removes the batch effects between the cohorts with ComBat, learned on
the training samples of each fold; a cohort not seen in training is
corrected from its own features. Don’t correct batch effects (or scale)
on all the samples before
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md):
the validation and test samples would then shape the correction. With
`feature_selection`, the features are selected on the training samples
of each fold: `"auc"` keeps the 20 features with the largest univariate
effect, `"lasso"` those with a non-zero LASSO coefficient, `"boruta"`
those confirmed by Boruta. Selecting features on all the samples before
the cross-validation would let the validation samples choose them, and
give an optimistic performance.

``` r

res_sel <- train_models(features_train = X_train,
                        target_var = y_train,
                        task_type = "classification",
                        positive_class = "1",
                        scaling = "pooled",
                        feature_selection = "auc")
res_sel$Custom_output$Selected_features # selected on all training samples, for the final model
```

## **SHAP values**

[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
explains which features drive the predictions of the selected model. It
only needs the trained model:

``` r

set.seed(123) # the background samples and the sampling of SHAP values are random
shap <- compute_shap_values(model_trained = res)
#> Computing SHAP values of the final model on 479 training samples and 9 features...
#> Warning: SHAP values did not converge for 358 samples.
#> SHAP analysis finished!
head(shap)
#>    Cl.thickness   Cell.size  Cell.shape Marg.adhesion Epith.c.size Bare.nuclei
#> 4    0.05997338  0.13028472  0.13465140  -0.021964894  0.002820662  0.03790184
#> 5   -0.02566950 -0.04471003 -0.05132622  -0.006831522 -0.023802436 -0.07167269
#> 6    0.06710822  0.09845823  0.10372613   0.065005804  0.052239818  0.13189368
#> 7   -0.09135859 -0.04834390 -0.05597103  -0.032599623 -0.025902384  0.11828126
#> 8   -0.05429148 -0.04104557 -0.03572050  -0.027656199 -0.023159061 -0.06589160
#> 10  -0.02553631 -0.03070903 -0.04940585  -0.027945069 -0.023906833 -0.06795067
#>     Bl.cromatin Normal.nucleoli      Mitoses
#> 4   0.002046305      0.08951027 -0.008417748
#> 5  -0.019332816     -0.02740322 -0.011728011
#> 6   0.096905359      0.04627499 -0.001963409
#> 7  -0.016318906     -0.02977417 -0.012174091
#> 8  -0.019101341     -0.02621100 -0.011191260
#> 10 -0.033829749     -0.02678297 -0.011251380
```

See the **Interpreting models with SHAP values** tutorial for how to
read and plot them.
