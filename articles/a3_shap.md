# Interpreting models with SHAP values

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

## **What are SHAP values?**

SHAP (SHapley Additive exPlanations) values quantify how much each
feature pushed a prediction away from the average prediction. They come
from cooperative game theory: each feature is a “player”, and its SHAP
value is its fair share of the prediction. For one sample:

    prediction(sample) = average prediction + SHAP(feature_1) + SHAP(feature_2) + ... + SHAP(feature_p)

A positive SHAP value means the feature pushed the prediction above
average, a negative value below. SHAP values are in the units of the
model output:

- **Classification**: probability of the positive class. A SHAP value of
  0.05 means the feature raised the predicted probability by 5%.
- **Survival**: risk score, where a higher score means the event is
  expected sooner (shorter survival). Positive values push towards a
  higher risk. The scale of the risk score depends on the model (log of
  the relative hazard for the Cox models, minus the predicted survival
  time for the tree models; see the [survival
  article](https://verapancaldilab.github.io/pipeML/articles/a2_survival.html#what-the-risk-score-means)).

`pipeML` estimates SHAP values with the `kernelshap` package (Kernel
SHAP): for each sample, it measures how much including each feature
changes the prediction, averaged over subsets of the other features. An
“absent” feature takes the values of the background samples (the
training samples, at most 200 of them drawn at random). For each sample,
the average prediction plus its SHAP values gives exactly its
prediction.

## **Which model is explained?**

[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
explains the **final model**: the model selected by cross-validation and
trained on all training samples with the tuned hyperparameters, i.e. the
model used by
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

**Interpretation.** The final model explains the samples it was trained
on, so SHAP values describe how the model uses each feature on its
training data. The cross-validation performance and the tuned
hyperparameters are not affected, as they come from the folds.

## **Computing SHAP values**

We train a classification model on `data_example_classification` (see
the **Classification** tutorial):

``` r

data <- pipeML::data_example_classification
X <- data %>% dplyr::select(-target)
y <- data$target

set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)

res <- train_models(features_train = X[train_idx, ],
                    target_var = y[train_idx],
                    task_type = "classification",
                    positive_class = "1",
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
#> Best ML model found:  GLMNET 
#> Returning model trained
```

``` r

set.seed(123)
shap <- compute_shap_values(model_trained = res)
#> Computing SHAP values of the final model on 479 training samples and 9 features...
#> Warning: SHAP values did not converge for 39 samples.
#> SHAP analysis finished!
```

The result has one row per training sample and one column per feature of
the final model:

``` r

head(shap)
#>    Cl.thickness   Cell.size  Cell.shape Marg.adhesion  Epith.c.size Bare.nuclei
#> 4    0.03826216  0.11372890  0.10838423   -0.01569479 -0.0002264213  0.02337814
#> 5   -0.01542905 -0.04524362 -0.04836801   -0.00230807 -0.0131413438 -0.06998796
#> 6    0.05841093  0.11389740  0.11011833    0.03979463  0.0336036054  0.15102290
#> 7   -0.06812958 -0.04810846 -0.05244205   -0.01710391 -0.0156280234  0.14521398
#> 8   -0.04226539 -0.04430784 -0.03269465   -0.01567929 -0.0133645883 -0.06777164
#> 10  -0.01580512 -0.02955655 -0.04793488   -0.01630546 -0.0133639784 -0.06871189
#>     Bl.cromatin Normal.nucleoli       Mitoses
#> 4  -0.004287207      0.05783650 -6.230896e-04
#> 5  -0.011817000     -0.02006641 -2.969126e-04
#> 6   0.082061158      0.03997277  1.339689e-03
#> 7  -0.010728524     -0.02262193 -4.256775e-04
#> 8  -0.012514409     -0.01966585  2.378601e-04
#> 10 -0.025316399     -0.02003745 -1.855107e-05
```

With more than 8 features, SHAP values are Monte Carlo estimates, and
with more than 200 training samples the background samples are drawn at
random: call [`set.seed()`](https://rdrr.io/r/base/Random.html) before
[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
to get the same values again.

The average prediction of the model on the training samples is stored in
the attribute `baseline`. For each sample, the baseline plus the sum of
its SHAP values equals its predicted probability:

``` r

baseline <- attr(shap, "baseline")
baseline
#> [1] 0.3438931

X_model <- res$Model$trainingData[, colnames(shap)]
head(cbind(prediction = predict(res$Model, X_model, type = "prob")[, "yes"],
           baseline_plus_shap = baseline + rowSums(shap)))
#>    prediction baseline_plus_shap
#> 4  0.66465150         0.66465150
#> 5  0.11723471         0.11723471
#> 6  0.97411448         0.97411448
#> 7  0.25391891         0.25391891
#> 8  0.09586729         0.09586729
#> 10 0.10684279         0.10684279
```

## **Feature importance across samples**

The global importance of a feature is its mean absolute SHAP value
across samples:

``` r

sort(colMeans(abs(shap)), decreasing = TRUE)
#>     Bare.nuclei       Cell.size      Cell.shape    Cl.thickness     Bl.cromatin 
#>    0.0885725949    0.0531432602    0.0526029774    0.0420101512    0.0347730603 
#> Normal.nucleoli   Marg.adhesion    Epith.c.size         Mitoses 
#>    0.0281697136    0.0206438944    0.0183742541    0.0004156724
```

[`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md)
shows the most important features (`top_n`), with one point per sample:
its SHAP value, coloured by its value of the feature. It shows both the
importance of each feature and the direction of its effect (whether high
values increase or decrease the prediction):

``` r

plot_shap_summary(shap, top_n = 10)
```

![](a3_shap_files/figure-html/unnamed-chunk-7-1.png)

## **Permutation importance**

[`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
shuffles the values of one feature at a time and measures how much the
AUROC (C-index for survival) of the final model drops. It works with any
model and only needs predictions, so it is much faster than SHAP values.
Without `test_data`, the training samples of the final model are used.
If the model builds its features with `custom_features`, give the raw
test data: the features are built as in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).
Each feature is shuffled `n_rep` times (default 10): the importance is
the mean drop over the shuffles, with its SD; more shuffles give a more
stable estimate, at a proportional cost. Call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before it to get the
same values again.

``` r

imp <- compute_permutation_importance(res,
                                      test_data = X[-train_idx, ],
                                      target_var = y[-train_idx],
                                      n_rep = 10)
head(imp)
#>           Feature   Importance           SD
#> 1     Bare.nuclei 0.0107927097 0.0036344644
#> 2    Cl.thickness 0.0038866930 0.0019993289
#> 3     Bl.cromatin 0.0012187088 0.0008190893
#> 4 Normal.nucleoli 0.0007136583 0.0007904630
#> 5      Cell.shape 0.0006477822 0.0012995591
#> 6   Marg.adhesion 0.0002854633 0.0005433273
attr(imp, "baseline") # AUROC without shuffling
#> [1] 0.9944005
```

## **Partial dependence**

[`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md)
shows how the prediction of the final model changes with a feature, on
average over the training samples: the feature is set to the same value
for all samples and their predictions are averaged, for values spanning
its range (`grid_size` quantiles of its training values, 20 by default).

``` r

plot_partial_dependence(res, features = c("Cl.thickness", "Bare.nuclei"))
```

![](a3_shap_files/figure-html/unnamed-chunk-9-1.png)

## **Survival models**

For survival models, the call is the same. SHAP values and the baseline
are in risk-score units, and the feature values for `shapviz` are in
`res_survival$Model$trainingData`, without its `time` and `event`
columns (see the **Survival analysis** tutorial for `res_survival`; not
run here):

``` r

shap_survival <- compute_shap_values(model_trained = res_survival)

X_survival <- res_survival$Model$trainingData[rownames(shap_survival), colnames(shap_survival)]
sv_survival <- shapviz::shapviz(as.matrix(shap_survival), X = X_survival,
                                baseline = attr(shap_survival, "baseline"))
shapviz::sv_importance(sv_survival, kind = "beeswarm") +
  ggplot2::ggtitle("SHAP values across samples (survival, risk score)")
```

![Figure 6. SHAP values of a survival model. Positive values push the
prediction towards a higher risk.](figures/SHAP_survival_beeswarm.png)

Figure 6. SHAP values of a survival model. Positive values push the
prediction towards a higher risk.

The plot is read as for classification, in terms of risk: samples on the
right have a feature value that raises their predicted risk. Here, for
example, a high ECOG score (`ph.ecog`, a worse performance status) and a
low Karnofsky score rated by the patient (`pat.karno`) push the
prediction towards a higher risk.
