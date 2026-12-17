# Compute SHAP Values for Machine Learning Models

This function calculates SHAP (SHapley Additive exPlanations) values to
assess feature importance for the final model selected by
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
i.e. the model trained on all training samples with the tuned
hyperparameters. SHAP values are computed for every training sample, on
the features of the final model, so each feature has the same definition
for all samples (including features built by a custom fold construction
function, which are computed once on all training samples). It supports
both classification and survival tasks.

## Usage

``` r
compute_shap_values(model_trained)
```

## Arguments

- model_trained:

  The output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (e.g. `res`), or one of its trained models (e.g. `res$Model`). The
  task and everything else are taken from it:

  - Classification: the caret `train` object; features of the training
    samples from `$trainingData`; SHAP values explain the predicted
    probability of the positive class (`"yes"`).

  - Survival: the final fitted model in `$finalModel`; features of the
    training samples from `$trainingData` (the `time` and `event`
    columns are not used as features); SHAP values explain the predicted
    risk score (higher = event expected sooner; its scale depends on the
    model, see "Survival risk score" in
    [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)):
    a positive SHAP value raises the predicted risk.

## Value

A data frame of SHAP values, with rows corresponding to training samples
(sample IDs as rownames) and columns to the features of the final model.
Values are in the units of the model output (probability of the positive
class for classification, risk score for survival). The average
prediction of the model on the background samples is stored in the
attribute `"baseline"`: for each sample, the baseline plus the sum of
its SHAP values equals its prediction. The feature values of the samples
are stored in the attribute `"features"` (used by
[`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md)).
If the model predicts the same value for all samples, a warning is
issued and `NULL` is returned.

## Details

SHAP values are estimated with
[`kernelshap::kernelshap()`](https://rdrr.io/pkg/kernelshap/man/kernelshap.html)
(Kernel SHAP), using the training samples both as the samples to explain
and as background data (at most 200 of them, drawn at random with more
training samples, as in `kernelshap`; the computing time grows with the
number of samples times the number of background samples). With up to 8
features they are exact; with more, they are estimated by sampling
feature subsets until their standard error is small (a warning is issued
for the samples where this was not reached). The background samples are
drawn at random from the random numbers of the session: call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before this function
to reproduce the values.

Because the final model was trained on the samples it explains, SHAP
values describe how the model uses each feature on its training data.
With flexible models and small datasets, a model that overfits can
assign importance to features that help fit the training samples but do
not generalize: compare the training performance with the
cross-validation performance before interpreting them.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123) # folds and random models are drawn from the random numbers of the session
train_idx <- caret::createDataPartition(y, p = 0.2, list = FALSE) # few samples, so that SHAP runs in seconds
# One model and few folds, so that the example runs in seconds (by default, 16 models are compared)
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained

shap <- compute_shap_values(res)
#> Computing SHAP values of the final model on 137 training samples and 9 features...
#> Warning: SHAP values did not converge for 2 samples.
#> SHAP analysis finished! 
#> 
head(shap)
#>    Cl.thickness   Cell.size    Cell.shape Marg.adhesion  Epith.c.size
#> 5  -0.023838879 -0.03651148  3.387781e-04 -1.658836e-03 -5.018772e-04
#> 13  0.003250604 -0.01295300 -4.291609e-05  1.383452e-04  4.929172e-08
#> 14 -0.085755721 -0.04481194 -5.792478e-04 -1.507545e-05  2.286764e-04
#> 20  0.008199766 -0.04014569  7.059188e-05 -6.141023e-04  8.525973e-04
#> 23 -0.034396309 -0.03482156  2.040817e-04  6.934204e-04 -1.499154e-03
#> 27 -0.035980284 -0.02530153  1.763208e-04 -1.450983e-03 -1.939667e-03
#>    Bare.nuclei  Bl.cromatin Normal.nucleoli      Mitoses
#> 5   -0.2449725 -0.022840988    -0.014638313 -0.003849963
#> 13  -0.0984178 -0.000623629     0.008180386 -0.007724931
#> 14  -0.1485991 -0.027348573    -0.017646051 -0.005650079
#> 20  -0.2467862 -0.024087660    -0.016466332 -0.006158500
#> 23  -0.2388423 -0.035900845    -0.014622678 -0.003620265
#> 27  -0.2397182 -0.035762649    -0.014151439 -0.004017679

# Global importance: mean absolute SHAP value of each feature
sort(colMeans(abs(shap)), decreasing = TRUE)
#>     Bare.nuclei    Cl.thickness     Bl.cromatin       Cell.size Normal.nucleoli 
#>    0.2739825451    0.0500262409    0.0453717349    0.0420968135    0.0186683795 
#>         Mitoses    Epith.c.size      Cell.shape   Marg.adhesion 
#>    0.0068370095    0.0011222686    0.0009474791    0.0009130937 
```
