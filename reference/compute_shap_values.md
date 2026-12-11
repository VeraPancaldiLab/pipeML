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
#> 5  -0.021201410 -0.03667577 -2.141363e-03  1.495376e-03  0.0001416111
#> 13  0.003454356 -0.01331742  3.253687e-04  1.992244e-05 -0.0000778273
#> 14 -0.084675736 -0.04408348 -3.920104e-05  4.783014e-04 -0.0001040774
#> 20  0.008805314 -0.04139313 -4.324527e-04 -7.938516e-04  0.0004034681
#> 23 -0.034811630 -0.03468698 -3.922820e-04 -3.533120e-04  0.0002040467
#> 27 -0.037686551 -0.02491391 -1.782177e-03  3.758668e-04  0.0004713126
#>    Bare.nuclei Bl.cromatin Normal.nucleoli      Mitoses
#> 5  -0.24368490 -0.02371439    -0.016740984 -0.005952278
#> 13 -0.09795164 -0.00101067     0.008032304 -0.007667281
#> 14 -0.14924451 -0.02833175    -0.017866007 -0.006310596
#> 20 -0.24581745 -0.02600050    -0.016334189 -0.003572725
#> 23 -0.23900710 -0.03383946    -0.015271040 -0.004647838
#> 27 -0.24096626 -0.03471007    -0.014608863 -0.004325429

# Global importance: mean absolute SHAP value of each feature
sort(colMeans(abs(shap)), decreasing = TRUE)
#>     Bare.nuclei    Cl.thickness     Bl.cromatin       Cell.size Normal.nucleoli 
#>    0.2741948083    0.0499174055    0.0453041445    0.0419611305    0.0186525021 
#>         Mitoses   Marg.adhesion      Cell.shape    Epith.c.size 
#>    0.0068281125    0.0010388870    0.0009364146    0.0009158768 
```
