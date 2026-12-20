# Interpreting models with SHAP values

``` r

library(pipeML)
library(dplyr)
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
  0.05 means the feature raised the predicted probability of the sample
  by 5 percentage points (e.g. from 0.40 to 0.45).
- **Survival**: risk score, where a higher score means the event is
  expected sooner (shorter survival). Positive values push towards a
  higher risk. The unit depends on the model (see the [survival
  article](https://verapancaldilab.github.io/pipeML/articles/a2_survival.html#what-the-risk-score-means)):
  - Cox models (`cox_ph_survival`, `proportional_hazards_glmnet`,
    stacked model): log of the relative hazard. A SHAP value of 0.7
    multiplies the hazard of the sample by exp(0.7) ≈ 2.
  - Parametric model (`survreg_flexsurv`): minus the linear predictor of
    the model, on the log scale of the survival time.
  - Tree models (`decision_tree_partykit`, `bag_tree_rpart`,
    `rand_forest_aorsf`): minus the predicted survival time, in the unit
    of the follow-up time. A SHAP value of 100 (days) means the feature
    shortens the predicted survival of the sample by 100 days.

  SHAP values of different survival models are therefore not comparable.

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
```

``` r

set.seed(123)
shap <- compute_shap_values(model_trained = res)
#> Warning: SHAP values did not converge for 39 samples.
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

## **SHAP plots**

[`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md)
draws four plots of the SHAP values, chosen with `type`. For more
information about the interpretation of SHAP values, see this well
detailed article by Aidan Cooper: [Explaining Machine Learning Models: A
Non-Technical Guide to Interpreting SHAP
Analyses](https://www.aidancooper.co.uk/a-non-technical-guide-to-interpreting-shap-analyses/)
(2021).

### Waterfall plot: one prediction

``` r

plot_shap_summary(shap, type = "waterfall", sample = 1, top_n = 5)
```

![](a3_shap_files/figure-html/unnamed-chunk-5-1.png)

**Interpretation.** It explains the prediction of one sample (`sample`,
a row name or number). It starts from the average prediction of the
model (dashed line, `attr(shap, "baseline")`) and each bar adds the SHAP
value of one feature, labelled with the sample’s value of the feature:
red bars raise the prediction, blue bars lower it. The last bar ends at
the prediction of the sample (solid line). Features outside the `top_n`
largest are summed in one bar. It explains this sample only, not the
model in general.

### Bar plot: mean absolute SHAP value

``` r

plot_shap_summary(shap, type = "bar", top_n = 10)
```

![](a3_shap_files/figure-html/unnamed-chunk-6-1.png)

Here the length of a bar is the mean absolute SHAP value of the feature
across samples: how much, on average, the feature moves the prediction,
in the units of the model output. Longer bars are more important
features. It says nothing about the direction of the effect.

### Beeswarm plot

``` r

plot_shap_summary(shap, type = "beeswarm", top_n = 10)
```

![](a3_shap_files/figure-html/unnamed-chunk-7-1.png)

In this plot, features are sorted by importance, as in the bar plot.
Each point is a sample: its position is its SHAP value (right: the
feature raises the prediction, left: lowers it), and its colour its
value of the feature (red high, blue low). Here, high values of
`Bare.nuclei` (red points on the right) raise the predicted probability
of the positive class. Points of the same colour spread horizontally
show that the effect of the feature depends on the other features
(interactions).

### Dependence plot

``` r

plot_shap_summary(shap, type = "dependence", feature = "Bare.nuclei")
```

![](a3_shap_files/figure-html/unnamed-chunk-8-1.png)

Again, each point is a sample: the value of the feature (x) against its
SHAP value (y). The shape of the cloud is the shape of the effect
learned by the model (linear, threshold, plateau…); the value where it
crosses 0 separates values that lower and raise the prediction. A
vertical spread at the same feature value comes from interactions with
other features.

Remember,SHAP values describe what the model learned from its training
data, not cause and effect!

## **Permutation importance**

[`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
measures how much the performance of the final model depends on each
feature. The values of one feature are shuffled among the samples (each
sample gets the value of another sample; the other features and the
outcome are unchanged), the same model predicts them again, without
retraining, and the drop in AUROC (C-index for survival) is recorded.
Shuffling keeps the values of the feature but breaks its link with the
outcome, so the more the model relies on it, the larger the drop. Each
feature is shuffled `n_rep` times (default 10): `Importance` is the mean
drop and `SD` its variation between shuffles. With `test_data`
(recommended), it shows which features matter on new samples (with
`custom_features`, the built features are shuffled); without it, the
training samples of the final model are used. Call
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

**Interpretation.** A large drop means the model needs the feature; a
drop near 0 (or negative, by chance) means it does not use it. Shuffling
one of two correlated features leaves the other, so both can look
unimportant: interpret groups of correlated features together. Unlike
SHAP values, which show how the model uses each feature for each sample,
permutation importance shows how much its performance depends on it.

## **Partial dependence**

[`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md)
shows how the prediction of the final model changes with a feature, on
average over the training samples: the feature is set to the same value
for all samples and their predictions are averaged, for values spanning
its range (`grid_size` quantiles of its training values, 20 by default).

``` r

plot_partial_dependence(res, features = c("Cl.thickness", "Bare.nuclei"))
```

![](a3_shap_files/figure-html/unnamed-chunk-10-1.png)

The y axis is the mean prediction of the training samples (probability
of the positive class; risk score for survival) when every sample is
given the value of the x axis for that feature. A rising line means that
higher values of the feature raise the prediction, a flat line that the
model does not use the feature in that range; the vertical distance
between two points is the average change in prediction between those two
values. The ticks at the bottom show the values of the training samples:
where there are few, the curve is less reliable. Unlike the SHAP
dependence plot, it shows the average effect only, not the spread
between samples.

## **Survival models**

For survival models, the calls are the same, and SHAP values are in
risk-score units (see the [survival
article](https://verapancaldilab.github.io/pipeML/articles/a2_survival.md)
for `res_survival`; not run here):

``` r

set.seed(123)
shap_survival <- compute_shap_values(model_trained = res_survival)
plot_shap_summary(shap_survival)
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
