# Plot the comparison with the baseline models

Draws the comparison of the main model with the baselines of
`train_models(baselines = )` and with the models trained on shuffled
labels of `train_models(shuffle_labels = TRUE)`:

- bars of the test AUROC (survival: C-index) of the main model and of
  each baseline, with their 95% bootstrap intervals, and a bracket from
  the main model to each baseline with the difference (main model minus
  baseline) and its significance (paired bootstrap test: `***` p \<
  0.001, `**` p \< 0.01, `*` p \< 0.05, `ns` not significant);

- classification: the ROC curves of the main model and of each baseline
  on the test samples, with 95% pointwise bootstrap bands (the same
  resamples as the bars);

- survival: the Kaplan-Meier curves of the low-risk and high-risk test
  samples of each model (split at the threshold of each model, as in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)),
  with 95% confidence bands;

- with shuffled labels: histograms of the cross-validation (and test)
  AUROC or C-index of the pipeline trained on shuffled labels, with the
  observed value of the model (blue line) and its p-value.

For
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md),
one panel per held-out cohort, and the mean over the cohorts (`Pooled`)
for the bars.

## Usage

``` r
plot_baselines(x)
```

## Arguments

- x:

  Output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  or
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  for models trained with `baselines`, or output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  or
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (cross-validation only) for models trained with
  `shuffle_labels = TRUE`.

## Value

A named list of ggplot objects: `AUROC` (survival: `CINDEX`, the bars)
and `ROC` (survival: `KM`) with baselines, `Shuffle` with shuffled
labels.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1,
                    baselines = list(thickness = "Cl.thickness"))
#> Training the baseline 'thickness'...
#> Best ML model found:  LASSO 
#> Returning model trained
#> Best ML model found:  LASSO 
#> Returning model trained
pred <- compute_prediction(res, X[-train_idx, ], target_var = y[-train_idx])
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
pred$Baseline_comparison
#>       Model Selected_model Metric  Estimate     Lower    Upper Difference
#> 1      Main          LASSO  AUROC 0.9944005 0.9852849 1.000000         NA
#> 2 thickness          LASSO  AUROC 0.9182587 0.8626167 0.959047 0.07614185
#>   Difference_lower Difference_upper Difference_pvalue
#> 1               NA               NA                NA
#> 2       0.03419933        0.1323026       0.001998002
plots <- plot_baselines(pred)
plots$AUROC

plots$ROC
```
