# Compare the cross-validation performance of the trained models

Leaderboard of the models trained by
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
with the uncertainty of their cross-validation performance: is the
selected model really better than the others, and is each model better
than chance?

## Usage

``` r
compute_leaderboard(res, metric = NULL)
```

## Arguments

- res:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- metric:

  Character (classification). Metric compared across models: one of
  `"AUROC"`, `"AUPRC"`, `"Brier"` or `"LogLoss"` (see
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).
  `NULL` (default): the metric used to select the model. Survival models
  are compared by their C-index.

## Value

A data frame with one row per model, sorted from best to worst by the
mean of the metric: the mean and SD of the metric across resamples
(`Mean_<metric>`, `SD_<metric>`; survival `Mean_CINDEX`, `SD_CINDEX`),
the p-value of its difference with the selected model
(`Difference_pvalue`; `NA` for the selected model; above 0.05 the data
cannot tell the two models apart; the size of the difference is that of
the `Mean_<metric>` columns), and `Chance_pvalue`, the permutation
p-value of the model against chance (see Details).

## Details

**Difference with the selected model.** For each resample, the metric of
each model minus that of the model selected by
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(`res$Model`, or the one chosen with
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)).
The resamples share most of their training samples, so their values are
correlated and a paired t-test would be too optimistic: the corrected
resampled t-test of Nadeau and Bengio (2003) multiplies the variance of
the mean difference by `1/J + n_test/n_train` instead of `1/J` (`J`
resamples, `n_test` and `n_train` the mean number of validation and
training samples of a resample). A p-value above 0.05 means the data
cannot tell the two models apart.

**Chance level.** AUROC (survival: C-index) of the out-of-fold
predictions of each model (with its selected hyperparameters, mean over
the repeats for each sample), compared with the same predictions after
shuffling the outcomes 1000 times. `Chance_pvalue` is the share of the
shuffles in which the best of all the models reaches the observed value
(max-T), so it accounts for picking the best of the models. It is always
computed on the AUROC (survival: C-index), whatever `metric`. The
predictions are kept fixed, so the permutations do not repeat the
selection of the hyperparameters on the same resamples: some optimism
remains.

## References

Nadeau C, Bengio Y (2003). Inference for the generalization error.
Machine Learning 52, 239-281.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
res <- train_models(features_train = X, target_var = y, task_type = "classification",
                    positive_class = "1", methods = c("LASSO", "CART", "KNN"),
                    k_folds = 3, n_rep = 2)
#> Best ML model found:  LASSO 
#> Returning model trained
compute_leaderboard(res)
#>   Model Mean_AUROC    SD_AUROC Difference_pvalue Chance_pvalue
#> 1 LASSO  0.9956135 0.002285426                NA   0.000999001
#> 2   KNN  0.9925184 0.005379494        0.45825092   0.000999001
#> 3  CART  0.9573672 0.013855606        0.01358427   0.000999001
```
