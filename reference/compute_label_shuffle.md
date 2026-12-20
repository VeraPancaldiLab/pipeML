# Train the models again on shuffled training labels, after training

Does what `train_models(shuffle_labels = TRUE)` does, for a model
already trained without it: trains the models again `n_shuffles` times
with the same arguments (all models, tuning and selection), after
shuffling the outcome of the training samples (within each cohort when
`batch_var` was given; survival times and events together). The result
is added to `res` as `$Label_shuffle`, as if it had been trained with
`shuffle_labels = TRUE`, so
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and
[`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
use it. Each shuffle takes the time of one
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
call.

## Usage

``` r
compute_label_shuffle(res, features_train, n_shuffles = 100)
```

## Arguments

- res:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- features_train:

  Data frame or matrix. The same training features (samples in rows,
  features in columns) given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- n_shuffles:

  Integer. Number of shuffles. Default 100. The smallest possible
  p-value is `1 / (n_shuffles + 1)`.

## Value

`res` with `$Label_shuffle` (see
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)).

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
res <- train_models(features_train = X, target_var = y, task_type = "classification",
                    positive_class = "1", methods = "LASSO", k_folds = 3, n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained
res <- compute_label_shuffle(res, X, n_shuffles = 5)
#> Shuffle 1 of 5
#> Shuffle 2 of 5
#> Shuffle 3 of 5
#> Shuffle 4 of 5
#> Shuffle 5 of 5
res$Label_shuffle$Summary
#>     Metric Observed Null_mean    Null_SD Null_lower Null_median Null_upper
#> 1 CV_AUROC 0.995317 0.5139306 0.01255475  0.5001743   0.5168561   0.527349
#>      Pvalue
#> 1 0.1666667
```
