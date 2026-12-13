# Performance of the whole pipeline with shuffled training labels

Trains the models again with the same arguments as
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(all models, tuning and model selection), after shuffling the outcome of
the training samples, and records the cross-validation AUROC (survival:
C-index) of the selected model and, with `test_data`, its test AUROC.
Shuffled labels carry no information, so these values show the
performance reached by chance by the whole pipeline: with many features
and few samples, the best of many models tuned on many hyperparameters
can reach a high cross-validation AUROC on noise.

## Usage

``` r
compute_label_shuffle(
  res,
  features_train,
  test_data = NULL,
  target_var = NULL,
  time_var = NULL,
  event_var = NULL
)
```

## Arguments

- res:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).
  Its arguments are stored with it and used again (baselines excepted).

- features_train:

  The training features given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- test_data:

  Optional test features, as in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

- target_var, time_var, event_var:

  Outcome of the test samples, as in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (only with `test_data`).

## Value

A list with:

- `Summary`:

  One row per metric (`CV_AUROC`, `Test_AUROC`; survival `CV_CINDEX`,
  `Test_CINDEX`): the `Observed` value of `res`, the mean, SD, 2.5th,
  50th and 97.5th percentiles of the values with shuffled labels
  (`Null_mean`, `Null_SD`, `Null_lower`, `Null_median`, `Null_upper`)
  and `Pvalue`, the share of shuffles at least as good as the observed
  value, `(1 + #shuffles >= observed) / (100 + 1)`.

- `Null_distribution`:

  One row per shuffle: `Shuffle`, the model selected (`Selected_model`)
  and its values.

When every model predicts the same value for all the samples (no model
can be selected), the pipeline predicts a constant: the shuffle gets an
AUROC of 0.5 and `Selected_model = "none"`. A shuffle whose training
fails for another reason is kept with `NA` values, with a warning. Draw
it with
[`plot_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/plot_label_shuffle.md).

## Details

The labels are shuffled among all the training samples, or within each
cohort when `batch_var` was given to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(the number of positives, or of events, of each cohort stays the same).
Survival times and events are shuffled together. The labels are shuffled
100 times; each shuffle runs the whole training, so this takes 100 times
the time of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).
With 100 shuffles the smallest p-value is 1/101 (about 0.01); a p-value
to report would need 1000 shuffles.

The shuffles come from the random numbers of the session: call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before this function.
The observed values are those of the selected model of `res`; in each
shuffle, the model is selected as
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
does (by its `metric`).

## Examples

``` r
if (FALSE) { # \dontrun{
# 100 trainings: takes a few minutes
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1)
shuffled <- compute_label_shuffle(res, X[train_idx, ], test_data = X[-train_idx, ],
                                  target_var = y[-train_idx])
shuffled$Summary
plot_label_shuffle(shuffled)
} # }
```
