# Train the models again on shuffled training labels

Internal helper of `train_models(shuffle_labels = TRUE)` and
[`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md):
trains the models again with the same arguments (all models, tuning and
model selection), after shuffling the outcome of the training samples,
`n_shuffles` times. The labels are shuffled among all the training
samples, or within each cohort when `batch_var` was given (the number of
positives, or of events, of each cohort stays the same). Survival times
and events are shuffled together. When every model predicts the same
value for all the samples (no model can be selected), the pipeline
predicts a constant: the shuffle gets an AUROC (C-index) of 0.5 and
`Selected_model = "none"`. A shuffle whose training fails for another
reason is kept with `NA` values, with a warning.

## Usage

``` r
shuffle_training(res, features_train, n_shuffles = 100)
```

## Arguments

- res:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  with its arguments in `attr(res, "arguments")`.

- features_train:

  The training features given to
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- n_shuffles:

  Integer. Number of shuffles.

## Value

A list with `Summary` and `Null_distribution` (see
[`shuffle_summary()`](https://verapancaldilab.github.io/pipeML/reference/shuffle_summary.md)),
and `Models`: the model selected in each shuffle (`"constant"` or `NULL`
when none), kept so that
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
can predict the test samples with it.
