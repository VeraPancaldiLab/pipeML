# Summary of the predictions of several models on the same test samples

Internal helper of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
and
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md),
so both give the same columns: one row per model with its
cross-validation performance (`CV_`), its test performance with 95%
intervals (`Test_`), the permutation p-value of the test AUROC
(survival: C-index) adjusted for the number of models (max-T), the
metrics at the decision threshold (classification) or of the risk groups
(survival), and a description of the model.

## Usage

``` r
prediction_summary(preds, res, models, selected, observed, n_perm)
```

## Arguments

- preds:

  Named list of outputs of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
  one per model.

- res:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- models:

  Names of the models of `preds`.

- selected:

  Name of the selected model.

- observed:

  Logical vector (positive class) or
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) object
  of the test samples.

- n_perm:

  Number of permutations.

## Value

A data frame.
