# One of the trained models, ready for prediction

Internal helper of
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the model `name` of `res$ML_Models`, with what
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
adds to the selected model: the function building the features of new
samples (with the custom output of this model), with `calibrate = TRUE`
its calibration curve, and its decision threshold, chosen by the rule
given to `train_models(threshold = )`.

## Usage

``` r
model_of(res, name)
```

## Arguments

- res:

  Output of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

- name:

  Name of a model of `res$ML_Models`.

## Value

The model (a caret `train` object for classification).
