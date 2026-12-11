# Name of the selected model of a pipeML fit

Internal helper: the model selected by
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
taken from the tables it was selected from (as in
[`compute_cv_AUC()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_AUC.md)
and
[`compute_cv_CINDEX()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_CINDEX.md)),
or the model chosen with
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md).

## Usage

``` r
selected_model_name(res)
```

## Arguments

- res:

  A `pipeml_fit` returned by
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).

## Value

Character.
