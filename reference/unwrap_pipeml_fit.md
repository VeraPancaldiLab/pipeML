# Model and task type of a pipeML fit

Internal helper of the functions that take a trained model: a
`pipeml_fit` gives its selected model (`$Model`) and its task type; a
model of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
is returned with its task type (a caret `train` object: classification;
a list with `$finalModel`: survival).

## Usage

``` r
unwrap_pipeml_fit(model)
```

## Arguments

- model:

  A `pipeml_fit`, or one of its models (e.g. `res$Model`).

## Value

A list with `model` and `task_type`.
