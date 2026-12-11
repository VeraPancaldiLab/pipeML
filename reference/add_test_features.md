# Store the function building the test features in a model

Internal helper of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`model_of()`](https://verapancaldilab.github.io/pipeML/reference/model_of.md).

## Usage

``` r
add_test_features(model, test_construction_fun, custom_output)
```

## Arguments

- model:

  A trained model.

- test_construction_fun:

  Function `function(custom_output, test_data)`, or `NULL`.

- custom_output:

  Custom output of the fold construction function for this model.

## Value

`model`, with `$Test_features` if `test_construction_fun` is given.
