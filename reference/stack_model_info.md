# caret model definition of the stacked ensemble

Internal: a caret custom model whose fit receives the base models and
the meta-learner already trained (passed through `caret::train(...)`),
and whose predictions are the meta-learner applied to the predicted
probabilities of the base models.

## Usage

``` r
stack_model_info()
```

## Value

A caret model definition (list).
