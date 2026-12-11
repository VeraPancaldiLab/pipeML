# Classification models available in pipeML

Internal table of the classification models: for each model (named as in
`ML_Models` and in the plots), the caret method, the key of its
hyperparameter grid in
[`get_tune_grid()`](https://verapancaldilab.github.io/pipeML/reference/get_tune_grid.md)
and whether caret may train it in parallel. The first 11 models are the
ones pipeML has always trained, in the same order; the others were added
on 2026-12-07.

## Usage

``` r
ml_model_registry()
```

## Value

A named list with one element per model: `method` (caret method), `grid`
(key passed to
[`get_tune_grid()`](https://verapancaldilab.github.io/pipeML/reference/get_tune_grid.md))
and `allow_parallel` (`FALSE` for models with their own internal
threads).
