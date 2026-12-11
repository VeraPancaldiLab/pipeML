# Model names in their pipeML spelling

Internal helper of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md):
names given in any case (`"lasso"`, `"Lasso"`) are replaced by the name
of the model (`"LASSO"`). Unknown names are kept, so that the error that
follows lists the available models.

## Usage

``` r
canonical_model_names(x, available)
```

## Arguments

- x:

  Character vector of names, or `NULL`.

- available:

  Names of the available models.

## Value

`x` with the names of `available`.
