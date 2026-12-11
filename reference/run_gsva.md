# GSVA scores with GSVA::gsva()

Internal helper of
[`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md):
[`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html) (Gaussian
kernel, other arguments by default) on the samples given, which are also
its reference.

## Usage

``` r
run_gsva(x, sets)
```

## Arguments

- x:

  Matrix (samples x genes).

- sets:

  Named list of gene names.

## Value

Matrix (samples x sets).
