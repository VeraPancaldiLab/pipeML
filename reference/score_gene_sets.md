# Score gene sets in each sample

Internal helper of
[`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md):
mean of the standardized expression of the genes of each set, multiplied
by the sign of their fold change.

## Usage

``` r
score_gene_sets(fitted, expr)
```

## Arguments

- fitted:

  List with `sets` (named sign vectors), `center`, `scale`.

- expr:

  Matrix (samples x genes).

## Value

Matrix (samples x sets).
