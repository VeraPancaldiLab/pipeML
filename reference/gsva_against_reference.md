# GSVA scores of new samples against the training samples

Internal helper of
[`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md):
each sample is scored by
[`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html) on the training
samples plus that sample alone, so its score does not depend on the
other samples scored.

## Usage

``` r
gsva_against_reference(x, reference, sets)
```

## Arguments

- x:

  Matrix (samples x genes) of the samples to score.

- reference:

  Matrix (samples x genes) of the training samples, same genes.

- sets:

  Named list of gene names.

## Value

Matrix (samples x sets).
