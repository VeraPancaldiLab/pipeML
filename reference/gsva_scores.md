# GSVA scores against reference samples

Internal helper of
[`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md):
the method of [`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html)
(Gaussian kernel, bandwidth = SD / 4, `tau = 1`, `mx.diff = TRUE`), with
each gene's cumulative distribution estimated on the reference samples.

## Usage

``` r
gsva_scores(x, reference, sets)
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
