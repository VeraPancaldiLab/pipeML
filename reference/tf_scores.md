# TF activities with a decoupleR statistic

Internal helper of
[`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md):
[`decoupleR::decouple()`](https://saezlab.github.io/decoupleR/reference/decouple.html)
on each column (sample or signature) alone, as `compute.TFs.activity()`
of BioinfoTools.

## Usage

``` r
tf_scores(mat, network, statistic, min_size)
```

## Arguments

- mat:

  Matrix (genes x samples).

- network:

  Data frame with `source`, `target`, `mor`.

- statistic:

  decoupleR statistic, or `"consensus"`.

- min_size:

  Minimum number of targets of a TF among the genes.

## Value

Matrix (columns of `mat` x TFs).
