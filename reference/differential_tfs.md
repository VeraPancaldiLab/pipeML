# Differentially active TFs of the training samples

Internal helper of
[`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md)
and
[`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md),
as `compute.TFs.activity.DEG()` of BioinfoTools: the differential
expression statistic of each gene
([`deg_table()`](https://verapancaldilab.github.io/pipeML/reference/deg_table.md))
scored with decoupleR
([`tf_scores()`](https://verapancaldilab.github.io/pipeML/reference/tf_scores.md));
two-sided p-values from `n_perm` shuffles of the signature among the
genes.

## Usage

``` r
differential_tfs(x, y, network, method, statistic, n_perm, min_size)
```

## Arguments

- x:

  Expression (samples x genes): log scale for `"limma"`, counts
  otherwise.

- y:

  Factor with levels `"no"`, `"yes"`.

- network:

  Data frame with `source`, `target`, `mor`.

- method, statistic, n_perm, min_size:

  See
  [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md).

## Value

Data frame with `TF`, `score` and `p_value`, sorted by p-value, then
absolute score.
