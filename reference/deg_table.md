# Differential expression between the two classes

Internal helper of
[`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md).

## Usage

``` r
deg_table(x, y, method)
```

## Arguments

- x:

  Matrix (samples x genes): log expression (limma) or raw counts (edgeR,
  DESeq2).

- y:

  Factor with levels `"no"`, `"yes"`.

- method:

  `"limma"`, `"voom"`, `"edgeR"` or `"DESeq2"`.

## Value

Data frame with `gene`, `logFC`, `stat` (signed statistic), `pvalue`,
sorted by p-value.
