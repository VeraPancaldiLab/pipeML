# Expression of samples on a log scale

Internal helper: the genes of the training samples, as given for
`"limma"` (already on a log scale), as log-CPM of each sample
([`log_cpm()`](https://verapancaldilab.github.io/pipeML/reference/log_cpm.md))
for the methods on counts.

## Usage

``` r
log_expression(x, genes, method)
```

## Arguments

- x:

  Expression (samples x genes).

- genes:

  Genes of the training samples.

- method:

  `"limma"`, `"voom"`, `"edgeR"` or `"DESeq2"`.

## Value

Matrix (samples x genes).
