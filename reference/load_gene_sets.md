# Gene sets given by the user or by the name of a collection

Internal helper of
[`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md).

## Usage

``` r
load_gene_sets(gene_sets)
```

## Arguments

- gene_sets:

  A named list of gene sets, or `"KEGG"`, `"REACTOME"`, `"Hallmark"` or
  `"PROGENy"` (human, HGNC symbols).

## Value

Named list of gene sets.
