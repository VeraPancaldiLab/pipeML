# Differentially expressed genes computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
(classification): the genes differentially expressed between the two
classes in the training samples of each fold (limma, edgeR or DESeq2),
or the gene sets enriched in them (over-representation analysis or
GSEA), scored in every sample. Chosen with the outcome of all the
samples before the cross-validation, these features would make the
cross-validated performance optimistic.

## Usage

``` r
prepare_deg_folds(
  method = "limma",
  n_genes = 50,
  enrichment = "none",
  gene_sets = NULL,
  n_sets = 10,
  tunable = list()
)
```

## Arguments

- method:

  Character. `"limma"` (default), `"voom"` (limma-voom with TMM factors;
  limma and edgeR packages), `"edgeR"` or `"DESeq2"` (packages of the
  same names).

- n_genes:

  Integer. Number of DE genes (smallest p-values) used as features or
  for ORA. Default 50.

- enrichment:

  Character. `"none"` (default), `"ORA"` or `"GSEA"` (fgsea package).

- gene_sets:

  Gene sets, required with `enrichment`: a named list of gene sets (your
  own; gene names as in the features), or the name of a collection of
  human gene sets with HGNC symbols: `"KEGG"`, `"REACTOME"` or
  `"Hallmark"` (MSigDB, from the msigdbr package; KEGG is MSigDB's KEGG
  legacy collection) or `"PROGENy"` (the 500 top genes of each PROGENy
  pathway,
  [`decoupleR::get_progeny()`](https://saezlab.github.io/decoupleR/reference/get_progeny.html);
  their weights are not used, only which genes belong to each pathway).
  Sets with fewer than 5 of the tested genes are ignored.

- n_sets:

  Integer. Number of gene sets kept. Default 10.

- tunable:

  Named list of candidate values of `n_genes`, `n_sets`, `method` or
  `enrichment`, tuned with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features`, `de` (the DE table
of all the training samples), `genes` or `sets` (the genes of each set
and their signs).

## Details

The features are gene expression, samples x genes. `method = "limma"`
takes expression on a log scale (e.g. log2(TPM + 1)); `"voom"`,
`"edgeR"` and `"DESeq2"` take raw counts (samples x genes, all the
genes: the library size of each sample is the sum of its counts). With
counts, the features are the log-CPM of each sample,
`log2((count + 0.5) / (library size + 1) * 1e6)`, computed from that
sample only.

With `enrichment = "none"`, the features are the expression of the
`n_genes` genes with the smallest p-values. With `"ORA"`, the `n_sets`
gene sets with the smallest hypergeometric p-values among these genes;
with `"GSEA"`, the `n_sets` gene sets with the smallest
[`fgsea::fgsea()`](https://rdrr.io/pkg/fgsea/man/fgsea.html) p-values on
the ranking of all the genes by the DE statistic. A gene set is scored
in a sample as the mean, over its DE genes (ORA) or its leading-edge
genes (GSEA), of the gene's expression standardized with the means and
SDs of the training samples, multiplied by the sign of its fold change
(higher score = more like the positive class).

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_deg_folds(enrichment = "ORA", gene_sets = hallmarks))
compute_prediction(res, expression_test, target_var = response_test)
} # }
```
