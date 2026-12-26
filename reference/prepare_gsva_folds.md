# Gene set scores (GSVA, ssGSEA, z-score, PLAGE) computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
one score per gene set and sample, with the methods of the GSVA package.
These scores use the other samples of the matrix (GSVA: each gene's
kernel density; ssGSEA: normalization by the range of the scores;
z-score and PLAGE: each gene's mean and SD, and PLAGE's singular
vectors), so computed on all the samples at once they use the validation
samples. Here they are learned on the training samples of each fold, and
every other sample is scored against the training samples only:

- `"gsva"`: [`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html)
  (Gaussian kernel) on the training samples gives their scores; each
  other sample is scored by
  [`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html) on the
  training samples plus that sample alone, so its score does not depend
  on the other new samples (one GSVA run per new sample). Requires the
  GSVA package.

- `"ssgsea"`, `"zscore"`, `"plage"`: computed here, with the training
  range of the ssGSEA scores, the training mean and SD of each gene, and
  PLAGE's singular vectors of the training samples. On the training
  samples the scores are those of
  [`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html) (ssGSEA
  `alpha = 0.25`, normalized).

## Usage

``` r
prepare_gsva_folds(
  gene_sets,
  method = "gsva",
  min_size = 5,
  max_size = 500,
  tunable = list()
)
```

## Arguments

- gene_sets:

  A named list of gene sets (your own; gene names as in the features),
  or the name of a collection of human gene sets with HGNC symbols:
  `"KEGG"`, `"REACTOME"` or `"Hallmark"` (MSigDB, from the msigdbr
  package; KEGG is MSigDB's KEGG legacy collection) or `"PROGENy"` (the
  500 top genes of each PROGENy pathway,
  [`decoupleR::get_progeny()`](https://saezlab.github.io/decoupleR/reference/get_progeny.html);
  their weights are not used).

- method:

  Character. `"gsva"` (default), `"ssgsea"`, `"zscore"` or `"plage"`.

- min_size, max_size:

  Integers. Smallest and largest number of genes of a set. Defaults 5
  and 500.

- tunable:

  Named list of candidate values of `method`, `min_size` or `max_size`,
  tuned with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features` and what is needed
to score new samples (`reference`: the training expression for GSVA;
`range` for ssGSEA; `center`, `scale` for z-score and PLAGE; `loadings`
for PLAGE).

## Details

The features are gene expression values on a log scale (e.g. log2(TPM +
1)), samples x genes. Genes constant in the training samples are left
out, as in GSVA; a gene set is scored if it has between `min_size` and
`max_size` of the remaining genes.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_gsva_folds(hallmarks, method = "gsva"))
compute_prediction(res, expression_test, target_var = response_test)
} # }
```
