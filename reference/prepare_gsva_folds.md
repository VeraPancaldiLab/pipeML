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
every other sample is scored against the training samples only. On the
training samples the scores are those of
[`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html) (default
arguments, Gaussian kernel; ssGSEA `alpha = 0.25`, normalized); GSVA
scores differ by less than 0.002, because the GSVA package reads the
normal distribution from a table.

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

  Named list of gene sets (gene names as in the features).

- method:

  `"gsva"` (default), `"ssgsea"`, `"zscore"` or `"plage"`.

- min_size, max_size:

  Smallest and largest number of genes of a set. Defaults 5 and 500.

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
`max_size` of the remaining genes. The GSVA package is not needed.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_gsva_folds(hallmarks, method = "gsva"))
} # }
```
