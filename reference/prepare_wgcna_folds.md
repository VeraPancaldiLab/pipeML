# WGCNA co-expression modules computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the eigengenes of the co-expression modules of WGCNA
([`WGCNA::blockwiseModules()`](https://rdrr.io/pkg/WGCNA/man/blockwiseModules.html)),
learned on the training samples of each fold. The genes kept (the
`n_genes` most variable), the modules and the eigengenes (first
principal component of the genes of each module, standardized with the
means and SDs of the training samples) are learned on the training
samples; the other samples are projected on them. Requires the WGCNA
package.

## Usage

``` r
prepare_wgcna_folds(
  power = 6,
  n_genes = 5000,
  min_module_size = 30,
  merge_cut_height = 0.25,
  deep_split = 2,
  network_type = "signed",
  tunable = list()
)
```

## Arguments

- power:

  Number or `NULL`. Soft-thresholding power. `NULL`: the lowest power
  whose scale-free fit R^2 reaches 0.85 on the training samples
  ([`WGCNA::pickSoftThreshold()`](https://rdrr.io/pkg/WGCNA/man/pickSoftThreshold.html)),
  or the best one if none does. Default 6.

- n_genes:

  Integer. Number of most variable genes (in the training samples) used
  to build the network. Default 5000.

- min_module_size, merge_cut_height, deep_split, network_type:

  Arguments of
  [`WGCNA::blockwiseModules()`](https://rdrr.io/pkg/WGCNA/man/blockwiseModules.html)
  (`minModuleSize`, `mergeCutHeight`, `deepSplit`, `networkType`):
  numbers, `network_type` character. Defaults 30, 0.25, 2 and
  `"signed"`.

- tunable:

  Named list of candidate values of these arguments, tuned with the
  models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features`, `modules` (genes of
each module) and `eigengenes` (what is needed to project new samples).

## Details

The features are gene expression values on a log scale (e.g. log2(TPM +
1)), samples in rows.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(log_expression, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_wgcna_folds(n_genes = 5000))
compute_prediction(res, log_expression_test, target_var = response_test)
} # }
```
