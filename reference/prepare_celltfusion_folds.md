# CellTFusion cell groups computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the cell groups of
[`CellTFusion::CellTFusion()`](https://verapancaldilab.github.io/CellTFusion/reference/CellTFusion.html)
(cell types grouped by deconvolution and transcription factor activity),
learned on the training samples of each fold, and the cell group scores
of the other samples computed with
[`CellTFusion::compute.test.set()`](https://verapancaldilab.github.io/CellTFusion/reference/compute.test.set.html).
Requires the CellTFusion package
(`pak::pkg_install("VeraPancaldiLab/CellTFusion")`).

## Usage

``` r
prepare_celltfusion_folds(
  raw_counts,
  tfs = NULL,
  pathways = NULL,
  normalized = TRUE,
  TF.collection = "CollecTRI",
  method = "ulm",
  min_targets_size = 5,
  universe = NULL,
  cancer_type = NULL,
  min_module_size = 5,
  corr_mod = 0.9,
  soft_power = NULL,
  consensus_quantile = 0,
  clustering_method = "ward.D2",
  corr = 0.7,
  corr_type = "spearman",
  cells_extra = NULL,
  pval = 0.05,
  padj = FALSE,
  min_cluster_size = 3,
  tunable = list()
)
```

## Arguments

- raw_counts:

  Matrix or data frame of raw counts (genes x samples) of the training
  samples, with the sample names (row names of the features) as column
  names. Used to compute the transcription factor and pathway activities
  in each fold.

- tfs:

  (Optional) TF activity matrix, samples x TFs, not scaled: `TFs_matrix`
  of `CellTFusion()` run without `batch`, or
  `CellTFusion::compute.TFs.activity(scale = FALSE)`. Given, it is not
  computed in every fold; with `batch_var`, each fold z-scores it within
  its training cohorts, as `CellTFusion()` does. It must be computed
  from each sample alone (not z-scored on the dataset, not ARACNE
  without a `mor` column), otherwise the validation samples leak into
  the features.

- pathways:

  (Optional) Pathway activity matrix, samples x pathways
  (`Pathways_scores` of `CellTFusion()`). Only returned in the custom
  output: it changes no feature.

- normalized, TF.collection, method, min_targets_size, universe,
  cancer_type:

  Arguments of `CellTFusion()` for the expression and the TF activities
  (ignored for the TF activities when `tfs` is given): see
  [`?CellTFusion::CellTFusion`](https://verapancaldilab.github.io/CellTFusion/reference/CellTFusion.html).
  Same defaults.

- min_module_size, corr_mod, soft_power, consensus_quantile,
  clustering_method:

  Arguments of `CellTFusion()` for the TF network. Same defaults.

- corr, corr_type, cells_extra, pval, padj, min_cluster_size:

  Arguments of `CellTFusion()` for the cell groups. Same defaults.

- tunable:

  Named list of candidate values of the arguments of the TF network and
  of the cell groups (not `cells_extra`), tuned with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)),
  e.g. `list(corr = c(0.6, 0.7))`.

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model (`res$Custom_output`) has
`features` (cell group scores of the training samples) and `celltfusion`
(the `CellTFusion()` result on all the training samples).

## Details

The features are the deconvolution of the samples (samples x cell-type
features, e.g. the output of
[`multideconv::compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.html)).
`raw_counts` is only needed for training: the test samples of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
need only their deconvolution. With `batch_var`, it is given as `batch`
to `CellTFusion()`, and the validation samples of each cohort are scored
on their own means and SDs (unreliable with fewer than about 10 samples
per cohort and fold: prefer `inner_cv = "leave_one_cohort_out"`).

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(deconv, target_var = response, task_type = "classification", positive_class = "PD",
                    custom_features = prepare_celltfusion_folds(raw_counts = raw_counts))
compute_prediction(res, deconv_test, target_var = response_test)
} # }
```
