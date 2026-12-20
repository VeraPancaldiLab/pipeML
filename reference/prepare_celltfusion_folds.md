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
prepare_celltfusion_folds(raw_counts, tunable = list(), ...)
```

## Arguments

- raw_counts:

  Matrix or data frame of raw counts (genes x samples) of the training
  samples, with the sample names (row names of the features) as column
  names. Used to compute the transcription factor and pathway activities
  in each fold.

- tunable:

  Named list of candidate values of arguments of `CellTFusion()`, tuned
  with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

- ...:

  Other arguments of `CellTFusion()` (e.g. `normalized`,
  `TF.collection`, `min_module_size`, `corr`). `deconv`, `batch`, `dt`,
  `tfs` and `pathways` are not allowed (computed within each fold or
  given by pipeML). The latent factors are not computed
  (`compute_factors = FALSE`) unless given, and nothing is saved
  (`return = FALSE`).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model (`res$Custom_output`) has
`features` (cell group scores of the training samples) and `celltfusion`
(the `CellTFusion()` result on all the training samples).

## Details

The features given to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
are the deconvolution of the samples (samples x cell types); the
features of new samples in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
are computed from their deconvolution only. With `batch_var`, it is
given as `batch` to `CellTFusion()`, and the validation samples of each
cohort are scored on their own means and SDs (unreliable with fewer than
about 10 samples per cohort and fold: prefer
`inner_cv = "leave_one_cohort_out"`).

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(deconv, target_var = response, task_type = "classification", positive_class = "PD",
                    custom_features = prepare_celltfusion_folds(raw_counts = raw_counts))
compute_prediction(res, deconv_test, target_var = response_test)
} # }
```
