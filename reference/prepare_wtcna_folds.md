# TF co-activity modules (WTCNA) computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the TF modules of
[`CellTFusion::compute.WTCNA()`](https://verapancaldilab.github.io/CellTFusion/reference/compute.WTCNA.html)
(weighted TF co-activity network analysis), learned on the training
samples of each fold, and their eigengenes (first principal component of
the TF activities of each module, standardized with the means and SDs of
the training samples), computed the same way for the training and the
other samples. Requires the CellTFusion package.

## Usage

``` r
prepare_wtcna_folds(
  min_module_size = 5,
  corr_mod = 0.9,
  corr_type = "spearman",
  soft_power = NULL,
  network_type = "signed",
  clustering_method = "ward.D2",
  tunable = list()
)
```

## Arguments

- min_module_size, corr_mod, corr_type, soft_power, network_type,
  clustering_method:

  Arguments of
  [`CellTFusion::compute.WTCNA()`](https://verapancaldilab.github.io/CellTFusion/reference/compute.WTCNA.html):
  `corr_type`, `network_type` and `clustering_method` character, the
  others numbers (`soft_power` may be `NULL`). Defaults 5, 0.9,
  `"spearman"`, `NULL` (chosen on the training samples), `"signed"` and
  `"ward.D2"`.

- tunable:

  Named list of candidate values of these arguments, tuned with the
  models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features`, `modules` (TFs of
each module), `eigengenes` and `network` (the `compute.WTCNA()` result).

## Details

The features are TF activities (samples x TFs), computed sample by
sample (e.g. with decoupleR and CollecTRI), which does not need to be
done inside the folds. With `batch_var`, it is given as `batch` to
`compute.WTCNA()` (consensus modules across the cohorts).

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(tf_activities, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_wtcna_folds())
compute_prediction(res, tf_activities_test, target_var = response_test)
} # }
```
