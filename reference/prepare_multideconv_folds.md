# Deconvolution subgroups computed inside each fold (multideconv)

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the cell type subgroups of
[`multideconv::compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.html)
(deconvolution features from several methods and signatures grouped by
correlation), learned on the training samples of each fold, and the
subgroup scores of the other samples computed with
[`multideconv::replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.html).
Requires the multideconv package
(`pak::pkg_install("VeraPancaldiLab/multideconv")`).

## Usage

``` r
prepare_multideconv_folds(
  cells_extra = NULL,
  corr = 0.7,
  corr_type = "spearman",
  zero_thr = 0.9,
  cv_thr = 0.1,
  tunable = list()
)
```

## Arguments

- cells_extra, corr, corr_type, zero_thr, cv_thr:

  Arguments of
  [`multideconv::compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.html):
  `cells_extra` character vector, `corr_type` character, the others
  numbers.

- tunable:

  Named list of candidate values of these arguments (e.g.
  `list(corr = c(0.6, 0.7, 0.8))`), tuned with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model (`res$Custom_output`) has
`features` (subgroup scores of the training samples) and `subgroups`
(the `compute.deconvolution.analysis()` result on all the training
samples).

## Details

The features given to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
are the deconvolution matrix (samples x deconvolution features, e.g. the
output of
[`multideconv::compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.html)).
With `batch_var`, it is given as `batch` to
`compute.deconvolution.analysis()`.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(deconvolution, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_multideconv_folds(corr = 0.7))
compute_prediction(res, deconvolution_test, target_var = response_test)
} # }
```
