# Cell-cell communication (RaCInG kernel) computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the direct communication features of RaCInG's kernel method
(`Dir_<cell type>_<cell type>`). RaCInG estimates the expression profile
of each cell type by non-negative least squares of the bulk expression
on the cell fractions across the samples of the cohort, keeps the
ligand-receptor pairs whose ligand and receptor reach `expr_threshold`
in these profiles, and drops the features that are zero in a fraction
`zero_threshold` of the samples. These steps use the other samples, so
they are learned on the training samples of each fold; the features of
each sample are then computed from its own cell fractions and
ligand-receptor expression
([`RaCInG::prepare_input_files()`](https://rdrr.io/pkg/RaCInG/man/prepare_input_files.html)
with the training profiles,
[`RaCInG::compute_racing_kernel()`](https://rdrr.io/pkg/RaCInG/man/compute_racing_kernel.html)).
Requires the RaCInG package
(`pak::pkg_install("VeraPancaldiLab/RaCInG_package")`) and its
dependencies.

## Usage

``` r
prepare_racing_folds(
  deconv,
  cc_network = NULL,
  expr_threshold = 10,
  zero_threshold = 1,
  tunable = list()
)
```

## Arguments

- deconv:

  Matrix or data frame of cell fractions of the samples (one
  composition, e.g. quanTIseq), samples x cell types, with the sample
  names as row names: it must include the new samples given to
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).
  Or a function of the TPM (samples x genes) returning them, computed
  sample by sample (e.g. quanTIseq).

- cc_network:

  Data frame, ligand-receptor network with columns `source_genesymbol`,
  `target_genesymbol`; `NULL`: RaCInG's default (OmniPath curated,
  cached).

- expr_threshold:

  Number. Minimum expression (TPM) of a ligand and a receptor in the
  cell type profiles. Default 10.

- zero_threshold:

  Number between 0 and 1. A feature is dropped if it is zero in this
  fraction of the training samples or more. Default 1 (features zero in
  all the training samples).

- tunable:

  Named list of candidate values of `expr_threshold` or
  `zero_threshold`, tuned with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features` and `profile`
(expression profile of each cell type in the training samples).

## Details

The features are gene expression in linear TPM, samples x genes (HGNC
symbols).

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(tpm, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_racing_folds(deconv = quantiseq_fractions))
compute_prediction(res, tpm_test, target_var = response_test) # quantiseq_fractions includes the test samples
} # }
```
