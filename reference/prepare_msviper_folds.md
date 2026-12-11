# Master regulators (msVIPER) computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
(classification): the transcription factors whose targets are most
differentially expressed between the two classes in the training samples
of each fold
([`viper::msviper()`](https://rdrr.io/pkg/viper/man/msviper.html) on the
t statistics of the genes, null model from `n_perm` permutations of the
training samples), and their activity in every sample
([`viper::viper()`](https://rdrr.io/pkg/viper/man/viper.html), sample by
sample, on the genes standardized with the means and SDs of the training
samples). Requires the viper package.

## Usage

``` r
prepare_msviper_folds(
  network,
  n_tfs = 20,
  n_perm = 1000,
  min_size = 10,
  tunable = list()
)
```

## Arguments

- network:

  Data frame of the regulatory network, with columns `source` (TF),
  `target` (gene) and `mor` (mode of regulation, -1 to 1), e.g.
  [`decoupleR::get_collectri()`](https://saezlab.github.io/decoupleR/reference/get_collectri.html).

- n_tfs:

  Number of TFs kept (smallest msVIPER p-values). Default 20.

- n_perm:

  Number of permutations of the null model. Default 1000.

- min_size:

  Minimum number of targets of a TF among the genes. Default 10.

- tunable:

  Named list of candidate values of `n_tfs`, `n_perm` or `min_size`,
  tuned with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features`, `msviper` (NES and
p-value of every TF on all the training samples) and `regulon` (the
targets of the TFs kept).

## Details

The features are gene expression values on a log scale (e.g. log2(TPM +
1)), samples x genes.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_msviper_folds(network = decoupleR::get_collectri()))
} # }
```
