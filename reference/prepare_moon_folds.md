# Upstream regulators (COSMOS/MOON) computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
(classification). On the training samples of each fold:

1.  the TF activity of each sample is computed with decoupleR's
    `run_ulm()` on its genes standardized with the means and SDs of the
    training samples (a sample at a time);

2.  the `n_tfs` TFs whose activity differs most between the two classes
    (largest absolute Welch t statistic) are the anchors;

3.  the prior knowledge network is pruned to the genes measured and to
    the nodes upstream of the anchors within `n_steps` steps, and
    compressed (cosmosR's `meta_network_cleanup()`,
    `keep_observable_neighbours()`, `compress_same_children()`);

4.  [`cosmosR::moon()`](https://rdrr.io/pkg/cosmosR/man/moon.html) is
    run with the t statistics of the anchors, and the `n_nodes` upstream
    nodes with the largest absolute MOON scores are kept.

The features of a sample (training or new) are the MOON scores of the
anchors and of these nodes when MOON is run on this sample's TF
activities, in the network learned on the training samples. Requires the
cosmosR and decoupleR packages.

## Usage

``` r
prepare_moon_folds(
  network,
  tf_network = network,
  n_tfs = 20,
  n_nodes = 20,
  n_steps = 7,
  tunable = list()
)
```

## Arguments

- network:

  Prior knowledge network: data frame with `source`, `target` and `mor`
  (or `interaction`), e.g.
  [`decoupleR::get_collectri()`](https://saezlab.github.io/decoupleR/reference/get_collectri.html),
  or a multilayer network of COSMOS.

- tf_network:

  Regulons used for the TF activities (`source`, `target`, `mor`).
  Default: `network`.

- n_tfs:

  Number of TF anchors. Default 20.

- n_nodes:

  Number of upstream nodes kept. Default 20.

- n_steps:

  Number of steps upstream of the anchors (`n_layers` of `moon()`).
  Default 7, as CellTBool.

- tunable:

  Named list of candidate values of `n_tfs`, `n_nodes` or `n_steps`,
  tuned with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features`, `anchors` (t
statistics), `moon` (MOON scores of the contrast on all the training
samples) and the compressed network.

## Details

The features are gene expression values on a log scale (e.g. log2(TPM +
1)), samples x genes.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_moon_folds(network = decoupleR::get_collectri()))
} # }
```
