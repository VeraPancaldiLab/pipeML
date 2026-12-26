# Upstream regulators (COSMOS/MOON) computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
(classification). On the training samples of each fold:

1.  the differentially active TFs between the two classes are found as
    in
    [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md):
    differential expression (`method`), the signature scored with
    decoupleR (`statistic`) and permutation p-values; the `n_tfs` TFs
    with the smallest p-values that are in the network are the anchors,
    with their scores;

2.  the prior knowledge network is pruned to the genes measured and to
    the nodes upstream of the anchors within `n_steps` steps, and
    compressed (cosmosR's `meta_network_cleanup()`,
    `keep_observable_neighbours()`, `compress_same_children()`), as
    CellTBool's MOON analysis;

3.  [`cosmosR::moon()`](https://rdrr.io/pkg/cosmosR/man/moon.html) is
    run with the scores of the anchors, and the `n_nodes` upstream nodes
    with the largest absolute MOON scores are kept.

The features of a sample (training or new) are its MOON scores of the
anchors and of these nodes: the activities of the anchors in this sample
(decoupleR, `statistic`, on its genes standardized with the means and
SDs of the training samples, so relative to the training samples) given
to `moon()` on the network learned on the training samples. Requires the
cosmosR and decoupleR packages (and limma, edgeR or DESeq2 for
`method`).

## Usage

``` r
prepare_moon_folds(
  network = "CollecTRI",
  tf_network = network,
  method = "limma",
  statistic = "consensus",
  n_tfs = 20,
  n_nodes = 20,
  n_steps = 7,
  n_perm = 1000,
  min_size = 5,
  tunable = list()
)
```

## Arguments

- network:

  Prior knowledge network: `"CollecTRI"` (default) or a data frame with
  `source`, `target` and `mor` (or `interaction`), e.g. a multilayer
  network of COSMOS.

- tf_network:

  Regulons used for the TF activities: `"CollecTRI"` or a data frame
  with columns `source`, `target`, `mor`. Default: `network`.

- method, statistic, n_perm, min_size:

  Differential expression method, decoupleR statistic, number of
  permutations and minimum number of targets: see
  [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md).
  `"limma"` takes log expression (e.g. log2(TPM + 1)); `"voom"`,
  `"edgeR"` and `"DESeq2"` take raw counts (the activities of the
  samples are then computed on their log-CPM).

- n_tfs:

  Integer. Number of TF anchors. Default 20.

- n_nodes:

  Integer. Number of upstream nodes kept. Default 20.

- n_steps:

  Integer. Number of steps upstream of the anchors (`n_layers` of
  `moon()`). Default 7, as CellTBool.

- tunable:

  Named list of candidate values of `method`, `statistic`, `n_tfs`,
  `n_nodes`, `n_steps`, `n_perm` or `min_size`, tuned with the models
  (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features`, `tf_deg` (score and
p-value of every TF), `anchors` (their scores), `moon` (MOON scores of
the contrast on all the training samples) and the compressed network.

## Details

One `moon()` run per sample, in each fold and for new samples; with
`statistic = "consensus"`, the permutations take about 90 s per fold for
1000 permutations and 5000 genes (`"ulm"`: about 15 s).

The features are gene expression, samples x genes: log scale for
`method = "limma"`, raw counts otherwise.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_moon_folds())
compute_prediction(res, expression_test, target_var = response_test)
} # }
```
