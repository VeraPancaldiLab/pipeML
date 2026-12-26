# Differentially active transcription factors computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
(classification), computed as `compute.TFs.activity.DEG()` and
`compute.TFs.activity()` of the BioinfoTools package. On the training
samples of each fold:

1.  the differential expression statistic of every gene between the two
    classes (`method`; the t statistic for limma and voom) is the
    signature;

2.  the signature is scored as one sample with decoupleR
    ([`decoupleR::decouple()`](https://saezlab.github.io/decoupleR/reference/decouple.html),
    `statistic`) on the TF-target network: the activity of each TF in
    the comparison;

3.  a null distribution is made by shuffling which gene gets which
    signature value `n_perm` times and scoring each shuffled signature;
    the p-value of a TF is two-sided, the fraction of null scores at
    least as large in absolute value as the observed one;

4.  the `n_tfs` TFs with the smallest p-values (ties: largest absolute
    score) are kept.

The features of a sample (training or new) are the activities of these
TFs in that sample, computed by decoupleR with the same statistic from
the sample's own expression (log expression, or log-CPM for counts).
Requires the decoupleR package (and limma, edgeR or DESeq2 for
`method`).

## Usage

``` r
prepare_differential_TFs_folds(
  network = "CollecTRI",
  method = "limma",
  statistic = "consensus",
  n_tfs = 20,
  n_perm = 1000,
  min_size = 5,
  tunable = list()
)
```

## Arguments

- network:

  TF-target network: `"CollecTRI"` (default,
  `decoupleR::get_collectri(split_complexes = FALSE)`) or a data frame
  with columns `source` (TF), `target` (gene) and `mor` (mode of
  regulation).

- method:

  Character. Differential expression method: `"limma"` (default; log
  expression, e.g. log2(TPM + 1)), `"voom"` (limma-voom with TMM
  factors, as `run_deg_analysis()` of BioinfoTools), `"edgeR"` or
  `"DESeq2"` (these three take raw counts; see
  [`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md)).

- statistic:

  Character. decoupleR statistic: `"consensus"` (default), `"ulm"`,
  `"mlm"`, `"wmean"`, `"wsum"`, `"viper"`, `"aucell"`, `"udt"`, `"mdt"`,
  `"ora"` or `"fgsea"`.

- n_tfs:

  Integer. Number of TFs kept (smallest p-values). Default 20.

- n_perm:

  Integer. Number of permutations of the null distribution. Default
  1000.

- min_size:

  Integer. Minimum number of targets of a TF among the genes. Default 5.

- tunable:

  Named list of candidate values of `method`, `statistic`, `n_tfs`,
  `n_perm` or `min_size`, tuned with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features`, `tf_deg` (score and
p-value of every TF on all the training samples) and `tfs` (the TFs
kept).

## Details

The default statistic, `"consensus"` (decoupleR's mlm, ulm and
normalized wsum), takes about 90 s for 1000 permutations with 5000 genes
and CollecTRI in each fold; `"ulm"` about 15 s. The normalized wsum of
`"consensus"` uses random permutations: the activities of a sample
change slightly between calls unless
[`set.seed()`](https://rdrr.io/r/base/Random.html) is called before.
`"gsva"` is not offered: it scores a sample against the other samples.

The features are gene expression, samples x genes: log scale for
`method = "limma"`, raw counts otherwise.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_differential_TFs_folds())
compute_prediction(res, expression_test, target_var = response_test)
} # }
```
