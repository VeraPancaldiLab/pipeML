# TF activity from an ARACNe network inferred inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the activity of the transcription factors in a regulatory network
inferred by ARACNe-AP (Lachmann et al. 2016) on the training samples of
each fold. The network (mutual information, data processing inequality,
`bootstraps` bootstraps consolidated) and the mode of regulation of each
edge (sign of the Spearman correlation between the TF and its target in
the training samples) are learned on the training samples; the activity
of every sample is then computed alone with decoupleR (`statistic`).
Inferred on all the samples, the network would use the validation
samples. Requires the decoupleR package, java and the ARACNe-AP jar
(<https://github.com/califano-lab/ARACNe-AP>).

## Usage

``` r
prepare_aracne_folds(
  aracne_jar,
  tfs,
  p_value = 1e-08,
  bootstraps = 100,
  statistic = "ulm",
  min_size = 5,
  threads = 1,
  java_memory = "5G",
  tunable = list()
)
```

## Arguments

- aracne_jar:

  Path to `aracne.jar`.

- tfs:

  Names of the candidate regulators (e.g. TFs of CollecTRI).

- p_value:

  P-value threshold of the mutual information. Default 1e-8.

- bootstraps:

  Number of bootstraps. Default 100.

- statistic:

  decoupleR method scoring each sample (`"ulm"`, `"mlm"`, `"wmean"`,
  `"wsum"`, `"viper"`, ...; one that scores a sample alone). Default
  `"ulm"`.

- min_size:

  Minimum number of targets of a TF. Default 5.

- threads:

  Number of threads of ARACNe-AP. Default 1.

- java_memory:

  Memory of java (`-Xmx`). Default `"5G"`.

- tunable:

  Named list of candidate values of `p_value`, `bootstraps`, `statistic`
  or `min_size`, tuned with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features` and `network`
(`source`, `target`, `mor`, `MI`, inferred on all the training samples).

## Details

The features are gene expression values on a log scale (e.g. log2(TPM +
1)), samples x genes. ARACNe-AP is run on all the genes given: restrict
them beforehand (e.g. the most variable genes) to limit its run time.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_aracne_folds("ARACNe-AP/dist/aracne.jar",
                                                           tfs = unique(decoupleR::get_collectri()$source)))
} # }
```
