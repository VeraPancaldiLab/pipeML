# Prebuilt fold functions for omics data

``` r

library(pipeML)
```

## **Prebuilt fold functions**

Many omics methods learn from all the samples of the cohort (components,
modules, reference distributions) or from the outcome (differentially
expressed genes, enriched pathways, differentially active transcription
factors). Their output is a *global dataset feature*: computed before
the data are split, it lets the validation and test samples shape the
features the model is trained on (see the [custom folds
article](https://verapancaldilab.github.io/pipeML/articles/a5_custom_folds.md)).

`pipeML` provides fold functions for these methods. Each one learns the
method on the training samples of each fold, builds the features of the
held-out samples with what was learned, and does the same for the final
model and for new samples in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html). Give its result
to `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(or
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)),
with the input of the method as features (e.g. the gene expression for
PCA, not the principal components). Give
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html) the test samples
in the same format: `pipeML` builds their features with what was learned
on the training samples.

``` r

res <- train_models(features_train = expression_train,       # samples x genes
                    target_var = response_train,
                    task_type = "classification",
                    positive_class = "R",
                    custom_features = prepare_pca_folds(n_components = 5))
pred <- compute_prediction(res, expression_test, target_var = response_test)   # samples x genes, as expression_train
```

The arguments of each function are the parameters of its method (column
“Parameters” below). Each one is either fixed or tunable:

- **fixed**: give it as a normal argument, with one value, used in every
  fold: `prepare_pca_folds(n_components = 5)`. An argument you don’t
  give keeps its default value, also fixed.
- **tunable**: give candidate values in the argument `tunable`, a named
  list: `prepare_pca_folds(tunable = list(n_components = c(3, 5, 10)))`.
  Every value is tried in the cross-validation together with the
  hyperparameters of the models, and the best one is used for the final
  model.

A parameter cannot be both: name it either as an argument or in
`tunable`. Only parameters with a single value can be tuned (not gene
sets, networks or other objects): the function stops with the list of
tunable ones otherwise. Fixed and tunable parameters can be mixed
(`prepare_deg_folds(method = "limma", tunable = list(n_genes = c(20, 50)))`).
Each tunable value multiplies the running time. The selected values are
in `res$Custom_output$Parameters`, and what was learned on all the
training samples (rotation, modules, selected genes…) in
`res$Custom_output`.

| Category | Function | Learned on the training samples | Parameters (fixed or tunable) | Input |
|----|----|----|----|----|
| Dimensionality reduction | [`prepare_pca_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_pca_folds.md) | Centring and scaling values, component loadings | `n_components`, `scale` | any |
|  | [`prepare_nmf_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_nmf_folds.md) | Basis matrix | `rank`, `method`, `nrun` | non-negative |
|  | [`prepare_mofa_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_mofa_folds.md) | Factor weights, feature centring, residual variances | `n_factors`, `scale_views` | any (several views) |
| Co-expression networks | [`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md) | Most variable genes, soft-thresholding power, modules, eigengene loadings | `power`, `n_genes`, `min_module_size`, `merge_cut_height`, `deep_split`, `network_type` | log expression |
|  | [`prepare_wtcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wtcna_folds.md) | TF modules, eigengene loadings | `min_module_size`, `corr_mod`, `corr_type`, `soft_power`, `network_type`, `clustering_method` | TF activities |
| Gene set scoring | [`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md) | Reference samples, score range, gene means/SDs and singular vectors | `method` (`"gsva"`, `"ssgsea"`, `"zscore"`, `"plage"`), `min_size`, `max_size` | log expression |
| Enrichment methods | [`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md) | Differential genes or enriched gene sets, gene means/SDs | `method`, `n_genes`, `enrichment` (`"none"`, `"ORA"`, `"GSEA"`), `n_sets` | log expression or counts |
| Differentially active TFs | [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md) | Signature and significant TFs | `method`, `statistic`, `n_tfs`, `n_perm`, `min_size` | log expression or counts |
| Mechanistic modeling | [`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md) | Seed upstream and downstream nodes, pruned network | `method`, `statistic`, `n_tfs`, `n_nodes`, `n_steps`, `n_perm`, `min_size` | log expression or counts |
| TME features | [`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md) | PCA components and gene means | `scores`, `num_rounds` | TPM |
|  | [`prepare_racing_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_racing_folds.md) | Cell-type expression profiles, expressed ligand-receptor pairs | `expr_threshold`, `zero_threshold` | TPM |
|  | [`prepare_multideconv_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_multideconv_folds.md) | Cell type subgroups across deconvolution methods and signatures | `corr`, `corr_type`, `zero_thr`, `cv_thr` | deconvolution |
|  | [`prepare_celltfusion_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_celltfusion_folds.md) | TF modules, cell type groups | `min_module_size`, `corr_mod`, `soft_power`, `clustering_method`, `corr`, `corr_type`, `pval`, `min_cluster_size` | deconvolution |

The enrichment, differential TF and MOON functions use the outcome and
are for classification; the others work for survival too. Give them an
input computed sample by sample (e.g. log2(TPM + 1), not a VST or a
ComBat of the whole cohort); scaling and batch correction are learned
inside the folds with `scaling` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).
If no function fits your analysis, write one with
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)
(see the [custom folds
article](https://verapancaldilab.github.io/pipeML/articles/a5_custom_folds.md)).

### Example data

The examples use the Gide et al. (2019) melanoma cohort bundled with
`pipeML`: expression of 5000 genes on a log2 scale, and the response to
anti-PD-1 therapy (`R`/`NR`). The examples that need packages or data
that take long to install are not run.

``` r

coldata <- pipeML::coldata_example
expression <- as.data.frame(t(pipeML::counts_example[, rownames(coldata)]))  # samples x genes
response <- coldata$Response

set.seed(123)
train_idx <- caret::createDataPartition(response, p = 0.7, list = FALSE)[, 1]
expression_train <- expression[train_idx, ]
expression_test <- expression[-train_idx, ]
response_train <- response[train_idx]
response_test <- response[-train_idx]
```

The examples train two models with few folds
(`methods = c("RIDGE", "RF")`, `k_folds = 3`, `n_rep = 1`), so that they
run quickly.

## **Dimensionality reduction**

**PCA**
([`prepare_pca_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_pca_folds.md))
finds orthogonal linear combinations of features that capture the
largest variance. The components are computed on the training samples,
with features centred, and optionally scaled, with training values;
other samples are projected onto the training loadings.

``` r

set.seed(1)
res_pca <- train_models(features_train = expression_train, target_var = response_train,
                        task_type = "classification", positive_class = "R",
                        methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                        custom_features = prepare_pca_folds(tunable = list(n_components = c(3, 5, 10))))
res_pca$Custom_output$Parameters   # selected number of components
#>   n_components
#> 1           10
```

**NMF**
([`prepare_nmf_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_nmf_folds.md))
approximates a non-negative matrix as the product of a non-negative
basis (features x factors) and non-negative coefficients: parts-based
programs, such as groups of co-expressed genes or co-occurring cell
types. The basis is learned on the training samples; the factor scores
of every sample are its non-negative least-squares coefficients on that
basis.

``` r

res_nmf <- train_models(features_train = expression_train, target_var = response_train,
                        task_type = "classification", positive_class = "R",
                        methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                        custom_features = prepare_nmf_folds(nrun = 5, tunable = list(rank = c(3, 5, 8))))
res_nmf$Custom_output$basis   # genes x factors of the final model
```

**MOFA**
([`prepare_mofa_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_mofa_folds.md))
is a Bayesian factor model that finds latent factors shared across, or
specific to, several omics layers (views) measured on the same samples.
The factor weights are learned on the training samples; the factors of
any sample are their posterior mean given these weights and the training
residual variances.

``` r

features <- cbind(rna_train, methylation_train)   # samples x (genes + CpGs)
res_mofa <- train_models(features_train = features, target_var = response_train,
                         task_type = "classification", positive_class = "R",
                         methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                         custom_features = prepare_mofa_folds(views = list(rna = colnames(rna_train),
                                                                           methylation = colnames(methylation_train)),
                                                              tunable = list(n_factors = c(5, 10))))
```

## **Co-expression networks**

**WGCNA**
([`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md))
builds a weighted gene co-expression network: pairwise correlations are
raised to a soft-thresholding power, genes are clustered into modules by
topological overlap, and each module is summarized by its eigengene, the
first principal component of its genes. Other samples are projected onto
the training loadings after standardization with the training means and
SDs.

``` r

res_wgcna <- train_models(features_train = expression_train, target_var = response_train,
                          task_type = "classification", positive_class = "R",
                          methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                          custom_features = prepare_wgcna_folds(n_genes = 2000,
                                                         tunable = list(power = c(6, 12), min_module_size = c(20, 50))))
res_wgcna$Custom_output$Parameters
lengths(res_wgcna$Custom_output$modules)   # genes in each module of the final model
```

**WTCNA**
([`prepare_wtcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wtcna_folds.md))
applies the same approach to transcription factor (TF) activities,
giving modules of co-active TFs.

``` r

res_wtcna <- train_models(features_train = tf_activities_train, target_var = response_train,
                          task_type = "classification", positive_class = "R",
                          methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                          custom_features = prepare_wtcna_folds(tunable = list(min_module_size = c(5, 10))))   # samples x TFs
```

## **Gene set scoring**

[`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md)
summarizes the expression of each gene set (a named list, or MSigDB
`"Hallmark"`, `"KEGG"`, `"REACTOME"`, or `"PROGENy"` pathway-responsive
genes) into one score per sample, with the training samples as the
reference:

- **GSVA** estimates each gene’s distribution across samples with a
  kernel density and scores each set by a random walk over the sample’s
  ranks; each new sample is scored by running GSVA on the training
  samples plus that sample alone;
- **ssGSEA** scores each sample with a weighted random walk over its own
  gene ranking, normalized by the range of the training scores;
- **z-score** averages the standardized expression of the set’s genes
  (training means and SDs);
- **PLAGE** takes the first singular vector of the standardized
  expression of the set’s genes.

``` r

gene_sets <- list(
  IFNG = c("STAT1", "IRF1", "CXCL9", "CXCL10", "IDO1", "GBP1", "HLA-DRA"),
  CYTOTOXIC = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "NKG7"),
  CAF = c("COL1A1", "COL1A2", "COL3A1", "ACTA2", "FAP", "PDGFRB")
)
set.seed(1)
res_gsva <- train_models(features_train = expression_train, target_var = response_train,
                         task_type = "classification", positive_class = "R",
                         methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                         custom_features = prepare_gsva_folds(gene_sets, tunable = list(method = c("zscore", "plage"))))
res_gsva$Custom_output$Parameters
#>   method
#> 1 zscore
head(res_gsva$Custom_output$features)
#>                           IFNG  CYTOTOXIC         CAF
#> Sample_11_PD1_PRE    -1.410338 -0.9570495  3.09740552
#> Sample_12_ipiPD1_PRE -1.379510 -0.0417354 -2.38179437
#> Sample_13_ipiPD1_PRE  3.894556  5.5206443 -2.58470333
#> Sample_14_PD1_PRE    -2.049221 -2.4685861  0.01181871
#> Sample_14_ipiPD1_PRE -2.332845 -2.2686960 -0.04188862
#> Sample_15_PD1_PRE    -1.029861 -1.4386800  0.82522774
```

## **Enrichment methods**

[`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md)
tests the genes for differential expression between the two classes with
limma, edgeR or DESeq2, on the training samples only. The features are
the expression of the top-ranked genes, or scores of the top-ranked gene
sets found by over-representation analysis (ORA) or gene set enrichment
analysis (GSEA). A gene set is scored in each sample as the mean of its
differentially expressed genes, standardized with the training means and
SDs and multiplied by the sign of their fold change.

``` r

set.seed(1)
res_deg <- train_models(features_train = expression_train, target_var = response_train,
                        task_type = "classification", positive_class = "R",
                        methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                        custom_features = prepare_deg_folds(method = "limma", tunable = list(n_genes = c(20, 50))))
res_deg$Custom_output$Parameters
#>   n_genes
#> 1      50
head(res_deg$Custom_output$genes)   # genes selected on all the training samples
#> [1] "UBD"    "CXCL9"  "CD274"  "CXCL10" "CXCL13" "CD8B"
```

Gene sets instead of genes:

``` r

res_ora <- train_models(features_train = expression_train, target_var = response_train,
                        task_type = "classification", positive_class = "R",
                        methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                        custom_features = prepare_deg_folds(method = "limma", n_genes = 200, enrichment = "ORA",
                                                     gene_sets = "Hallmark", tunable = list(n_sets = c(5, 10))))
names(res_ora$Custom_output$sets)   # gene sets selected on all the training samples
```

## **Differentially active transcription factors**

The activity of a TF is inferred from the expression of its known
targets rather than from its own expression, with `decoupleR` and a
prior-knowledge TF-target network (CollecTRI by default). In each fold,
[`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md)
runs a differential expression analysis on the training samples, scores
its signature against the network and assesses each TF by permutation;
the activities of the significant TFs are the features.

``` r

res_tfs <- train_models(features_train = expression_train, target_var = response_train,
                        task_type = "classification", positive_class = "R",
                        methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                        custom_features = prepare_differential_TFs_folds(statistic = "ulm", tunable = list(n_tfs = c(10, 20))))
head(res_tfs$Custom_output$tf_deg)   # score and p-value of every TF on all the training samples
```

## **Mechanistic modeling**

COSMOS and MOON
([`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md))
propagate activities upstream through a signed, directed prior-knowledge
network, starting from the differentially active TFs as seed nodes: at
each step, every node is scored from the scores of its direct targets,
weighted by the sign of each interaction. The network and the seed nodes
are learned on the training samples; every sample is then scored on the
training network from its own TF activities.

``` r

res_moon <- train_models(features_train = expression_train, target_var = response_train,
                         task_type = "classification", positive_class = "R",
                         methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                         custom_features = prepare_moon_folds(network = cosmos_network, tf_network = "CollecTRI",
                                                      statistic = "ulm", tunable = list(n_nodes = c(10, 20))))
res_moon$Custom_output$anchors   # TF seed nodes and their scores
```

## **Tumor microenvironment features**

**easier**
([`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md))
computes hallmarks of the anti-tumor immune response from bulk
transcriptomes. Three scores are global dataset features, learned on the
training samples: the chemokine signature (first principal component),
the Davoli immune signature (ranks across samples) and the immune
resistance program (genes centred on the cohort mean). The others are
per-sample features: compute them with easier and give them in
`independent_features`.

``` r

own <- c("CYT", "IFNy", "TLS")                     # tpm_train: samples x genes, TPM
own_scores <- easier::compute_scores_immune_response(t(tpm_train), own)
res_easier <- train_models(features_train = cbind(tpm_train, own_scores), target_var = response_train,
                           task_type = "classification", positive_class = "R",
                           methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                           custom_features = prepare_easier_folds(), independent_features = own)
test <- cbind(tpm_test, easier::compute_scores_immune_response(t(tpm_test), own))  # same columns
pred_easier <- compute_prediction(res_easier, test, target_var = response_test)
```

**RaCInG**
([`prepare_racing_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_racing_folds.md))
reconstructs patient-specific cell-cell communication networks from cell
type fractions and ligand-receptor expression, summarized as direct
communication scores between pairs of cell types. The expression profile
of each cell type and the expressed ligand-receptor pairs are learned on
the training samples; each sample’s network is built from its own
fractions and expression.

``` r

res_racing <- train_models(features_train = tpm_train, target_var = response_train,
                           task_type = "classification", positive_class = "R",
                           methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                           custom_features = prepare_racing_folds(deconv = quantiseq_fractions, # training and test samples
                                                         tunable = list(expr_threshold = c(5, 10))))
```

**multideconv**
([`prepare_multideconv_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_multideconv_folds.md))
runs several deconvolution methods with several signatures and groups
the strongly correlated estimates of the same cell type into cell
subgroups. The subgroups are defined on the training samples and
replicated on other samples.

``` r

res_deconv <- train_models(features_train = deconvolution_train, target_var = response_train,
                           task_type = "classification", positive_class = "R",
                           methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                           custom_features = prepare_multideconv_folds(tunable = list(corr = c(0.6, 0.7, 0.8))))
```

**CellTFusion**
([`prepare_celltfusion_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_celltfusion_folds.md))
couples cell type deconvolution with TF activity, grouping cell types
into cell groups that share correlated activity patterns. The cell
groups are learned on the training samples and projected for other
samples from their abundance scores.

``` r

res_ctf <- train_models(features_train = deconvolution_train, target_var = response_train,
                        task_type = "classification", positive_class = "R",
                        methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
                        custom_features = prepare_celltfusion_folds(raw_counts = counts_train,
                                                     tunable = list(corr = c(0.7, 0.8))))
pred_ctf <- compute_prediction(res_ctf, deconvolution_test, target_var = response_test)  # no counts needed
```

TF activities computed from each sample alone and not scaled
(e.g. `CellTFusion::compute.TFs.activity(scale = FALSE)`) can be given
in `tfs`, so they are not recomputed in every fold.
