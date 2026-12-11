# Fold functions for omics

``` r

library(pipeML)
```

## **Why omics features need to be built inside the folds**

Most features used to predict a clinical outcome from omics data are not
measured directly: they are computed from gene expression (or another
omics layer) by a bioinformatic method. Many of these methods look at
**all the samples together**:

- **They learn something from the cohort.** Principal components, NMF
  factors, co-expression modules, gene set scores that rank or
  standardize each gene across samples, regulatory networks inferred
  from correlations, cell type expression profiles. If they are computed
  on all the samples before the cross-validation, the validation samples
  help define the features they are later evaluated on.
- **They use the outcome.** Differentially expressed genes, enriched
  pathways or differentially active transcription factors between
  responders and non-responders. If they are chosen on all the samples,
  the validation samples help choose them. This is the most harmful
  leak: even on random data, the cross-validation then reports a good
  performance.

`pipeML` provides ready-made **fold functions** for the first two kinds.
Each one learns its analysis on the training samples of each
cross-validation fold, computes the features of the validation samples
with what was learned, and does the same for the final model (learned on
all the training samples) and for new samples in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html). To write your
own, see the article *Leakage-aware custom cross-validation*.

## **How to use them**

Every ready-made function is used the same way: call it and give its
result to `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(or of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)).
The features given to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
are the **raw input** of the analysis (for example gene expression,
samples in rows); the features are built inside `pipeML`.

``` r

res <- train_models(features_train = expression_train,       # samples x genes
                    target_var = response_train,
                    task_type = "classification",
                    positive_class = "R",
                    custom_features = prepare_pca_folds(n_components = 5))

# the test samples are given raw too: their features are built with what was learned on the training samples
pred <- compute_prediction(res, expression_test, target_var = response_test)
```

### Fixed and tunable parameters

The arguments of a `prepare_*_folds()` function are the parameters of
its analysis (number of components, number of genes, threshold…). There
are two ways to set them:

- **Fixed**: give the value as an argument, as with any R function
  (`prepare_pca_folds(n_components = 5)`). The same value is used in
  every fold and for the final model.
- **Tunable**: give several candidate values in `tunable`, a named list
  (`prepare_pca_folds(tunable = list(n_components = c(3, 5, 10)))`).
  Every combination of the candidate values is evaluated in the
  cross-validation, together with the hyperparameters of the models, and
  the best one (by the selection `metric`) is used for the final model.
  A value given as an argument for a tunable parameter is ignored.

The selected values are in `res$Custom_output$Parameters`. The running
time grows with the number of combinations: two tunable parameters with
3 candidate values each build the features 9 times in each fold, and
each model is tuned on each of them.

### What you get back

`res$Custom_output` holds what was learned on all the training samples,
which is what the final model uses: the features of the training samples
(`features`) and the learned structure (for example the PCA rotation,
the WGCNA modules, the selected genes), described in the help page of
each function.
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html) take raw new
samples and build their features with it.

### Together with the other steps of the pipeline

Imputation, feature selection, scaling and batch correction are learned
inside the folds too, **after** the fold function, with the arguments
`impute`, `feature_selection` and `scaling` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(for example `scaling = "pooled"`; with several cohorts and `batch_var`,
`"within_cohort"` or `"combat"`). Don’t scale, z-score or batch-correct
the input across all the samples before
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md):
the validation and test samples would then shape the features. In the
same way, give the analysis an input that was computed sample by sample
(for example log2(TPM + 1), not a VST or a ComBat of the whole cohort).

### Choosing a function

| Question | Function | Input |
|----|----|----|
| Summarize many features into a few axes of variation | [`prepare_pca_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_pca_folds.md), [`prepare_nmf_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_nmf_folds.md) | any (NMF: non-negative) |
| Integrate several omics layers | [`prepare_mofa_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_mofa_folds.md) | any |
| Groups of co-expressed genes | [`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md) | log expression |
| Groups of co-active transcription factors | [`prepare_wtcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wtcna_folds.md) | TF activities |
| Activity of known pathways or signatures | [`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md) | log expression |
| Genes or pathways that differ between the classes | [`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md) | log expression or counts |
| Transcription factors whose activity differs between the classes | [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md) | log expression or counts |
| Signalling regulators upstream of these transcription factors | [`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md) | log expression or counts |
| Immune response scores of the tumour microenvironment | [`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md) | TPM |
| Cell-cell communication | [`prepare_racing_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_racing_folds.md) | TPM |
| Cell type subgroups from several deconvolution methods | [`prepare_multideconv_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_multideconv_folds.md) | deconvolution |
| Cell groups from deconvolution and TF activity | [`prepare_celltfusion_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_celltfusion_folds.md) | deconvolution |

[`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md),
[`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md)
and
[`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md)
use the outcome and are for classification; the other functions work for
survival too.

### Example data

The examples use the Gide et al. (2019) melanoma cohort bundled with
`pipeML`: expression of 5000 genes on a log2 scale, and the response to
anti-PD-1 therapy (`R`/`NR`). Most examples are not run here, because
they need packages or data that take long to install or download; the
ones that run use small settings (two models, 3 folds).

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

# small settings for the examples
train <- function(custom_features, features = expression_train) {
  train_models(features_train = features, target_var = response_train, task_type = "classification",
               positive_class = "R", methods = c("RIDGE", "RF"), k_folds = 3, n_rep = 1,
               custom_features = custom_features)
}
```

## **Dimensionality reduction**

### Principal components: `prepare_pca_folds()`

**The method.** Principal component analysis (PCA) finds the directions
along which the samples vary most. Each component is a weighted sum of
all the features, and the first few components summarize most of the
variation of thousands of genes. The weights (the rotation) are computed
from the samples given, so a PCA of the whole cohort would include the
validation samples.

**In each fold**, [`prcomp()`](https://rdrr.io/r/stats/prcomp.html) is
run on the training samples (features centred, and scaled with
`scale = TRUE`, with the training means and SDs), and the other samples
are projected on the training components.

**Parameters**: `n_components` (number of components kept, default 5)
and `scale` (scale each feature to unit variance before the PCA, default
`TRUE`).

**When to use it**: as a compact, unsupervised summary of
high-dimensional data, or to compare with more specific features. The
components capture the largest sources of variation, which are not
necessarily related to the outcome.

``` r

set.seed(1)
res_pca <- train(prepare_pca_folds(tunable = list(n_components = c(3, 5, 10))))
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running RIDGE ....................
#> 
#> Running RF ....................
#> Best ML model found:  RF 
#> Returning model trained
res_pca$Custom_output$Parameters   # selected number of components
#>   n_components
#> 1           10
```

### Non-negative matrix factorization: `prepare_nmf_folds()`

**The method.** NMF writes a non-negative matrix (samples x features) as
the product of two non-negative matrices: a basis (features x factors),
where each factor is a combination of features (a “program”, for example
a set of genes expressed together), and the factor scores of each
sample. Because everything is non-negative, the factors are parts that
add up, often easier to interpret than principal components.

**In each fold**, the basis is learned on the training samples with
[`NMF::nmf()`](https://rdrr.io/pkg/NMF/man/nmf.html). The scores of
every sample (training and others) are its non-negative least squares
coefficients on that basis, so all the samples are scored the same way.

**Parameters**: `rank` (number of factors, default 5), `method` (NMF
algorithm, default `"brunet"`) and `nrun` (number of runs with random
starts, the best fit is kept; default 1). Input: non-negative features
(expression in TPM or log2(TPM + 1), cell type proportions). Needs the
NMF and nnls packages.

**When to use it**: for non-negative data where you expect additive
programs, such as expression or cell type proportions. NMF starts from
random values: the factors differ between folds, and `nrun > 1` makes
them more stable (at a higher cost).

``` r

res_nmf <- train(prepare_nmf_folds(nrun = 5, tunable = list(rank = c(3, 5, 8))))
res_nmf$Custom_output$basis   # genes x factors of the final model
```

### Multi-omics factor analysis: `prepare_mofa_folds()`

**The method.** MOFA (multi-omics factor analysis) is a factor analysis
for several omics layers (“views”) measured on the same samples, for
example RNA and DNA methylation. It finds a small number of factors
shared by the views or specific to one of them, with weights per view.

**In each fold**, MOFA2 learns the weights on the training samples
(features centred on the training means). The factor values of every
sample, training or new, are then computed from these weights (posterior
mean of its factors), so a new sample does not depend on the others.

**Parameters**: `views` (a named list of the column names of each view;
default: one view with all the features), `n_factors` (maximum number of
factors, default 10) and `scale_views` (scale each view to unit
variance, default `FALSE`). Needs MOFA2, which runs Python through
basilisk.

**When to use it**: to integrate several omics layers into shared
factors. With a single view it is a factor analysis similar to PCA.

``` r

features <- cbind(rna_train, methylation_train)   # samples x (genes + CpGs)
res_mofa <- train(prepare_mofa_folds(views = list(rna = colnames(rna_train),
                                                  methylation = colnames(methylation_train)),
                                     tunable = list(n_factors = c(5, 10))),
                  features = features)
```

## **Co-expression networks**

### WGCNA modules: `prepare_wgcna_folds()`

**The method.** Weighted gene co-expression network analysis (WGCNA)
connects genes by the correlation of their expression across samples,
raised to a soft-thresholding power so that strong correlations
dominate. Genes that are highly connected form **modules**, groups of
co-expressed genes that often correspond to a biological process or a
cell type. Each module is summarized by its **eigengene**, the first
principal component of its genes. The correlations, and therefore the
modules, depend on the samples used.

**In each fold**, on the training samples: the `n_genes` most variable
genes are kept, the modules are found with
[`WGCNA::blockwiseModules()`](https://rdrr.io/pkg/WGCNA/man/blockwiseModules.html),
and each eigengene is learned on the genes standardized with the
training means and SDs. The other samples are projected on the training
eigengenes.

**Parameters**: `power` (soft-thresholding power, default 6; `NULL`
chooses it on the training samples with the scale-free fit), `n_genes`
(default 5000), and the arguments of `blockwiseModules()`:
`min_module_size` (default 30), `merge_cut_height` (modules more similar
than 1 minus this are merged, default 0.25), `deep_split` (0 to 4,
higher splits more, default 2) and `network_type` (default `"signed"`).
Input: log expression. Needs the WGCNA package.

**When to use it**: to turn thousands of genes into a few interpretable
programs learned from the cohort itself. It needs enough samples (WGCNA
recommends at least 15 to 20 per network, here per training fold).

``` r

res_wgcna <- train(prepare_wgcna_folds(n_genes = 2000,
                                       tunable = list(power = c(6, 12), min_module_size = c(20, 50))))
res_wgcna$Custom_output$Parameters
lengths(res_wgcna$Custom_output$modules)   # genes in each module of the final model
```

### TF co-activity modules: `prepare_wtcna_folds()`

**The method.** The same idea applied to transcription factor
activities: CellTFusion’s `compute.WTCNA()` builds a network of TFs
whose activities are correlated across samples and groups them into **TF
modules**, each summarized by its eigengene.

**In each fold**, the modules are learned on the training samples and
the eigengenes are computed with the training means and SDs. The input
is a table of TF activities computed **sample by sample** (for example
with decoupleR and CollecTRI), which can be done before the training.
With `batch_var`, the cohorts are given to `compute.WTCNA()`.

**Parameters**: the arguments of
[`CellTFusion::compute.WTCNA()`](https://verapancaldilab.github.io/CellTFusion/reference/compute.WTCNA.html):
`min_module_size` (default 5), `corr_mod` (default 0.9), `corr_type`
(default `"spearman"`), `soft_power` (default `NULL`, chosen on the
training samples), `network_type` (default `"signed"`) and
`clustering_method` (default `"ward.D2"`). Needs CellTFusion.

**When to use it**: when the features are TF activities and you want
co-regulated programs instead of single TFs.

``` r

res_wtcna <- train(prepare_wtcna_folds(tunable = list(min_module_size = c(5, 10))),
                   features = tf_activities_train)   # samples x TFs
```

## **Gene set scores**

### GSVA, ssGSEA, z-score and PLAGE: `prepare_gsva_folds()`

**The method.** Gene set scoring summarizes the expression of a set of
genes (a pathway, a signature) into one score per sample. The usual
methods compare each sample with the other samples of the cohort:

- **GSVA** estimates the distribution of each gene across the samples
  (kernel density), ranks the genes within each sample by how unusual
  their expression is, and scores each set by a random-walk statistic of
  its genes in that ranking;
- **ssGSEA** ranks the genes within a sample, but normalizes the scores
  by their range across the samples;
- **z-score** averages the genes of the set after standardizing each
  gene across the samples;
- **PLAGE** takes the first singular vector of the standardized genes of
  the set across the samples.

Computed on the whole cohort, a sample’s score therefore depends on the
other samples.

**In each fold**, the training samples are the reference: their own
scores are those of the method on the training samples, and any other
sample is scored against them (for GSVA,
[`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html) on the training
samples plus that sample alone; for the others, with the training means,
SDs, range or singular vectors). A new sample does not depend on the
other new samples.

**Parameters**: `gene_sets` (a named list of gene vectors, or the name
of a collection: `"Hallmark"`, `"KEGG"`, `"REACTOME"` from MSigDB
through msigdbr, or `"PROGENy"` from decoupleR), `method` (`"gsva"`
(default), `"ssgsea"`, `"zscore"` or `"plage"`), `min_size` and
`max_size` (sets with fewer or more genes measured are dropped; defaults
5 and 500). Input: log expression. `"gsva"` needs the GSVA package and
takes about 0.5 s per new sample with 5000 genes.

**When to use it**: to describe samples with known biology (pathways,
cell type or immune signatures). The method can be tuned.

``` r

gene_sets <- list(
  IFNG = c("STAT1", "IRF1", "CXCL9", "CXCL10", "IDO1", "GBP1", "HLA-DRA"),
  CYTOTOXIC = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "NKG7"),
  CAF = c("COL1A1", "COL1A2", "COL3A1", "ACTA2", "FAP", "PDGFRB")
)
set.seed(1)
res_gsva <- train(prepare_gsva_folds(gene_sets, method = "zscore", tunable = list(method = c("zscore", "plage"))))
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running RIDGE ....................
#> 
#> Running RF ....................
#> Best ML model found:  RIDGE 
#> Returning model trained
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

With a collection: `prepare_gsva_folds("Hallmark", method = "gsva")`.

## **Features chosen with the outcome**

These functions compare the two classes on the training samples of each
fold. Choosing genes, pathways or TFs on all the samples before the
cross-validation is the most common source of optimistic results in
omics prediction. They are for classification.

### Differentially expressed genes and pathways: `prepare_deg_folds()`

**The method.** Differential expression analysis tests each gene for a
difference between the two classes: limma (linear models with moderated
t statistics, for log expression), edgeR or DESeq2 (negative binomial
models, for raw counts), or limma-voom (counts transformed into log-CPM
with precision weights). The genes can then be summarized into pathways:

- **ORA** (over-representation analysis): a hypergeometric test of
  whether a set contains more of the top genes than expected by chance;
- **GSEA** (gene set enrichment analysis, fgsea): whether the genes of a
  set are concentrated at the top or the bottom of all the genes ranked
  by their differential expression statistic.

**In each fold**, on the training samples: the analysis is run and the
`n_genes` genes with the smallest p-values are kept. Their expression is
the feature (for counts, the log-CPM of each sample, computed from its
own library size). With `enrichment`, the `n_sets` sets with the
smallest p-values are kept instead, and each sample’s score for a set is
the mean over the set’s differentially expressed genes (ORA) or
leading-edge genes (GSEA) of the gene’s standardized expression
(training mean and SD), signed by the direction of the change.

**Parameters**: `method` (`"limma"` (default), `"voom"`, `"edgeR"` or
`"DESeq2"`), `n_genes` (default 50), `enrichment` (`"none"` (default),
`"ORA"` or `"GSEA"`), `gene_sets` (a named list, or `"Hallmark"`,
`"KEGG"`, `"REACTOME"`, `"PROGENy"`) and `n_sets` (default 10). A fixed
number of genes or sets is kept (not a p-value cutoff), so no fold ends
without features. Input: log expression for limma, raw counts for the
others.

**When to use it**: when the outcome is expected to be associated with
the expression of specific genes or pathways, and to get features that
are directly interpretable.

``` r

set.seed(1)
res_deg <- train(prepare_deg_folds(method = "limma", tunable = list(n_genes = c(20, 50))))
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running RIDGE ....................
#> 
#> Running RF ....................
#> Best ML model found:  RF 
#> Returning model trained
res_deg$Custom_output$Parameters
#>   n_genes
#> 1      50
head(res_deg$Custom_output$genes)   # genes selected on all the training samples
#> [1] "UBD"    "CXCL9"  "CD274"  "CXCL10" "CXCL13" "CD8B"

pred_deg <- compute_prediction(res_deg, expression_test, target_var = response_test)
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
pred_deg$Performance
#>    Metric  Estimate     Lower     Upper  Baseline Chance_pvalue
#> 1   AUROC 0.5961538 0.3365385 0.8461538 0.5000000     0.2757243
#> 2   AUPRC 0.7085646 0.5140454 0.9178613 0.6190476     0.2997003
#> 3   Brier 0.2489545 0.1568918 0.3435994 0.2358277     0.5764236
#> 4 LogLoss 0.7090313 0.4770303 0.9471258 0.6645284     0.6033966
```

Pathways instead of genes:

``` r

res_ora <- train(prepare_deg_folds(method = "limma", n_genes = 200, enrichment = "ORA",
                                   gene_sets = "Hallmark", tunable = list(n_sets = c(5, 10))))
names(res_ora$Custom_output$sets)   # pathways selected on all the training samples
```

### Differentially active transcription factors: `prepare_differential_TFs_folds()`

**The method.** The activity of a transcription factor (TF) cannot be
read from its own expression, but from the expression of its targets: if
the genes it activates go up and the genes it represses go down, the TF
is active. A TF-target network (CollecTRI by default, a curated
collection of signed TF-target interactions) and a decoupleR statistic
(for example `ulm`, a linear model of the gene values on the TF’s mode
of regulation) give a score per TF. Applied to a differential expression
signature, it gives the TFs whose activity differs between the classes,
as `compute.TFs.activity.DEG()` of BioinfoTools does.

**In each fold**, on the training samples: the differential expression
statistic of every gene is the signature, it is scored with decoupleR,
and a null distribution is made by shuffling the signature among the
genes `n_perm` times; the `n_tfs` TFs with the smallest permutation
p-values are kept. The features of a sample are the activities of these
TFs computed from its own expression (one sample at a time).

**Parameters**: `network` (`"CollecTRI"` (default) or a data frame with
`source`, `target`, `mor`), `method` (as in
[`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md)),
`statistic` (decoupleR statistic: `"consensus"` (default; mlm, ulm and
normalized wsum), `"ulm"`, `"mlm"`, `"wmean"`, `"viper"`, …), `n_tfs`
(default 20), `n_perm` (default 1000) and `min_size` (minimum number of
targets, default 5). Needs decoupleR. With `"consensus"` and 1000
permutations, expect about 90 s per fold (5000 genes); `"ulm"` is about
6 times faster.

**When to use it**: to explain the outcome by the regulators that drive
the expression changes, with features that are more robust than single
genes (each TF summarizes many targets).

``` r

res_tfs <- train(prepare_differential_TFs_folds(statistic = "ulm", tunable = list(n_tfs = c(10, 20))))
head(res_tfs$Custom_output$tf_deg)   # score and p-value of every TF on all the training samples
```

### Upstream regulators with MOON: `prepare_moon_folds()`

**The method.** COSMOS/MOON (meta footprint analysis) propagates TF
activities upstream in a prior-knowledge network (signalling and
regulatory interactions): a node is scored by how consistently its
downstream targets are activated or repressed. Starting from the
differentially active TFs (the “anchors”), it points to the kinases,
receptors or other regulators that can explain them.

**In each fold**, on the training samples: the differentially active TFs
are found as in
[`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md)
and the `n_tfs` best that are in the network are the anchors; the
network is pruned to the measured genes and to the nodes within
`n_steps` steps upstream of the anchors, and compressed (cosmosR); MOON
is run with the anchors’ scores and the `n_nodes` upstream nodes with
the largest scores are kept. The features of a sample are its MOON
scores of the anchors and of these nodes: the anchors’ activities in
that sample (on its genes standardized with the training means and SDs)
propagated in the network learned on the training samples.

**Parameters**: `network` (the prior-knowledge network, `"CollecTRI"` by
default; with CollecTRI the upstream nodes can only be TFs, a COSMOS
multilayer network gives kinases and receptors), `tf_network` (regulons
for the TF activities, default `network`), `method`, `statistic`,
`n_perm`, `min_size` (as in
[`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md)),
`n_tfs` (default 20), `n_nodes` (default 20) and `n_steps` (default 7).
Needs cosmosR (\>= 1.19.1, which exports `moon()`) and decoupleR. MOON
runs once per sample, in each fold.

**When to use it**: to go from transcription factors to the signalling
upstream of them.

``` r

res_moon <- train(prepare_moon_folds(network = cosmos_network, tf_network = "CollecTRI", statistic = "ulm",
                                     tunable = list(n_nodes = c(10, 20))))
res_moon$Custom_output$anchors   # TF anchors and their scores
```

## **Tumour microenvironment**

### Immune response scores: `prepare_easier_folds()`

**The method.** easier computes published hallmarks of the anti-tumour
immune response from bulk RNA-seq: cytolytic activity (CYT), IFN-gamma
and expanded immune signatures (IFNy, Ayers_expIS), the T cell-inflamed
profile (Tcell_inflamed), tertiary lymphoid structures (TLS), Roh_IS,
chemokines, Davoli_IS, the immune resistance program (RIR), and
optionally IMPRES and MSI. Most of them use each sample alone, but three
use the cohort: chemokines (first principal component of chemokine
genes), Davoli_IS (rank of each sample among the samples) and RIR (genes
centred on the cohort mean, compared with random gene sets).

**In each fold**, chemokines, Davoli_IS and RIR are learned on the
training samples (a new sample is projected on the training component,
ranked among the training samples, centred on the training means). The
scores of one sample alone are found automatically and computed once,
before the cross-validation. On the training samples the scores are
those of easier.

**Parameters**: `scores` (the easier scores, by default the 9 of
[`easier::compute_scores_immune_response()`](https://rdrr.io/pkg/easier/man/compute_scores_immune_response.html))
and `num_rounds` (random gene sets of RIR, default 1000). Input: TPM
(not log), gene symbols as column names. Needs easier and easierData.

**When to use it**: to describe the immune state of the tumour with
established signatures of response to immune checkpoint blockade.

``` r

res_easier <- train(prepare_easier_folds(), features = tpm_train)   # samples x genes, TPM
```

### Cell-cell communication: `prepare_racing_folds()`

**The method.** RaCInG builds a random graph of cell-cell communication
for each patient from the cell type fractions (deconvolution) and the
expression of ligand-receptor pairs, and computes how strongly each cell
type signals to each other one (`Dir_<sender>_<receiver>`). Two steps
use the cohort: the expression profile of each cell type (estimated by
non-negative least squares of the bulk expression on the cell fractions
across samples) and the ligand-receptor pairs kept (those expressed in
these profiles).

**In each fold**, the cell type profiles, the pairs and the features
kept (not zero in too many training samples) are learned on the training
samples; the features of each sample are computed from its own fractions
and expression.

**Parameters**: `deconv` (the cell fractions of all the samples,
training and test, samples x cell types; or a function of the TPM
returning them, computed sample by sample, for example quanTIseq),
`cc_network` (ligand-receptor network, default RaCInG’s),
`expr_threshold` (minimum TPM of ligand and receptor in the profiles,
default 10) and `zero_threshold` (default 1). Input: TPM. Needs RaCInG.

**When to use it**: to model the communication between cell types of the
tumour microenvironment.

``` r

res_racing <- train(prepare_racing_folds(deconv = quantiseq_fractions,
                                         tunable = list(expr_threshold = c(5, 10))),
                    features = tpm_train)
```

### Deconvolution subgroups: `prepare_multideconv_folds()`

**The method.** Cell type deconvolution estimates the proportions of
immune and stromal cell types in a bulk sample. Different methods and
signatures give many, partly redundant estimates of the same cell types;
multideconv groups the estimates that are highly correlated across
samples into **subgroups** and filters uninformative ones. The
correlations depend on the samples used.

**In each fold**,
[`multideconv::compute.deconvolution.analysis()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.analysis.html)
finds the subgroups on the training samples, and
[`multideconv::replicate_deconvolution_subgroups()`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.html)
computes them for the other samples. With `batch_var`, the cohorts are
passed as `batch`.

**Parameters**: the arguments of `compute.deconvolution.analysis()`:
`corr` (correlation threshold to group features, default 0.7),
`corr_type` (default `"spearman"`), `zero_thr` (default 0.9), `cv_thr`
(default 0.1) and `cells_extra`. Input: the deconvolution matrix of
[`multideconv::compute.deconvolution()`](https://verapancaldilab.github.io/multideconv/reference/compute.deconvolution.html)
(samples x method_signature_cell type). Needs multideconv.

**When to use it**: to use several deconvolution methods at once without
redundant features.

``` r

res_deconv <- train(prepare_multideconv_folds(tunable = list(corr = c(0.6, 0.7, 0.8))),
                    features = deconvolution_train)
```

### Cell groups from deconvolution and TF activity: `prepare_celltfusion_folds()`

**The method.** CellTFusion combines cell type deconvolution with TF
activity: cell types whose proportions are associated with the same TF
modules are grouped into cell groups, and each sample gets a score per
group.

**In each fold**,
[`CellTFusion::CellTFusion()`](https://verapancaldilab.github.io/CellTFusion/reference/CellTFusion.html)
is run on the training samples (with their raw counts for the TF and
pathway activities), and
[`CellTFusion::compute.test.set()`](https://verapancaldilab.github.io/CellTFusion/reference/compute.test.set.html)
scores the other samples from their deconvolution.

**Parameters**: `raw_counts` (raw counts of the training samples, genes
x samples) and any argument of `CellTFusion()` through `...` (fixed) or
`tunable`. Input: the deconvolution (samples x cell types). Needs
CellTFusion.

**When to use it**: to describe the tumour microenvironment by cell
groups that combine composition and regulatory state.

``` r

res_ctf <- train(prepare_celltfusion_folds(raw_counts = counts_train, tunable = list(corr = c(0.7, 0.8))),
                 features = deconvolution_train)
```

## **Things to know**

- **The features differ between folds.** Each fold learns its own
  components, modules or selected genes: `NMF_1` or module `ME3` of one
  fold is not the same as in another fold or in the final model. This is
  expected: the cross-validation evaluates the whole procedure. Only
  `res$Custom_output` describes the features of the final model. The
  decision threshold (`threshold = "youden"`) and the calibration
  (`calibrate = TRUE`) are learned on the predictions of the fold models
  and applied to the final model, so they transfer less well when the
  features are unstable (for example NMF with `nrun = 1`).
- **Several cohorts.** With `batch_var`, the folds are stratified by
  cohort, and the functions that support it (multideconv, WTCNA,
  CellTFusion) receive the cohort of the training samples.
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  accepts the same fold functions for a leave-one-dataset-out
  evaluation.
- **Running time.** The features are built once per fold and per
  combination of tunable values, plus once for the final model: start
  with fixed values and few folds, then add tunable values. The folds
  are built in parallel with the plan set with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html).
- **Your own analysis.** If no function fits, write one with
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md):
  see the article *Leakage-aware custom cross-validation*.
