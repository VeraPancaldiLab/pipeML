# Leakage-aware custom cross-validation

``` r

library(pipeML)
```

## **Global dataset features**

Many omics features are *global dataset features*: their computation
depends on the whole dataset. Examples are genes selected by
differential expression, pathway or transcription factor activity
scores, principal components, co-expression modules and batch-corrected
profiles. When they are computed on all the samples before the
cross-validation, the validation and test samples shape the features the
model is trained on: the performance is overestimated, the model and the
feature parameters selected can change, and models trained on shuffled
labels can appear predictive.

In `pipeML`, each feature construction step is a **fold function**: it
learns its parameters on the training samples of each fold and applies
them to the held-out samples. The final model gets the features learned
on all the training samples, and
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
applies the same steps to new samples. The parameters of the feature
construction can be tuned together with the model hyperparameters. The
fold function is given to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
with `custom_features`.

## **Prebuilt fold functions**

`pipeML` provides prebuilt fold functions for common omics analyses
(dimensionality reduction, co-expression networks, gene set scoring,
differential expression and enrichment, transcription factor activity,
mechanistic modeling and tumor microenvironment features), described in
the [prebuilt fold functions
article](https://verapancaldilab.github.io/pipeML/articles/a6_omics_folds.md).
Here, principal components learned in each fold, with 2 or 4 components
tuned with the models:

``` r

data <- pipeML::data_example_classification
X <- data[, setdiff(colnames(data), "target")]
y <- data$target
set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)

res_ready <- train_models(features_train = X[train_idx, ],
                          target_var = y[train_idx],
                          task_type = "classification",
                          positive_class = "1",
                          methods = c("LASSO", "KNN"),
                          k_folds = 3,
                          n_rep = 1,
                          custom_features = prepare_pca_folds(tunable = list(n_components = c(2, 4))))
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> 
#> Running KNN ....................
#> Best ML model found:  LASSO 
#> Returning model trained
res_ready$Custom_output$Parameters
#>   n_components
#> 1            4
pred_ready <- compute_prediction(res_ready, X[-train_idx, ], target_var = y[-train_idx])
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
```

## **Writing your own fold function**

### The idea: `fit()` and `project()`

Any analysis that must be learned inside the folds can be split in two
parts:

- **`fit(x, ...)`** learns the analysis on some samples (the training
  samples) and returns their new features, plus everything needed to
  compute the same features for other samples (the learned structure:
  principal components, modules, selected genes, means and SDs…).
- **`project(fitted, x)`** computes the same features for other samples,
  using only what `fit()` learned.

You write these two functions;
`fold_features(fit, project, fixed, tunable)` turns them into the
`custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).
`pipeML` then calls them at the right moments:

| When | `fit()` is called on | `project()` is called on |
|----|----|----|
| each cross-validation fold (and each combination of tunable values) | the training samples of the fold | the validation samples of the fold |
| final model | all the training samples (with the selected tunable values) | \- |
| [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md), [`predict()`](https://rdrr.io/r/stats/predict.html) | \- | the new samples, with what `fit()` learned on all the training samples |

So the validation and test samples never influence the features, and the
test samples are given to
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
raw: their features are built the same way as during the
cross-validation.

### Step 1 - Write `fit()`

``` r

fit <- function(x, ...) {
  # x: the training samples (samples in rows, the input features in columns), without the outcome
  # ...: the parameters of your analysis (given in `fixed` or `tunable`)

  learned <- ...                     # learn the analysis on x
  features <- ...                    # the new features of x: one row per sample, in the order of x

  list(features = features,          # required
       learned = learned)            # anything project() needs, with any names you like
}
```

The rules:

- `x` has the samples in rows. If your method needs genes in rows, use
  `t(x)` inside `fit()`.
- The returned list must have an element `features` (a matrix or data
  frame, one row per sample of `x`, in the same order, with column
  names). The other elements are free: they are given to `project()` and
  kept in `res$Custom_output` for the final model.
- Compute the features of the training samples **the same way** as
  `project()` will compute them for other samples (the simplest is to
  end `fit()` with `features = project(fitted, x)`), so that a feature
  means the same thing for all samples.
- Two argument names are reserved and given by `pipeML` only if `fit()`
  has them: `y`, the outcome of the training samples (a factor with
  levels `"no"` and `"yes"`, `"yes"` being `positive_class`; a
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) object
  for survival), for analyses that use the outcome (for example
  differential expression); and `cohort`, the cohort of the training
  samples (`batch_var`), for analyses that use it.

### Step 2 - Write `project()`

``` r

project <- function(fitted, x) {
  # fitted: the list returned by fit(); x: other samples (samples in rows)
  ...                                # the features of x, with the columns of fitted$features
}
```

The rules:

- Use only `fitted` and the sample’s own values. Never learn anything
  from `x`: no `scale(x)`, no PCA, no ranks or quantiles across the rows
  of `x`. The features of a sample must not change when it is projected
  alone or with other samples.
- Return the columns of `fitted$features` (`pipeML` stops with an error
  otherwise), one row per sample of `x`.

### Step 3 - Choose the fixed and tunable parameters

The other arguments of `fit()` are the parameters of your analysis:

- `fixed`: a named list of values used in every fold
  (`fixed = list(n_genes = 2000)`). You can also simply give the
  arguments of `fit()` default values.
- `tunable`: a named list of candidate values
  (`tunable = list(power = c(6, 12))`). Every combination is evaluated
  in the cross-validation together with the hyperparameters of the
  models, and the best one is used for the final model; it is in
  `res$Custom_output$Parameters`. A parameter is either fixed or
  tunable, not both. Each combination multiplies the running time.

### Step 4 - Train, predict and explain

``` r

my_folds <- fold_features(fit, project, fixed = list(...), tunable = list(...))

res <- train_models(X_train, target_var = y_train, task_type = "classification", positive_class = "R",
                    custom_features = my_folds)
res$Custom_output              # what fit() returned on all the training samples (+ Parameters)
pred <- compute_prediction(res, X_test, target_var = y_test)     # X_test raw: project() is applied
shap <- compute_shap_values(res)                                  # on the features of the final model
```

### A first example: PCA

The principal components are learned on the training samples; the other
samples are projected on them with
[`predict()`](https://rdrr.io/r/stats/predict.html):

``` r

my_pca_folds <- fold_features(
  fit = function(x, n_pc) {
    pca <- stats::prcomp(x, center = TRUE, scale. = TRUE)
    list(features = pca$x[, seq_len(n_pc), drop = FALSE], pca = pca)
  },
  project = function(fitted, x) stats::predict(fitted$pca, x)[, colnames(fitted$features), drop = FALSE],
  tunable = list(n_pc = c(2, 4)))

res_own <- train_models(features_train = X[train_idx, ],
                        target_var = y[train_idx],
                        task_type = "classification",
                        positive_class = "1",
                        methods = c("LASSO", "KNN"),
                        k_folds = 3,
                        n_rep = 1,
                        custom_features = my_pca_folds)
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> 
#> Running KNN ....................
#> Best ML model found:  LASSO 
#> Returning model trained
res_own$Custom_output$Parameters
#>   n_pc
#> 1    4
```

``` r

ggplot2::autoplot(res_own)
```

![Figure 1. Cross-validation AUROC of the models trained on the
principal components computed inside each
fold.](a5_custom_folds_files/figure-html/fig-pca-cv-1.png)

Figure 1. Cross-validation AUROC of the models trained on the principal
components computed inside each fold.

``` r

pred_own <- compute_prediction(res_own, X[-train_idx, ], target_var = y[-train_idx])
#> Building the features of the test samples with what was learned on the training samples...
#> Predicting target variable using provided ML model.................................................
#> 
#> Prediction finished!.................................................
plot_classification_performance(pred_own)$ROC
```

![Figure 2. ROC curve on the test set: the test samples are projected on
the components learned on all the training
samples.](a5_custom_folds_files/figure-html/fig-pca-test-1.png)

Figure 2. ROC curve on the test set: the test samples are projected on
the components learned on all the training samples.

### A complete example: WGCNA modules

Weighted gene co-expression network analysis (WGCNA) groups genes into
co-expression modules, learned from the correlations between genes
across the samples, and summarizes each module by its eigengene (the
first principal component of its genes). Everything learned from the
samples goes in `fit()`: the most variable genes, the modules, the
training means and SDs of the genes, and the eigengene loadings.
`project()` reuses them.
([`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md)
does the same; this is how you would write it yourself.)

``` r

coldata <- pipeML::coldata_example
X_genes <- t(pipeML::counts_example[, rownames(coldata)])   # samples x genes, log2 scale
y_genes <- coldata$Response
set.seed(123)
train <- sample(nrow(X_genes), 50)
X_train <- X_genes[train, ];  y_train <- y_genes[train]
X_test  <- X_genes[-train, ]; y_test  <- y_genes[-train]

fit <- function(x, n_genes, power, min_module_size, merge_cut_height) {
  x <- as.matrix(x)

  # 1. Most variable genes (learned: which genes)
  genes <- names(sort(apply(x, 2, var), decreasing = TRUE))[1:n_genes]
  x <- x[, genes]

  # 2. Co-expression modules (learned: the module of each gene)
  cor <- WGCNA::cor   # blockwiseModules() looks for `cor` here; without this line it fails
  net <- WGCNA::blockwiseModules(x, power = power, networkType = "signed", TOMType = "signed",
                                 minModuleSize = min_module_size, mergeCutHeight = merge_cut_height,
                                 numericLabels = TRUE, maxBlockSize = ncol(x) + 1, verbose = 0)
  modules <- split(colnames(x), net$colors)
  modules <- modules[names(modules) != "0"]                 # module 0 = genes in no module
  if (length(modules) == 0) stop("WGCNA found no module")
  names(modules) <- paste0("ME", names(modules))

  # 3. Standardization of the module genes (learned: training mean and SD of each gene)
  module_genes <- unlist(modules)
  center <- colMeans(x[, module_genes])
  scale  <- apply(x[, module_genes], 2, sd)
  z <- scale(x[, module_genes], center = center, scale = scale)

  # 4. Eigengene of each module = PC1 of its genes (learned: the PC1 loadings)
  loadings <- lapply(modules, function(m) {
    pc1 <- prcomp(z[, m], center = FALSE)$rotation[, 1]
    if (cor(z[, m] %*% pc1, rowMeans(z[, m])) < 0) pc1 <- -pc1   # same sign as the module's mean expression
    pc1
  })

  # 5. Features of the training samples, computed exactly as project() will do for other samples
  features <- sapply(loadings, function(l) z[, names(l)] %*% l)
  rownames(features) <- rownames(x)

  list(features = features,     # required: samples x eigengenes
       modules  = modules,      # which genes are in each module (kept in res$Custom_output)
       center   = center,       # for project()
       scale    = scale,        # for project()
       loadings = loadings)     # for project()
}

project <- function(fitted, x) {
  genes <- names(fitted$center)
  z <- scale(as.matrix(x[, genes, drop = FALSE]), center = fitted$center, scale = fitted$scale)  # training mean/SD
  out <- sapply(fitted$loadings, function(l) z[, names(l), drop = FALSE] %*% l)                  # training loadings
  out <- matrix(out, nrow = nrow(x), dimnames = list(rownames(x), names(fitted$loadings)))
  out[, colnames(fitted$features), drop = FALSE]
}

fixed   <- list(n_genes = 2000, min_module_size = 30, merge_cut_height = 0.25)
tunable <- list(power = c(6, 12))

set.seed(123)
res_wgcna <- train_models(X_train, target_var = y_train, task_type = "classification", positive_class = "R",
                          methods = c("LASSO", "RF"), k_folds = 3, n_rep = 1,
                          custom_features = fold_features(fit, project, fixed = fixed, tunable = tunable))
res_wgcna$Custom_output$Parameters          # selected power
lengths(res_wgcna$Custom_output$modules)    # genes per module of the final model

pred_wgcna <- compute_prediction(res_wgcna, X_test, target_var = y_test)   # raw expression of the test samples
pred_wgcna$Performance
```

Notice why `fit()` returns more than the features: `project()` needs the
genes, means, SDs and loadings learned on the training samples, and
`modules` is kept so that you can see, in `res$Custom_output`, which
genes make each feature of the final model.

### Returning several things for `project()`

The next examples use the data of the PCA example and this training
call:

``` r

run <- function(custom_features, ...) {
  train_models(features_train = X[train_idx, ], target_var = y[train_idx], task_type = "classification",
               positive_class = "1", methods = "LASSO", k_folds = 3, n_rep = 1,
               custom_features = custom_features, ...)
}
```

`fit()` can return as many elements as `project()` needs: they are given
to `project()` in `fitted` and kept in `res$Custom_output`. Here the
features are standardized, grouped by k-means on their correlation, and
each group is summarized by the mean of its features, so `project()`
needs the training means, SDs and groups:

``` r

group_project <- function(fitted, x) {
  z <- sweep(sweep(as.matrix(x[, names(fitted$center)]), 2, fitted$center), 2, fitted$scale, "/")
  sapply(fitted$groups, function(g) rowMeans(z[, g, drop = FALSE]))
}
group_fit <- function(x, k) {
  center <- colMeans(x)
  scale <- apply(x, 2, stats::sd)
  z <- sweep(sweep(as.matrix(x), 2, center), 2, scale, "/")
  cluster <- stats::kmeans(stats::cor(z), centers = k, nstart = 10)$cluster    # features grouped by correlation
  groups <- split(names(cluster), paste0("Group", cluster))
  fitted <- list(center = center, scale = scale, groups = groups)               # everything project() needs
  c(list(features = group_project(fitted, x)), fitted)
}

set.seed(1)
res_groups <- run(fold_features(group_fit, group_project, tunable = list(k = c(2, 3))))
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
res_groups$Custom_output$groups      # features of each group in the final model
#> $Group1
#> [1] "Cl.thickness"    "Cell.size"       "Cell.shape"      "Marg.adhesion"  
#> [5] "Epith.c.size"    "Bare.nuclei"     "Bl.cromatin"     "Normal.nucleoli"
#> 
#> $Group2
#> [1] "Mitoses"
```

### Using the outcome

Analyses that use the outcome (differential expression, univariate
tests…) take it from the argument `y` of `fit()`: a factor with levels
`"no"` and `"yes"` (`"yes"` = `positive_class`), or a
[`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) object
for survival. Here the `n` features with the largest t statistic are
kept:

``` r

top_t_folds <- fold_features(
  fit = function(x, y, n) {
    t_stat <- apply(x, 2, function(v) stats::t.test(v[y == "yes"], v[y == "no"])$statistic)
    keep <- names(sort(abs(t_stat), decreasing = TRUE))[seq_len(n)]
    list(features = x[, keep, drop = FALSE], keep = keep)
  },
  project = function(fitted, x) x[, fitted$keep, drop = FALSE],
  tunable = list(n = c(3, 6)))

res_top <- run(top_t_folds)
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
res_top$Custom_output$keep
#> [1] "Cell.shape"      "Bare.nuclei"     "Cell.size"       "Bl.cromatin"    
#> [5] "Cl.thickness"    "Normal.nucleoli"
```

### Using the cohort

With `batch_var`, a `fit()` with an argument `cohort` receives the
cohort of its training samples, and a `project()` with an argument
`cohort` that of the validation samples (`NULL` for new samples). Here
each feature is centred on the training mean of the sample’s cohort, or
on the overall training mean for an unseen cohort:

``` r

cohort <- rep(c("A", "B", "C"), length.out = nrow(X))          # e.g. the dataset of each sample

center_project <- function(fitted, x, cohort = NULL) {
  x <- as.matrix(x)
  for (i in seq_len(nrow(x))) {
    known <- !is.null(cohort) && cohort[i] %in% names(fitted$means)
    x[i, ] <- x[i, ] - if (known) fitted$means[[cohort[i]]] else fitted$overall
  }
  x
}
center_fit <- function(x, cohort) {
  fitted <- list(means = lapply(split(as.data.frame(x), cohort), colMeans),   # per training cohort
                 overall = colMeans(x))
  c(list(features = center_project(fitted, x, cohort)), fitted)
}

res_cohort <- run(fold_features(center_fit, center_project), batch_var = cohort[train_idx])
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
names(res_cohort$Custom_output$means)
#> [1] "A" "B" "C"
```

### Adding scaling, feature selection or batch correction

The arguments `scaling` and `feature_selection` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
are applied, inside the folds, to the features built by your functions:

``` r

res_scaled <- run(my_pca_folds, scaling = "pooled", feature_selection = "auc")
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
res_scaled$Custom_output$Selected_features
#> [1] "PC1" "PC2" "PC4" "PC3"
```
