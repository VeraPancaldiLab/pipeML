# Leakage-aware custom cross-validation

``` r

library(pipeML)
```

## **Leakage-aware cross-validation**

A central design principle of `pipeML` is to prevent information leakage
during model training and evaluation. In many machine learning
workflows, feature engineering steps are applied to the full dataset
before cross-validation, which can inadvertently introduce information
from the test folds into the training process. This leads to
overoptimistic performance estimates.

To address this, `pipeML` provides built-in support for custom fold
construction through the `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).
This mechanism allows feature engineering and preprocessing steps to be
recomputed independently within each cross-validation fold, ensuring
that test samples never influence the training process.

This capability is a core component of the `pipeML` pipeline, enabling
**leakage-aware model** development for datasets where features depend
on the full sample structure.

## **Why custom fold construction is important**

In many biological and high-dimensional datasets, features are not
independent variables but are derived from the data itself. Examples
include:

- correlation-based clustering
- dimensionality reduction (e.g., PCA)
- gene set enrichment or pathway scoring
- transcription factor activity inference
- aggregation of features across samples

If these transformations are applied to the entire dataset before
cross-validation, the test samples influence how the feature space is
constructed. As a result, the model indirectly “sees” information from
the test data during training.

By recomputing these steps within each fold, `pipeML` ensures that:

- training data are used to define the feature space
- test samples are projected onto the learned space without influencing
  it
- model evaluation reflects true out-of-sample performance

This approach closely mimics how the model would behave when applied to
completely unseen data, producing more realistic performance estimates.

## **Ready-made fold functions**

`pipeML` provides fold functions for the common omics analyses that use
the other samples of the cohort or the outcome (PCA, NMF, MOFA, WGCNA,
GSVA, differential expression, differentially active transcription
factors, MOON, easier, RaCInG, multideconv, CellTFusion). Each one is
described, with its method, parameters and an example, in the article
*Fold functions for omics*. They are used like this:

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

The rest of this article explains how to write a fold function for your
own analysis.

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
  of `x`. Use the means, SDs, rotations… stored by `fit()`. A good
  check: the features of a sample must not change when it is projected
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

### Step 4 - Check your functions before training

Before a long training, check on a split of your data that `fit()` works
and that `project()` learns nothing from the samples it receives:

``` r

f <- fit(X_train, n_genes = 2000, power = 6)                      # your parameters
stopifnot(all.equal(project(f, X_test)[1:3, ], project(f, X_test[1:3, ])))   # alone or together: same
stopifnot(all.equal(project(f, X_train), f$features, check.attributes = FALSE)) # same as fit() on training
```

### Step 5 - Train, predict and explain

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

# check before training
f <- fit(X_train, n_genes = 2000, power = 6, min_module_size = 30, merge_cut_height = 0.25)
stopifnot(all.equal(project(f, X_test)[1:3, ], project(f, X_test[1:3, ])))
stopifnot(all.equal(project(f, X_train), f$features, check.attributes = FALSE))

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

### Examples for each situation

The examples below use the small classification data of the first
example (`X`, `y`, `train_idx`) and the same training call:

``` r

run <- function(custom_features, ...) {
  train_models(features_train = X[train_idx, ], target_var = y[train_idx], task_type = "classification",
               positive_class = "1", methods = "LASSO", k_folds = 3, n_rep = 1,
               custom_features = custom_features, ...)
}
```

A convenient way to write the two functions is to define `project()`
first and end `fit()` with it, so the training samples get their
features exactly as new samples will.

#### Only fixed parameters

Give the values in `fixed`, or as default values of the arguments of
`fit()` (then `fixed` is not needed). The same values are used in every
fold and for the final model:

``` r

pca_project <- function(fitted, x) stats::predict(fitted$pca, x)[, seq_len(fitted$n_pc), drop = FALSE]
pca_fit <- function(x, n_pc, scale) {
  fitted <- list(pca = stats::prcomp(x, center = TRUE, scale. = scale), n_pc = n_pc)
  c(list(features = pca_project(fitted, x)), fitted)
}

res_fixed <- run(fold_features(pca_fit, pca_project, fixed = list(n_pc = 3, scale = TRUE)))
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
colnames(res_fixed$Custom_output$features)
#> [1] "PC1" "PC2" "PC3"
```

#### Tunable parameters, alone or with fixed ones

Give the candidate values in `tunable`; the other arguments stay in
`fixed`. With several tunable parameters, every combination is evaluated
(here 3 x 2 = 6 versions of the features in each fold), and the selected
values are in `res$Custom_output$Parameters`:

``` r

res_tuned <- run(fold_features(pca_fit, pca_project,
                               fixed = list(scale = TRUE),
                               tunable = list(n_pc = c(2, 3, 4))))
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
res_tuned$Custom_output$Parameters
#>   n_pc
#> 1    4

res_tuned2 <- run(fold_features(pca_fit, pca_project,
                                tunable = list(n_pc = c(2, 3, 4), scale = c(TRUE, FALSE))))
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
res_tuned2$Custom_output$Parameters
#>   n_pc scale
#> 1    4 FALSE
```

#### Returning several things for `project()`

`fit()` can return as many elements as `project()` needs, with any
names: they are all given to `project()` in `fitted`, and kept in
`res$Custom_output` for the final model. Here the features are
standardized with the training means and SDs, grouped by k-means on
their correlation, and each group is summarized by the mean of its
standardized features: `project()` needs the means, the SDs and the
groups. k-means starts from random centres: `pipeML` gives each fold its
own random numbers drawn from the session, so call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
to get the same result again.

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

#### Using the outcome

Analyses that choose features with the outcome (differential expression,
univariate tests…) must take it from the argument `y` of `fit()`: a
factor with levels `"no"` and `"yes"` (`"yes"` = `positive_class`). Here
the `n` features with the largest t statistic between the classes are
kept; `project()` just takes these columns:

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

#### Survival

For survival, `y` is a
[`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) object
(time and event of the training samples); everything else is the same.
Here the `n` features with the smallest univariate Cox p-value are kept:

``` r

data_surv <- pipeML::data_example_survival
X_surv <- data_surv[, setdiff(colnames(data_surv), c("time", "status"))]
set.seed(123)
tr <- sample(nrow(X_surv), 120)

cox_folds <- fold_features(
  fit = function(x, y, n) {
    p <- apply(x, 2, function(v) summary(survival::coxph(y ~ v))$coefficients[1, "Pr(>|z|)"])
    keep <- names(sort(p))[seq_len(n)]
    list(features = x[, keep, drop = FALSE], keep = keep)
  },
  project = function(fitted, x) x[, fitted$keep, drop = FALSE],
  tunable = list(n = c(3, 5)))

res_surv <- train_models(features_train = X_surv[tr, ], time_var = data_surv$time[tr],
                         event_var = data_surv$status[tr], task_type = "survival",
                         k_folds = 3, n_rep = 1, custom_features = cox_folds)
```

#### Using the cohort

With several cohorts, give `batch_var` to
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md):
a `fit()` with an argument `cohort` receives the cohort of its training
samples, and a `project()` with an argument `cohort` receives the cohort
of the validation samples during the cross-validation (`NULL` for new
samples in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)).
Here each feature is centred on the mean of the sample’s cohort in the
training samples, or on the overall training mean for a cohort not seen
in training and for new samples. (For scaling and batch correction by
cohort, the built-in `scaling = "within_cohort"` or `"combat"` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
is simpler; this shows the mechanism.)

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

#### A second input needed only to learn: `sample_data`

If `fit()` needs data other than the features, with one entry per
sample, give it in `sample_data`, a named list: each element goes to the
argument of `fit()` with the same name, restricted to the samples
`fit()` receives. Vectors are matched by their names (or by position),
matrices and data frames by their row or column names. Here a quality
weight of each sample (for example its RNA integrity) is used to learn a
weighted PCA; new samples are then projected without needing their
weight:

``` r

quality <- stats::setNames(stats::runif(nrow(X), 0.5, 1), rownames(X))   # one value per sample

wpca_project <- function(fitted, x) {
  scores <- sweep(as.matrix(x), 2, fitted$center) %*% fitted$rotation
  colnames(scores) <- paste0("wPC", seq_len(ncol(scores)))
  scores
}
wpca_fit <- function(x, quality, n_pc = 2) {
  w <- stats::cov.wt(as.matrix(x), wt = quality / sum(quality))    # weighted mean and covariance
  fitted <- list(center = w$center, rotation = eigen(w$cov)$vectors[, seq_len(n_pc), drop = FALSE])
  c(list(features = wpca_project(fitted, x)), fitted)
}

res_wpca <- run(fold_features(wpca_fit, wpca_project, sample_data = list(quality = quality)))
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
```

`project()` never receives `sample_data`. If the second input is also
needed to build the features of new samples, it must be part of the
feature table instead (next example).

#### Two inputs needed for every sample

When the features come from two tables that are both needed for new
samples (for example gene expression and cell type proportions), give
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
one table with both, and split its columns inside `fit()` and
`project()` by their names. The test table of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
must have the same columns:

``` r

genes <- colnames(expression)        # first input
cells <- colnames(proportions)       # second input
X_both <- cbind(expression, proportions)

two_inputs <- fold_features(
  fit = function(x, n_pc = 5) {
    pca <- stats::prcomp(x[, genes], scale. = TRUE)                      # learned on the expression
    cell_mean <- colMeans(x[, cells])                                    # learned on the proportions
    list(features = cbind(pca$x[, 1:n_pc], sweep(as.matrix(x[, cells]), 2, cell_mean)),
         pca = pca, n_pc = n_pc, cell_mean = cell_mean)
  },
  project = function(fitted, x) {
    cbind(stats::predict(fitted$pca, x[, genes])[, 1:fitted$n_pc, drop = FALSE],
          sweep(as.matrix(x[, cells]), 2, fitted$cell_mean))
  })
```

#### Features built in the folds together with features computed per sample

Features computed one sample at a time (for example the cytolytic
activity of each sample, or TF activities computed sample by sample with
decoupleR) cannot leak and can be computed before the training. To use
them together with features built in the folds, put them as columns of
the input table and pass them through `fit()` and `project()` unchanged:

``` r

per_sample <- c("CYT", "IFNy")          # columns of the input computed sample by sample
pca_plus <- fold_features(
  fit = function(x, n_pc = 5) {
    pca <- stats::prcomp(x[, setdiff(colnames(x), per_sample)], scale. = TRUE)  # learned in the fold
    list(features = cbind(pca$x[, 1:n_pc], x[, per_sample]),                    # + the per-sample columns
         pca = pca, n_pc = n_pc)
  },
  project = function(fitted, x) {
    pcs <- stats::predict(fitted$pca, x[, setdiff(colnames(x), per_sample)])[, 1:fitted$n_pc, drop = FALSE]
    cbind(pcs, x[, per_sample, drop = FALSE])
  })
```

Don’t give such features as `covariates`: covariates are never removed
by feature selection and are not penalized by LASSO, RIDGE and GLMNET.

#### Adding scaling, feature selection or batch correction

The features built by your functions can be scaled, selected or
batch-corrected inside the folds by the arguments of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md);
nothing is needed in `fit()` and `project()`:

``` r

res_scaled <- run(fold_features(pca_fit, pca_project, fixed = list(n_pc = 3, scale = TRUE)),
                  scaling = "pooled", feature_selection = "auc")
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
#> [1] "PC1" "PC2" "PC3"
```

### Things to avoid

- **Scaling or batch-correcting the input on all the samples before
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)**
  (z-scores, [`scale()`](https://rdrr.io/r/base/scale.html), VST, ComBat
  of the whole cohort): the validation and test samples would shape the
  features. Use `scaling` of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (`"pooled"`, `"within_cohort"`, `"combat"`), which is learned inside
  the folds.
- **Learning in `project()`** (see Step 2).
- **Using the outcome without `y`**: never read the outcome from a
  global variable inside `fit()`.
- **Gene names**: `fit()` and `project()` receive the original column
  names (for example `HLA-A`); the features they build are given to the
  models with syntactic names
  ([`make.names()`](https://rdrr.io/r/base/make.names.html)).
- **Comparing features across folds**: features built in each fold are
  different objects (`NMF_1` or `ME3` of one fold is not that of another
  fold or of the final model); only `res$Custom_output` describes the
  final model’s features. For the same reason, the decision threshold
  (`threshold = "youden"`) and the calibration (`calibrate = TRUE`),
  learned on the predictions of the fold models, transfer less well to
  the final model when the features are unstable.

### What `pipeML` does for you

- runs `fit()`/`project()` in each fold, for each combination of tunable
  values, and for the final model;
- passes the outcome (`y`) and the cohort (`cohort`) when `fit()` asks
  for them;
- stops with the fold’s name and parameter values if `fit()` or
  `project()` fails, if `project()` does not return the columns of
  `fit()`, or if a feature is a copy of the outcome;
- builds the folds in parallel with the plan set with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  (random numbers from the session: call
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md));
- stores `project()` in the final model, so that
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) take raw
  samples.

## **Imputation, feature selection, scaling and batch correction inside the folds**

Feature selection, scaling, batch correction and imputation also learn
from the data, and must be learned inside each fold too.
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
does it with its arguments `scaling` (`"pooled"`; with several cohorts
and `batch_var`, `"within_cohort"` or `"combat"`), `feature_selection`
and `impute`, after your fold function.
[`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
gives the same steps as a fold construction function: it runs your fold
function (or keeps the features as they are), then learns imputation,
feature selection and scaling on the training samples of each fold and
applies them to its validation samples. The final model gets them
learned on all the training samples, in `res$Custom_output`:

``` r

res_proc <- train_models(features_train = X[train_idx, ],
                         target_var = y[train_idx],
                         task_type = "classification",
                         positive_class = "1",
                         methods = c("LASSO", "KNN"),
                         k_folds = 3,
                         n_rep = 1,
                         custom_features = with_fold_processing(scaling = "pooled",
                                                                feature_selection = "lasso"))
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
res_proc$Custom_output$Selected_features
#> [1] "Cl.thickness"    "Cell.size"       "Cell.shape"      "Marg.adhesion"  
#> [5] "Epith.c.size"    "Bare.nuclei"     "Bl.cromatin"     "Normal.nucleoli"
#> [9] "Mitoses"
# mean (center) and SD (scale) of each feature in the training samples, used to scale the test samples
cbind(center = res_proc$Custom_output$Scaling$center, scale = res_proc$Custom_output$Scaling$scale)
#>                   center    scale
#> Cl.thickness    4.434238 2.837171
#> Cell.size       3.240084 3.119446
#> Cell.shape      3.317328 3.057936
#> Marg.adhesion   2.885177 2.910335
#> Epith.c.size    3.254697 2.225248
#> Bare.nuclei     3.670146 3.707925
#> Bl.cromatin     3.486430 2.494203
#> Normal.nucleoli 2.939457 3.117384
#> Mitoses         1.668058 1.851281
```

[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
applies them to the test samples.
[`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md)
does it alone, for example to look at the features the model receives:

``` r

X_test_proc <- prepare_test_features(X[-train_idx, ], res_proc$Custom_output)
head(X_test_proc)
#>    Cl.thickness  Cell.size Cell.shape Marg.adhesion Epith.c.size Bare.nuclei
#> 1     0.1994106 -0.7181030 -0.7578077    -0.6477527    -0.563846  -0.7201187
#> 2     0.1994106  0.2436062  0.2232461     0.7266594     1.683094   1.7071148
#> 3    -0.5055170 -0.7181030 -0.7578077    -0.6477527    -0.563846  -0.4504261
#> 9    -0.8579809 -0.7181030 -0.7578077    -0.6477527    -0.563846  -0.7201187
#> 15    1.2568021  1.2053155  0.5502640     2.4446745     1.683094   1.4374222
#> 17   -0.1530532 -0.7181030 -0.7578077    -0.6477527    -0.563846  -0.7201187
#>    Bl.cromatin Normal.nucleoli    Mitoses
#> 1   -0.1950242      -0.6221425 -0.3608628
#> 2   -0.1950242      -0.3013607 -0.3608628
#> 3   -0.1950242      -0.6221425 -0.3608628
#> 9   -0.9968835      -0.6221425  1.7998033
#> 15   0.6068350       0.6609846  1.2596368
#> 17  -0.5959539      -0.6221425 -0.3608628
```

## **Advanced: writing the fold construction function by hand**

[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)
writes the fold construction function for you. You only need this
section to write one by hand (for example to reuse an existing one). A
fold construction function has the arguments `data`, `folds` and
`bestune` (do not rename them), plus your own parameters:

- `data`: the training features plus the outcome: a `target` column
  (`"no"`/`"yes"`) for classification, `time` and `event` columns for
  survival. Remove them before building the features and add them back
  to the tables you return.
- `folds`: named list with the training rows of each fold.
- `bestune`: `NULL` while building the folds; given for the final model.

**Fold mode** (`bestune = NULL`): for each fold, save
`Results/fold_<fold name>.rds` with `train_data` (training features plus
the outcome columns), `test_data` (validation features; plus
`time`/`event` for survival), `obs_test` (classification: the validation
outcome), `rowIndex` (validation rows) and `fold_name`. With tunable
parameters, the file holds a list with one such element per combination,
each with the combination in `params` (a one-row data frame).

**Final mode** (`bestune` given): return
`list(features of all the training samples plus the outcome, custom output, bestune)`;
with tunable parameters, read the selected values from `bestune` and
return them as a one-row data frame in third position.

The function is run in a new temporary working directory with an empty
`Results/` folder, so files it reads must be given with absolute paths.
Pass it as
`custom_features = list(build = <function>, fixed = list(...), tunable = list(...), test = <function(custom_output, test_data)>, cohort_arg = "<argument receiving the cohort>")`,
where `test` builds the features of new samples for
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html). Here is PCA
written this way:

``` r

prepare_pca_by_hand <- function(data, folds = NULL, bestune = NULL, n_pc = 3) {
  target <- data$target
  data$target <- NULL
  if (!is.null(bestune)) {
    pca <- stats::prcomp(data, center = TRUE, scale. = TRUE)
    features <- as.data.frame(pca$x[, seq_len(n_pc), drop = FALSE])
    return(list(cbind(features, target = target), list(pca = pca, n_pc = n_pc), bestune))
  }
  for (fold in names(folds)) {
    train_idx <- folds[[fold]]
    test_idx <- setdiff(seq_len(nrow(data)), train_idx)
    pca <- stats::prcomp(data[train_idx, ], center = TRUE, scale. = TRUE)
    saveRDS(list(train_data = cbind(as.data.frame(pca$x[, seq_len(n_pc), drop = FALSE]), target = target[train_idx]),
                 test_data = as.data.frame(stats::predict(pca, data[test_idx, ])[, seq_len(n_pc), drop = FALSE]),
                 obs_test = target[test_idx],
                 rowIndex = test_idx,
                 fold_name = fold),
            file.path("Results", paste0("fold_", fold, ".rds")))
  }
}

pca_test <- function(custom_output, test_data) {
  as.data.frame(stats::predict(custom_output$pca, test_data)[, seq_len(custom_output$n_pc), drop = FALSE])
}

res_hand <- train_models(features_train = X[train_idx, ],
                         target_var = y[train_idx],
                         task_type = "classification",
                         positive_class = "1",
                         methods = "LASSO",
                         k_folds = 3,
                         n_rep = 1,
                         custom_features = list(build = prepare_pca_by_hand,
                                                fixed = list(n_pc = 3),
                                                test = pca_test))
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
res_hand
#> pipeML model (classification)
#> Selected model: LASSO - trained on 479 samples and 3 features
#> Cross-validation AUROC (mean over 3 resamples): 0.995 (SD 0.001)
#> 1 models compared: see summary() and autoplot()
```
