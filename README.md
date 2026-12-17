
<!-- README.md is generated from README.Rmd. Please edit that file -->

# pipeML <img src="man/figures/logo.png" align="right" height="139" alt="pipeML logo" />

A modular framework for leakage-free machine learning on omics data

<!-- badges: start -->

[![R-CMD-check](https://github.com/VeraPancaldiLab/pipeML/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/VeraPancaldiLab/pipeML/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/VeraPancaldiLab/pipeML/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/VeraPancaldiLab/pipeML/actions/workflows/pkgdown.yaml)
<!-- badges: end -->

## Installation

`pipeML` requires R 4.3.1 or later.

You can install the latest version of `pipeML` from
[GitHub](https://github.com/), with the packages of all its models,
with:

``` r
# install.packages("pak")
pak::pkg_install("VeraPancaldiLab/pipeML", dependencies = TRUE)
```

The packages of the models (e.g. `glmnet`, `ranger`, `xgboost`,
`censored` for survival) are suggested, not required:
`dependencies = TRUE` installs them. Without them, `train_models()`
skips the models whose package is missing, with a warning.

On R 4.3, add `rsvd@1.0.5` to the same command: the latest `rsvd`,
needed by some of the suggested packages, requires R 4.4.

``` r
pak::pkg_install(c("VeraPancaldiLab/pipeML", "rsvd@1.0.5"), dependencies = TRUE)
```

## Description

`pipeML` is an R package for leakage-free machine learning on omics
data, for classification and survival outcomes.

Many omics features are *global dataset features*: their computation
depends on the whole dataset. Examples are genes selected by
differential expression, pathway or transcription factor activity
scores, principal components, co-expression modules, batch-corrected
profiles and cell-type groups from deconvolution. When these features
are computed before the data are split, the held-out samples influence
the features the model is trained on, and the performance estimates are
too optimistic.

In `pipeML`, each feature construction step is a *fold function*: it
learns its parameters on the training samples of each cross-validation
fold and applies them to the held-out samples. `pipeML` provides
prebuilt fold functions for common omics analyses, and their parameters
can be tuned together with the model hyperparameters. The framework is
modular: you can write a fold function for your own analysis, and new
omics methods can be added without changing the rest of the pipeline.

`pipeML` covers the whole workflow (model training and tuning,
validation, model comparison, prediction and interpretation) and
integrates with R/Bioconductor workflows.

<p align="center">

<img src="man/figures/MLpipeline.png?raw=true"/>

</p>

<p align="center">

<i> Figure 1. General structure of the `pipeML` machine learning
pipeline. </i>

</p>

## Key Features

### End-to-end ML workflow

- Integrated pipeline for model training and tuning, validation, model
  comparison, prediction, and interpretation
- Classification and survival outcomes, with the same options

### Leakage-free feature construction

- Global dataset features learned on the training samples of each fold
  and applied to the held-out samples
- Prebuilt fold functions for omics data:
  - Dimensionality reduction: PCA, NMF, MOFA
  - Co-expression networks: WGCNA, WTCNA
  - Gene set scoring: GSVA, ssGSEA, z-score, PLAGE (MSigDB Hallmark,
    KEGG, REACTOME, PROGENy or your own gene sets)
  - Differential expression, with over-representation analysis or GSEA
  - Differentially active transcription factors
  - Mechanistic modeling: COSMOS and MOON
  - Tumor microenvironment features: easier, RaCInG, multideconv,
    CellTFusion
- Parameters of the feature construction tuned together with the model
  hyperparameters
- Imputation, feature selection, scaling and batch-effect correction
  (ComBat) learned within each fold
- Clinical covariates kept as predictors (and not penalized in the
  regularized models)

### Flexible model evaluation

- Repeated stratified k-fold cross-validation, stratified by cohort when
  the cohort of each sample is given
- Leave-one-cohort-out cross-validation, and outer leave-one-dataset-out
  (LODO) evaluation for cross-cohort generalization
- Test-set performance with bootstrap confidence intervals and a
  permutation chance level

### Hyperparameter tuning and model selection

- Grid or random search, with the same hyperparameter combinations in
  every fold
- Model selection by AUROC, AUPRC, Brier score or log-loss
  (classification), or C-index (survival)
- Stacked ensemble of the trained models
- Leaderboard comparing every model with the selected one (corrected
  resampled t-test), prediction of the test set with every model, and
  choice of another model

### Decision rules

- Decision threshold chosen on the out-of-fold predictions (Youden,
  target sensitivity or specificity), and probability calibration
  (classification)
- Low-risk and high-risk groups with hazard ratio and log-rank test,
  time-dependent AUC and Brier score (survival)

### Model checks

- The whole pipeline rerun on shuffled training labels, to see the
  performance reached by chance
- Baseline models (for example clinical variables or a published
  signature) trained with the same folds and compared with the main
  model on the same test samples

### Model interpretation

- [SHAP
  values](https://VeraPancaldiLab.github.io/pipeML/articles/a3_shap.html)
  of the selected model, per sample and as global feature
  importance
- Permutation importance and partial dependence
- Performance visualization (ROC and precision-recall curves with
  bootstrap confidence bands, Kaplan-Meier curves by predicted risk
  group)

### Parallel computing

- Several cores, or any plan of the `future` framework (for example a
  computing cluster), with the same results as a sequential run

### Custom fold functions

- Write a fold function for your own analysis with `fold_features()`: a
  `fit` function learned on the training samples of a fold, and a
  `project` function that builds the features of the other samples
- Its parameters can be tuned inside the cross-validation, like model
  hyperparameters
- The final model is trained on the features rebuilt on all training
  samples, and the same steps are applied to new data

## Supported Machine Learning Methods

### Classification algorithms:

For classification tasks, we implemented a diverse set of classification
algorithms that are benchmarked on the fly making extensive use of the R
package `caret`. Any other `caret` model can be added.

- Bagged classification trees
- Random forests (`randomForest` and `ranger`)
- C5.0 decision trees
- Regularized logistic regression (elastic net)
- k-nearest neighbors (KNN)
- Classification and regression trees (CART)
- Lasso regression
- Ridge regression
- Support vector machines with linear and radial kernels
- Extreme Gradient Boosting (XGBoost)
- Nearest shrunken centroids (PAM)
- Sparse partial least squares discriminant analysis (sPLS-DA)
- Shrinkage discriminant analysis
- Naive Bayes

### Survival algorithms:

For time-to-event outcomes, `pipeML` implements a unified survival
modeling framework based on the `parsnip` and `workflows` ecosystems,
enabling consistent training, hyperparameter tuning, and evaluation
across multiple survival model families.

- Cox proportional hazards model
- Elastic net–regularized Cox regression
- Parametric accelerated failure time (AFT) models
- Conditional inference survival trees
- Bagged CART survival models
- Oblique random survival forests

## General usage

Below are basic examples showing how to use `pipeML`. For detailed
tutorials, see [Get
started](https://VeraPancaldiLab.github.io/pipeML/articles/pipeML.html)
and the
[Articles](https://VeraPancaldiLab.github.io/pipeML/articles/index.html).

Nothing is written to the working directory unless asked: the plots are
saved only in the folder given in `output_dir`. The fold files of custom
workflows are written to a temporary folder and removed once read.

``` r
library(pipeML)

data <- data_example_classification
X <- data[, setdiff(colnames(data), "target")]
y <- data$target

set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
X_train <- X[train_idx, ]
X_test <- X[-train_idx, ]
y_train <- y[train_idx]
y_test <- y[-train_idx]
```

### Training models

pipeML draws the folds and the random parts of the models from the
random numbers of the R session: call `set.seed()` first to reproduce
the results.

``` r
set.seed(123)
res <- train_models(features_train = X_train, 
                    target_var = y_train,
                    task_type = "classification",
                    positive_class = "1",
                    metric = "AUROC",
                    k_folds = 5,
                    n_rep = 10,
                    ncores = 2)
res               # selected model and its cross-validation performance
summary(res)      # cross-validation performance of every model
ggplot2::autoplot(res)
```

### Comparing the models

``` r
compute_leaderboard(res)
```

### Predicting on new data

``` r
pred <- compute_prediction(model = res,
                           test_data = X_test,
                           target_var = y_test)
pred$Performance                # AUROC, AUPRC, Brier, log-loss, with 95% CI, baseline and p-value against chance
plot_classification_performance(pred)$ROC
```

### Building features inside the folds

Here the principal components are learned on the training samples of
each fold, and the number of components is tuned with the model
hyperparameters. `compute_prediction()` projects the test samples on the
components learned on all training samples.

``` r
res_pca <- train_models(features_train = X_train,
                        target_var = y_train,
                        task_type = "classification",
                        positive_class = "1",
                        custom_features = prepare_pca_folds(tunable = list(n_components = c(2, 4))))
pred_pca <- compute_prediction(model = res_pca, test_data = X_test, target_var = y_test)
```

### Explaining the model

``` r
shap <- compute_shap_values(model_trained = res)
plot_shap_summary(shap)
```

## Issues

If you encounter any problems or have questions about the package, we
encourage you to open an issue
[here](https://github.com/VeraPancaldiLab/pipeML/issues). We’ll do our
best to assist you!

## Authors

`pipeML` was developed by [Marcelo
Hurtado](https://github.com/mhurtado13) in supervision of [Vera
Pancaldi](https://github.com/VeraPancaldi) and is part of the
[Pancaldi](https://github.com/VeraPancaldiLab) team. Currently, Marcelo
is the primary maintainer of this package.

## Citing pipeML

If you use `pipeML` in a scientific publication, please cite:

> Hurtado, M., & Pancaldi, V. (2026). *A new pipeline for
> cross-validation fold-aware machine learning prediction of clinical
> outcomes addresses hidden data-leakage in omics based ‘predictors’.*
> bioRxiv. <https://doi.org/10.64898/2026.03.12.711429>
