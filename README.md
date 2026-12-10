
<!-- README.md is generated from README.Rmd. Please edit that file -->

# pipeML <img src="man/figures/logo.png" align="right" height="139" alt="pipeML logo" />

A flexible and modular machine learning framework designed to support
leakage-free model training through custom cross-validation fold
construction

<!-- badges: start -->

[![R-CMD-check](https://github.com/VeraPancaldiLab/pipeML/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/VeraPancaldiLab/pipeML/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/VeraPancaldiLab/pipeML/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/VeraPancaldiLab/pipeML/actions/workflows/pkgdown.yaml)
<!-- badges: end -->

## Installation

`pipeML` requires R 4.3.1 or later.

You can install the development version of `pipeML` from
[GitHub](https://github.com/), with the packages of all its models, with:

``` r
# install.packages("pak")
pak::pkg_install("VeraPancaldiLab/pipeML", dependencies = TRUE)
```

The packages of the models (e.g. `glmnet`, `ranger`, `xgboost`,
`censored` for survival) are suggested, not required:
`dependencies = TRUE` installs them. Without them, `train_models()`
skips the models whose package is missing, with a warning.

pipeML 0.99.0, the version submitted to Bioconductor, changed the
default models and hyperparameter grids, renamed the main functions and
no longer sets the random seed itself (see [NEWS](NEWS.md)), so results
can differ from those of the earlier GitHub versions. To reproduce an
analysis run with the GitHub version 1.0.0, install that version:

``` r
pak::pkg_install("VeraPancaldiLab/pipeML@v1.0.0")
```

## Description

`pipeML` is a flexible and leakage-aware machine learning framework for
R designed for predictive modeling in high-dimensional biological data.
The package integrates all key steps of the machine learning workflow —
model training and tuning, validation, model comparison, prediction, and
interpretation — into a single reproducible pipeline.

A key design goal of `pipeML` is to support fold-aware feature
construction, allowing features that depend on the dataset
(e.g. enrichment scores, correlation-based features, or network-derived
features) to be recomputed within each cross-validation fold. This
prevents information leakage and ensures reliable performance
estimation.

The framework is designed to integrate naturally with R/Bioconductor
workflows, making it particularly suitable for omics and biomedical
machine learning applications.

<p align="center">

<img src="man/figures/pipeML.svg?raw=true"/>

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

### Leakage-aware validation

- Custom cross-validation fold construction: features that depend on the
  dataset are recomputed within each fold
- Imputation, feature selection and scaling learned within each fold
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
- Model selection by AUROC, AUPRC, Brier score, log-loss, balanced
  accuracy, F1 or MCC (classification), or C-index (survival)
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

### Model interpretation

- SHAP values of the selected model, per sample and as global feature
  importance
- Permutation importance and partial dependence
- Performance visualization (ROC and precision-recall curves with
  bootstrap confidence bands, Kaplan-Meier curves by predicted risk
  group)

### Parallel computing

- Several cores, or any plan of the `future` framework (for example a
  computing cluster), with the same results as a sequential run

### Custom workflows

- Users can define custom fold construction functions
- The parameters of the feature construction can be tuned inside the
  cross-validation, like model hyperparameters
- These functions receive a `bestune` argument after tuning, to rebuild
  the features on the full training dataset for the final model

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
