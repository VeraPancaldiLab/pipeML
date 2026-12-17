# pipeML

`pipeML` is a modular framework for leakage-free machine learning on
omics data, for classification and survival tasks, as described in
[Hurtado and Pancaldi,
2026](https://doi.org/10.64898/2026.03.12.711429).

Many omics features are *global dataset features*: their computation
depends on the whole dataset (genes selected by differential expression,
pathway or transcription factor activity scores, principal components,
co-expression modules, batch-corrected profiles, cell-type groups from
deconvolution). Computed before the data are split, they let the
held-out samples influence the features the model is trained on. In
`pipeML`, each feature construction step is a *fold function* that
learns its parameters on the training samples of each cross-validation
fold and applies them to the held-out samples. Prebuilt fold functions
cover common omics analyses, their parameters can be tuned together with
the model hyperparameters, and you can write your own.

## Installation

Install the latest version of `pipeML` from GitHub, with the packages of
all its models:

``` r

# install.packages("pak")
pak::pkg_install("VeraPancaldiLab/pipeML", dependencies = TRUE)
```

The packages of the models (e.g. `glmnet`, `ranger`, `xgboost`,
`censored` for survival) are suggested, not required:
`dependencies = TRUE` installs them. Without them,
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
skips the models whose package is missing, with a warning (a model named
in `methods` whose package is missing stops with an error). You don’t
need to load any of them: `pipeML` loads them when needed.

On R 4.3, add `rsvd@1.0.5` to the same command: the latest `rsvd`,
needed by some of the suggested packages, requires R 4.4.

``` r

pak::pkg_install(c("VeraPancaldiLab/pipeML", "rsvd@1.0.5"), dependencies = TRUE)
```

## Core functions

Train and test:

- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md):
  train and tune models with repeated stratified k-fold (or
  leave-one-cohort-out) cross-validation, and select the best one.
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) work on its
  result.
- [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md):
  evaluate the selected model on a test set, each metric with its
  bootstrap confidence interval and the p-value of its chance level:
  AUROC, AUPRC, Brier score and log-loss, and the metrics at the
  decision threshold (classification), or C-index, integrated Brier
  score, time-dependent AUC and Brier score, and risk groups (survival).
- [`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
  and
  [`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md):
  ROC and precision-recall curves (classification); Kaplan-Meier curves
  by predicted risk group and time-dependent AUC (survival).

Compare and choose the models:

- [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md):
  cross-validation performance of every model compared with the selected
  one, and its chance level.
- [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md):
  every model on the test set.
- [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md):
  make another trained model the selected one.
- [`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md)
  and
  [`plot_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/plot_label_shuffle.md):
  the whole pipeline rerun on shuffled training labels (chance level).
- `train_models(baselines = )` and
  [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md):
  baseline models (clinical variables, a signature) compared with the
  main model on the same test samples.

Explain the model:

- [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
  and
  [`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md):
  SHAP values of the selected model (see the [SHAP
  article](https://verapancaldilab.github.io/pipeML/articles/a3_shap.md)).
- [`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
  and
  [`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md):
  importance of each feature, and the effect of a feature on the
  prediction.

Features built inside the folds:

- [`prepare_pca_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_pca_folds.md),
  [`prepare_nmf_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_nmf_folds.md),
  [`prepare_mofa_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_mofa_folds.md),
  [`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md),
  [`prepare_wtcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wtcna_folds.md),
  [`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md),
  [`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md),
  [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md),
  [`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md),
  [`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md),
  [`prepare_racing_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_racing_folds.md),
  [`prepare_multideconv_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_multideconv_folds.md),
  [`prepare_celltfusion_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_celltfusion_folds.md):
  prebuilt fold functions for omics data, given to
  `train_models(custom_features = )`.
- [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md):
  turn your own analysis into a fold function.

Several cohorts and fold processing:

- [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
  leave-one-dataset-out validation across cohorts in one call.
- [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
  and
  [`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md):
  imputation, feature selection and scaling learned inside each fold,
  and applied to new samples.

Classification and survival share the same options: choice of models and
grids, random search, stacked ensemble, decision threshold, clinical
covariates, imputation, scaling and feature selection inside the folds,
leaderboard, prediction with every model and permutation chance level
(calibration of the probabilities is for classification only).

Nothing is written to the working directory unless asked: the plots are
saved only in the folder given in `output_dir`. The fold files of custom
workflows are written to a temporary folder and removed once read.

## Which workflow should I use?

| Workflow | When to use it | Tutorial |
|----|----|----|
| **Standard** | Your features are fixed values per sample (e.g. clinical variables, cell-type proportions computed per sample). | Classification, Survival analysis |
| **Leave-One-Dataset-Out** | Your samples come from several cohorts and you want to test generalization across them. | Multi-cohort validation (LODO) |
| **Custom folds** | Your features are global dataset features, computed from several samples at once (e.g. differential expression, PCA, co-expression modules, gene set scores), so they must be learned inside each fold to avoid leakage. Use a prebuilt fold function or write your own; its parameters can be tuned. | Leakage-aware custom cross-validation, Prebuilt fold functions for omics data |

All workflows work for classification and survival tasks, and all of
them support prediction on a test set and SHAP values (see the [SHAP
article](https://verapancaldilab.github.io/pipeML/articles/a3_shap.md)).

## Tutorials

Step-by-step tutorials are available in the **Articles** section of the
navigation bar:

- **Classification** — train, tune and select classification models,
  predict on a test set, compare the models, shuffled labels, and the
  options of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
- **Survival analysis** — the same workflow for time-to-event outcomes,
  with risk groups and Kaplan-Meier curves
- **Interpreting models** — SHAP values, permutation importance and
  partial dependence
- **Multi-cohort validation** — leave-one-dataset-out validation across
  cohorts
- **Leakage-aware custom cross-validation** — recompute sample-dependent
  features inside each fold, with or without tunable parameters, and
  write your own fold function
- **Prebuilt fold functions for omics data** — the prebuilt fold
  functions: method and an example for each
- **Baselines comparisons** — comparison of the model with clinical
  variables or published signatures

## Citation

If you use `pipeML` in a scientific publication, please cite:

> Hurtado, M., & Pancaldi, V. (2026). *A new pipeline for
> cross-validation fold-aware machine learning prediction of clinical
> outcomes addresses hidden data-leakage in omics based ‘predictors’.*
> bioRxiv. <https://doi.org/10.64898/2026.03.12.711429>

`pipeML` is built on top of `caret`, `tidymodels`, `parsnip` and
`censored`; please also cite the packages of the algorithms you use.
