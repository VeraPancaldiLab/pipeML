# pipeML — Developer Context for Claude

## Package Overview

**pipeML** is an R package providing a modular, leakage-free machine
learning framework with fold-aware feature recomputation. Its core
innovation is custom cross-validation fold construction that allows
features depending on dataset context (enrichment scores, correlations,
network features) to be independently recomputed within each CV fold,
preventing information leakage.

- **Version:** 0.0.3 (user’s decision, 2026-12-11: not submitting to
  Bioconductor yet, so not 0.99.0; NEWS.md heading `pipeML 0.0.3`).
  Tags: `v0.0.1` = 2025-05-07 version, `v0.0.2` = commit 7f41fe2 (last
  code before the model registry, stacking, renamed functions, …; kept
  so old analyses can be reproduced), `v0.0.3` = this version, released
  on GitHub. The tags `v1.0.0` and `v0.99.0`, created on 2026-12-11,
  were deleted the same day. Use 0.99.z only when actually submitting to
  Bioconductor.
- **License:** GPL \>= 3
- **R requirement:** \>= 4.3.1 (README); DESCRIPTION says `R (>= 4.3)`
- **GitHub:** <https://github.com/VeraPancaldiLab/pipeML>
- **Website:** <https://verapancaldilab.github.io/pipeML>
- **Authors:** Marcelo Hurtado (aut, cre), Vera Pancaldi (aut)
- **Target domain:** Biomedical/omics high-dimensional machine learning

------------------------------------------------------------------------

## Repository Structure

    R/
      pipeML-package.R       # Package metadata & namespace declarations
      data.R                 # Documentation for bundled example datasets
      globals.R              # utils::globalVariables()
      training.R             # train_models() (entry point), add_test_features(), check_search()
      classification_cv.R    # compute_k_fold_CV(), compute_custom_k_fold_CV(), calculate_cv_metrics(), get_tune_grid()
      model_registry.R       # ml_model_registry(), select_ml_models(), model_grid() (models and grids, added 2026-12-07)
      stacking.R             # build_stacked_model() and the caret definition of the ensemble (added 2026-12-07)
      cv_summary.R           # compute_cv_AUC(), plot_cv_metric(), aggregate_results(), compute_cv_CINDEX()
      metrics.R              # AUROC/AUPRC/threshold metrics, curve grids, bootstrap_auc()
      prediction.R           # compute_prediction(), get_curves()
      folds.R                # cohort-stratified and leave-one-cohort-out folds
      shap.R                 # compute_shap_values()
      utils.R                # ensure_caret/censored, xgbtree_model(), caret_train(), check_numeric_features()
      survival_cv.R          # survival CV, grids and final training
      survival_evaluation.R  # Kaplan-Meier plot, survival prediction, C-index CI
      deprecated.R           # old function names (deprecated aliases, 2026-12-07)
      lodo.R                 # Outer LODO, fold wrapper (feature selection + scaling), permutation chance level (added 2026-12-07)
      model_checks.R         # compute_label_shuffle(), plot_label_shuffle(), plot_baselines(), baseline training/comparison (added 2026-12-13)
    vignettes/
      pipeML.Rmd             # "Get started" landing page (intro, install, workflow chooser, citation)
      a1_classification.Rmd  # Articles, one per topic (same layout as multideconv)
      a2_survival.Rmd
      a3_shap.Rmd
      a4_lodo.Rmd
      a5_custom_folds.Rmd
      a6_omics_folds.Rmd
      a7_model_checks.Rmd    # shuffled labels and baselines (added 2026-12-13)
      figures/               # Static figure of a3's survival SHAP section (the other figures are drawn by evaluated chunks since 2026-12-09)
    data/                    # Bundled example datasets (.rda)
    man/                     # Auto-generated Roxygen docs (never edit manually)
    docs/                    # pkgdown website output (gitignored)
    inst/
      create_hex_logo.R      # Hex sticker generation
    .github/workflows/
      R-CMD-check.yaml       # CI: R package checks across OS/R versions
      pkgdown.yaml           # CI: Build and deploy pkgdown site
    DESCRIPTION              # Package metadata & dependencies
    NAMESPACE                # Exported functions (managed by Roxygen)
    _pkgdown.yml             # pkgdown website configuration
    pipeML.Rproj             # RStudio project config

------------------------------------------------------------------------

## Exported Functions (15 since 2026-12-10, plus 5 deprecated aliases and the `pipeml_fit` S3 methods)

`machine_learning.R` (~5,900 lines) was split by topic on 2026-12-07
without changing any line. On 2026-12-09 the API was simplified at the
user’s request (“i dont want functions to have lot of arguments”; plan
A-E approved, the optional merge of
`methods`/`custom_models`/`tune_grids` not done) and survival was given
the same options as classification: - **Deprecated, exported**
(`R/deprecated.R`):
[`compute_features.training.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md),
[`compute_features.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md),
[`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
(user: “i want always to be two separated functions”),
[`compute_LODO.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md),
[`compute_permutation_auroc()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md).
[`name_args()`](https://verapancaldilab.github.io/pipeML/reference/name_args.md)
names positional arguments with the old argument order,
[`translate_old_args()`](https://verapancaldilab.github.io/pipeML/reference/name_args.md)
translates the old arguments (`trait.positive`, `LODO`,
`return`/`file_name`, the fold arguments -\> `custom_features`,
`search`/`tune_length` -\> `random_search`,
`threshold`/`threshold_target`, …; `seed` -\>
[`with_old_seed()`](https://verapancaldilab.github.io/pipeML/reference/name_args.md),
`preprocess` and `max_runtime_mins` ignored with a warning). The paper
scripts and the pipeML MCP server still use the old names. - **Removed
arguments**: `seed`, `preprocess`, `trait.positive`, `file.name`,
`task_type` everywhere but
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(inferred by
[`unwrap_pipeml_fit()`](https://verapancaldilab.github.io/pipeML/reference/unwrap_pipeml_fit.md)),
`LODO` (implied by `batch_var`), `return`/`file_name`/`width`/`height`
(`output_dir = NULL` saves nothing), `constant_sd`, `n_groups` of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
`build_features` (the stored test function is always applied),
`max_runtime_mins` (user’s decision, 2026-12-09), SummarizedExperiment
input (user: “i just want as input a table”; `se_input()`/`se_column()`
deleted, dropped from Suggests). - **Merged**: `custom_features` = a
fold function or `list(build, test, fixed, tunable, cohort_arg)`
([`parse_custom_features()`](https://verapancaldilab.github.io/pipeML/reference/parse_custom_features.md)
in `R/lodo.R`); `random_search` = number of combinations
([`check_search()`](https://verapancaldilab.github.io/pipeML/reference/check_search.md)
returns the internal `search`/`tune_length`); `threshold` = 0.5,
`"youden"`, `c(sensitivity = x)`, `c(specificity = x)` (classification)
or `"median"`, `"logrank"`, a risk score (survival). - `positive_class`
is stored in every classification model (`$Positive_class`): since
2026-12-10 (user’s request)
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
and
[`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
have no `positive_class`, and
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
accepts only a `pipeml_fit` (not `res$Model`; internal callers pass
`select_model(res, m)`). Model names in `methods`, `tune_grids` and
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
are matched in any case
([`canonical_model_names()`](https://verapancaldilab.github.io/pipeML/reference/canonical_model_names.md));
the default grid sizes are listed in
[`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
Details. - Vignettes updated 2026-12-10 for these changes (no deprecated
function explained; a1 documents `res$Model` resample/results/pred and
the per-sample vector check, a4 the arguments of
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)). -
2026-12-10 (user’s decisions):
`train_models(scaling = "none", feature_selection = "none")` (passed to
[`setup_covariates()`](https://verapancaldilab.github.io/pipeML/reference/setup_covariates.md)
-\>
[`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md);
`"within_cohort"` needs `batch_var`);
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
lost `n_features` (fixed 20, also removed from
[`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)),
`held_out` and `all_models` (always every model: `Performance` one row
per cohort x model, `Model_predictions` always returned; the deprecated
[`compute_LODO.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
rebuilds the old output, filtering `held_out` and the selected rows).
`train_models(scaling)` stays `"none"` (user’s decision, 2026-12-10,
after being told that any scaling sends classification to the sequential
custom-fold path and puts SHAP on z-scores; documented in
`@param scaling`;
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)/[`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
default `"pooled"`). `covariates` stays a vector of column names (user
chose this; documented why: covariates are predictors in the feature
table, the vector arguments are not). -
[`get_curves()`](https://verapancaldilab.github.io/pipeML/reference/get_curves.md)
is internal. Plots (2026-12-10, user:
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
was too generic and also served survival):
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
(ROC/PR, `R/model_selection.R`) and
`plot_survival_performance(x, models, cohort, n_groups, threshold, output_dir)`
(`R/survival_evaluation.R`, returns `list(KM, AUC)`; `KM` = `km_plot`,
or a named list of them with several predictions; a model whose groups
cannot be formed gets `NULL` with a warning). Both take
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
or
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
output (internal
[`prediction_list()`](https://verapancaldilab.github.io/pipeML/reference/prediction_list.md))
and stop with a pointer to the other for the wrong task. Observed
time/event come from `$Risk_group`. The old Kaplan-Meier body is the
internal `plot_km_risk_groups(df_test, prediction, ..., file)`, also
called by `compute_prediction(output_dir = )`. Old calls
`plot_survival_performance(df_test =, prediction =)` no longer work.

| Function | Purpose |
|----|----|
| [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md) | Train and tune the models with repeated k-fold (or leave-one-cohort-out) CV, classification or survival |
| [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md) | Test-set evaluation, same layout for both tasks since 2026-12-10 (user’s request): `Performance` (Metric/Estimate/Lower/Upper/Baseline; classification AUROC, AUPRC, Brier, LogLoss, Brier/LogLoss CIs from [`bootstrap_scores()`](https://verapancaldilab.github.io/pipeML/reference/bootstrap_scores.md) drawn after [`threshold_metrics()`](https://verapancaldilab.github.io/pipeML/reference/threshold_metrics.md); survival CINDEX, IBS with baseline = `ibs_reference`), `Predictions` (classification `no`, `yes`, `group`, `observed`; survival `risk`, `group`, `time`, `event`; rownames = samples), `Threshold_metrics` (classification long table incl. F1 and MCC; survival [`risk_group_metrics()`](https://verapancaldilab.github.io/pipeML/reference/risk_group_metrics.md) one row), `Chance_pvalue`, plus `Confusion` (classification) / `Time_metrics` (survival: Time, AUC(+CI), Brier(+CI)). Internal `metric_ci(pred, metric)` reads a Performance row; [`prediction_list()`](https://verapancaldilab.github.io/pipeML/reference/prediction_list.md) detects a compute_prediction() output by `$Threshold_metrics`, survival by `$Time_metrics`; `plot_km_risk_groups(prediction, ...)` (no `df_test`) reads `Predictions`. Old: `Chance_pvalue` (permutation p-value of the AUROC/C-index, always 1000 permutations, drawn after the bootstraps; the chance band was removed from every output on 2026-12-10, user’s decision: two intervals next to the AUROC CI confused). `Metrics` (curve points) and `Curve_bands` are attributes `"metrics"`/`"curve_bands"` since 2026-12-10, read by [`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md). [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md) columns since 2026-12-10: `Model`, `Mean_<metric>`, `SD_<metric>`, `Difference_pvalue` (`Difference` removed, user’s decision), `Chance_pvalue` (= max-T adjusted p of the OOF AUROC/C-index); [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)/[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md) ([`prediction_summary()`](https://verapancaldilab.github.io/pipeML/reference/prediction_summary.md)) also give only `Chance_pvalue` (max-T adjusted; `Permutation_p`/`Permutation_p_adjusted` removed 2026-12-10). Since 2026-12-10 (user’s decision) `n_perm` is not an argument of any exported function: [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md) calls the internal `evaluate_test_set(..., n_perm = 1000)`; [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md), [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md) and the deprecated [`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md) call `evaluate_test_set(n_perm = 0)` and compute the chance level of all models together (`prediction_summary(n_perm = 1000)`); [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md) uses 1000 |

[`compute_permutation_chance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_chance.md)
is internal since 2026-12-10 (user’s decision: its chance level is
returned by
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md),
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md),
[`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md));
the deprecated
[`compute_permutation_auroc()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
still calls it. \|
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md),
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md),
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
\| Every model on the test set; switch the selected model; ROC/PR curves
(survival: time-dependent AUC) \| \|
[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md),
[`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md)
\| SHAP values of the final model on its training samples; beeswarm \|
\|
[`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md),
[`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md)
\| Drop in AUROC (C-index) when a feature is shuffled; partial
dependence \| \|
[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
\| Survival only: Kaplan-Meier curves by predicted risk group (`$KM`, a
`km_plot`: `$plot` and `$table`; `n_groups`, `threshold`) and
time-dependent AUC (`$AUC`) \| \|
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
\| Outer leave-one-dataset-out loop, classification and survival
(`time_var`/`event_var`) \| \|
[`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md),
[`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md)
\| Feature selection and scaling (and covariates, imputation) learned
inside each fold; applied to new samples \| \|
[`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
\| Difference with the selected model (corrected resampled t-test) and
permutation chance level of the out-of-fold AUROC/C-index (not
`compare_models()`, which caret exports) \|

Survival models of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
use caret’s element names since 2026-12-10 (user: “if they correspond to
the same, they should have the same name”): `finalModel` (was
`Model_object`), `resample` (was `Resample_matrix`; one row per
resample, `CINDEX`, `Resample`), `results` (`Results_folds`), `pred`
(`Prediction_folds`), set by
[`survival_model_fields()`](https://verapancaldilab.github.io/pipeML/reference/survival_model_fields.md)
(`R/survival_cv.R`) right after
[`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md)
(whose internal names, shared with classification’s
[`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md),
are unchanged) and in
[`build_stacked_survival()`](https://verapancaldilab.github.io/pipeML/reference/build_stacked_survival.md).
[`oof_rows()`](https://verapancaldilab.github.io/pipeML/reference/oof_rows.md)
reads `$pred` for both tasks. Classification `$resample` keeps its
`Resample` column since 2026-12-10
([`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
used to drop it). Since 2026-12-10 (user’s decision) `$results` has
`Mean_<metric>`/`SD_<metric>` per hyperparameter combination in both
tasks (classification built at the end of
[`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
from one value per resample; tuning still reads the internal mean
columns; Accuracy dropped there), and `$pred` holds only the
predictions: classification `Resample`, `yes`, `rowIndex`,
hyperparameters (the per-row curve columns Sensitivity/…/MCC, AUROC,
AUPRC are dropped at return), survival `risk` (was `predictions`),
`Resample`, `rowIndex`, hyperparameters (`c_index`, `model` dropped).
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
already stops when `task_type` is not given (`length(task_type) != 1`).
P-value columns are named `*_pvalue` since 2026-12-10 (`Chance_pvalue`,
`Difference_pvalue`, `Logrank_pvalue`). `compute_lodo()$Performance` =
`Cohort` + the columns of `compute_prediction_models()$Summary` (user:
“dont put new names if they refer to the same”), both built by
[`prediction_summary()`](https://verapancaldilab.github.io/pipeML/reference/prediction_summary.md):
`Model`, `Selected`, `CV_<metric>` (from `res$CV_metrics`; was
`Inner_AUROC`/`Inner_CINDEX` in LODO), `Test_<metric>` +
`_lower`/`_upper` (was bare `AUROC`/`CINDEX` in LODO; LODO now also has
AUPRC/IBS), `Chance_pvalue`, `Threshold`,
`Test_Sensitivity`/`Test_Specificity` (survival `Test_HR`,
`Test_Logrank_pvalue`), `N_features`, `Prediction_SD` (now also in
Summary; `Algorithm` removed, user’s decision).

[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
returns a `pipeml_fit` (since 2026-12-08, `R/pipeml_fit.R`): the same
named list, with `class = c("pipeml_fit", "list")` and attributes
`task_type` and `metric` (attributes, not elements, so the list is
unchanged). Methods: [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) (classification
`CV_metrics`; survival `CV_metrics` too), `predict(object, newdata)`
(applies `Test_features`, then `get_model_predictor()$pred_fun`:
probability of `yes` / risk score) and `autoplot()`
([`plot_cv_metric()`](https://verapancaldilab.github.io/pipeML/reference/plot_cv_metric.md),
[`ggplot2::autoplot`](https://ggplot2.tidyverse.org/reference/autoplot.html)
imported, not re-exported). Internal
[`selected_model_name()`](https://verapancaldilab.github.io/pipeML/reference/selected_model_name.md)
reads the selected model from the tables it was chosen from
(`CV_metrics$model[1]`, sorted by the selection metric);
[`unwrap_pipeml_fit()`](https://verapancaldilab.github.io/pipeML/reference/unwrap_pipeml_fit.md)
is called first in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md),
[`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
and
[`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md),
so they accept `res` or `res$Model`. Don’t detect the output of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
by its elements: for survival both `res` and `res$Model` are plain
lists.
[`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
takes the selected model from `selected_model_name(res)` (since
2026-12-09; before,
[`identical()`](https://rdrr.io/r/base/identical.html) matching after
removing `$Test_features`).

------------------------------------------------------------------------

[`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md),
[`plot_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/plot_label_shuffle.md)
and
[`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
are exported since 2026-12-13 (see “Shuffled labels and baselines”).

## Supported ML Algorithms

**Classification (16, via caret;
[`ml_model_registry()`](https://verapancaldilab.github.io/pipeML/reference/ml_model_registry.md)
in `R/model_registry.R`):** `BAG` (`treebag`), `RF` (`rf`), `C50`,
`GLMNET`, `KNN`, `CART` (`rpart`), `LASSO` and `RIDGE` (both `glmnet`
with fixed `alpha`), `SVM_radial`, `SVM_linear`, `XGboost` (`xgbTree`),
then (added 2026-12-07) `RANGER` (`ranger`), `PAM` (`pam`, pamr),
`SPLSDA` (`spls`), `SDA` (`sda`), `NAIVE_BAYES` (`naive_bayes`,
naivebayes). The registry keeps the original 11 first, in their old
order (models are trained in registry order, so the RNG stream of the
first 11 is unchanged). - All 16 run by default (user’s choice,
2026-12-07). `methods` (built-in names), `custom_models` (named list: a
caret method name, tuned on caret’s default grid with `len = 3` computed
once on the training data, or `list(method, grid)`) and `tune_grids`
(named list of data frames) choose models and grids
([`select_ml_models()`](https://verapancaldilab.github.io/pipeML/reference/select_ml_models.md)).
With `methods = NULL`, models whose packages are missing are skipped
with a warning; models named in `methods` or `custom_models` stop with
an error (never skipped silently, the tidymodels pitfall). - The
hyperparameter names passed to
[`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
are the columns of each model’s grid
(`hyperparams <- lapply(grids, names)`; treebag’s grid is
`parameter = "none"`, dropped when there are tunable fold arguments, as
before). - Stacked ensemble (`stacking = TRUE`, default `FALSE`,
`R/stacking.R`): non-negative ridge logistic regression (`glmnet`,
`alpha = 0`, `lambda = 0.001`, `lower.limits = 0`) on the out-of-fold
`yes` of each base model at its `bestTune`
(`semi_join(pred, bestTune)`). CV estimate: for each resample, meta
trained on the OOF predictions of the other samples of the same repeat
(`.RepN` suffix; other fold names = one repeat), then
[`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
on those predictions; slightly optimistic, as H2O. Final meta on OOF
averaged over repeats. Returned as a caret `train` object
(`method = "stack"`, custom caret model
[`stack_model_info()`](https://verapancaldilab.github.io/pipeML/reference/stack_model_info.md),
base models and meta passed through `caret::train(...)` and `$dots`
removed), so
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
SHAP and the plots work; weights in `$Stack_weights`. Skipped with a
warning with tunable fold arguments (models may have different
features), \< 2 base models, or constant predictions. With custom folds
`Custom_output` of STACK = that of its first base model.

**Survival (6 active, via tidymodels/parsnip/censored; `model_list` in
[`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md)):**
`cox_ph_survival` (Cox PH), `proportional_hazards_glmnet` (elastic-net
Cox), `survreg_flexsurv` (parametric AFT), `decision_tree_partykit`
(conditional inference tree), `bag_tree_rpart` (bagged CART),
`rand_forest_aorsf` (oblique random survival forest).
`rand_forest_partykit` and `boost_tree_mboost` were commented out of
`model_list` and their unreachable code was removed on 2026-12-10
(dead-code cleanup).

------------------------------------------------------------------------

## Key Dependencies

**Imports (must be installed):** `caret`, `doFuture`, `foreach`,
`future`, `dplyr`, `tidyr`, `tibble`, `purrr (>= 1.0.2)`, `ggplot2`,
`survival`, `kernelshap`, `dials`, `parsnip`, `rsample`, `workflows`,
`withr`, `yardstick`, `grDevices`, `grid`, `stats`. Removed on
2026-12-10 (user asked to drop unneeded dependencies): `reshape2` (only
an unused `@import`) and `tune` (only for the `tune()` placeholder,
which parsnip re-exports: `@importFrom parsnip tune`).

**Suggests (optional, needed for specific algorithms):**
`testthat (>= 3.0.0)`, `knitr`, `rmarkdown`, the model packages (`C50`,
`randomForest`, `glmnet`, `xgboost`, `kernlab`, `ranger`, `pamr`,
`spls`, `sda`, `naivebayes`; survival `censored`, `flexsurv`, `aorsf`,
`partykit`, `ipred`, `rpart`), `Boruta` (feature selection), `WGCNA` and
`doParallel` (example fold functions of `a5_custom_folds.Rmd`),
`shapviz` (a3). Removed on 2026-12-10 (unused): `tidyverse`,
`tidymodels`, `cowplot`, `recipes`, `coin`. Because the model packages
are suggested, the install instructions (README, `pipeML.Rmd`) use
`pak::pkg_install(..., dependencies = TRUE)`; the GitHub PAT step was
removed from `pipeML.Rmd` (it was for the GitHub-only dependencies, gone
since 2026-12-08).

**R version (R \>= 4.3.1, R 4.3.0 not tested):** rsvd 1.0.6 (CRAN,
2026-11-02) requires R \>= 4.4 and is needed by GSVA (BiocSingular) and
multideconv/CellTFusion (ADImpute): on R 4.3 the README and Get started
tell users to add `"rsvd@1.0.5"` to the
[`pak::pkg_install()`](https://pak.r-lib.org/reference/pkg_install.html)
call (user kept R 4.3 on 2026-12-11; requiring R 4.3.3 would not help,
and patchlevel != 0 in DESCRIPTION warns). DESCRIPTION must keep
`R (>= 4.3)`: R CMD check warns “Dependence on R version ‘4.3.1’ not
with patchlevel 0” and CI fails on warnings, so 4.3.1 is stated in the
README only. verified on 2026-10-19 by installing with pak into empty
libraries on R 4.3.1 and 4.3.3 and running R CMD check with all tests.
Don’t add a dependency that pulls in `car` (e.g. `survminer`, `ggpubr`,
`rstatix`, `matlib`): `car -> pbkrtest -> doBy -> Deriv` needs R \>= 4.5
(`Deriv` 4.3.5 declares it; 4.3.0 declares nothing but does not compile
on R \< 4.5), and `car -> quantreg -> MatrixModels` needs Matrix \>=
1.6-0 (R 4.3.0/4.3.1 ship 1.5-4.1). For this reason
[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
draws the Kaplan-Meier plot with ggplot2 + grid since 2026-10-19
(before: `survminer::ggsurvplot()`) and `matlib` (never used) was
dropped from Suggests. CI (`release`, `oldrel-1`) does not test R 4.3,
so re-check the floor locally when adding dependencies.

**No Remotes since 2026-12-08:** every dependency is on CRAN
(SummarizedExperiment dropped from Suggests on 2026-12-09). `fastshap`
(archived from CRAN on 2026-05-27, installed from GitHub
`bgreenwell/fastshap@v0.3.0`) was replaced by `kernelshap`;
`VeraPancaldiLab/multideconv` was listed in Remotes but never used by
the code (only named in documentation text), so it was dropped. Don’t
add a GitHub-only dependency: it blocks CRAN and Bioconductor
submission.

------------------------------------------------------------------------

## Architecture & Key Design Patterns

### Leakage-Free CV

The key innovation:
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
accepts custom fold construction functions (`custom_features`, or its
`build` element). These functions receive a `bestune` argument, allowing
feature pipelines to recompute features independently per fold — then be
called again on the full training set with best hyperparameters.

Contract of a fold construction function: - It receives `data` =
training features **plus the outcome**: a `target` column
(`"no"`/`"yes"`) for classification, `time` and `event` columns for
survival. It must remove them before building features and add them back
to what it returns. - Fold mode (`bestune = NULL`): saves
`Results/fold_<fold name>.rds` with `train_data` (features + outcome
columns), `test_data` (features; plus `time`/`event` for survival),
`obs_test` (classification), `rowIndex`, `fold_name`, and `params` when
there are tunable arguments. - Final mode (`bestune` given): returns
`list(features + outcome columns, custom output, bestune or the selected parameters)`. -
The fold function runs in a new temporary working directory with an
empty `Results/` (internal
[`run_fold_function()`](https://verapancaldilab.github.io/pipeML/reference/run_fold_function.md),
[`withr::with_dir`](https://withr.r-lib.org/reference/with_dir.html),
since 2026-12-07): every `Results/fold_*.rds` there is read as a
resample and the folder is deleted after reading (`on.exit` too).
Relative paths in the fold function therefore point to the temp folder:
files it reads must be absolute. Fallback: fold files newly written to
the real working directory’s `Results/` (e.g. by parallel workers
started before the call, whose working directory did not change) are
moved and used, with a warning. Stops if no fold file was saved. Before
2026-12-07 the files were in the working directory’s `Results/`
(leftovers deleted before the call), created by `.onLoad()` in `R/zzz.R`
(deleted: packages must not write on load). - Final mode is called once
per combination of feature parameters, not once per model (since
2026-12-07): `training_all` (fixed arguments, built with the first
model) or `training_all_params[[<feature parameter values>]]` (tunable)
in
[`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md),
filled with `<<-` inside the `lapply`. The fold function must therefore
not use the model hyperparameters of `bestune`. Since 2026-12-09 (no
[`set.seed()`](https://rdrr.io/r/base/Random.html) in the package) the
final fits use the session’s random stream where it is after the builds,
so they depend on the number of builds. - `custom_features$test`,
`function(custom_output, test_data)` (since 2026-12-07 as
`test_construction_fun`; optional, needs `build`): stored as
`Model$Test_features = list(fun, custom_output)` on the selected model
only
([`add_test_features()`](https://verapancaldilab.github.io/pipeML/reference/add_test_features.md));
`compute_prediction(build_features = TRUE)` then builds the test
features from the raw test data.
[`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
passes the raw `features_test`. - Before 2026-09-29 survival fold
functions received the features only and had to get time/event through
`fold_construction_args_fixed`. Nothing checks that the returned
features exclude the outcome: `check_survival_fold_features()` (which
stopped on a missing `time`/`event` or a feature identical to them) was
removed on 2026-10-03 at the user’s request; the fold function must
follow the contract.

### fold_features() and the pre-built prepare_X_folds() (2026-12-11, part of v0.0.3: the tag was moved to include them, user’s decision)

- User’s framing: pipeML = omics ML pipeline against leakage, with
  pre-built fold functions; a user writes their own with a small
  skeleton. Decisions:
  `fold_features(fit, project, fixed, tunable, sample_data)`
  (`R/fold_features.R`): `fit(x, [y], [cohort], ...)` returns
  `list(features, ...)` learned on the training samples of a fold,
  `project(fitted, x, [cohort])` builds the features of other samples.
  It writes the fold files itself; a failing fold stops with an error
  (user’s decision). Returns `list(build, test, tunable)` for
  `custom_features`; `build` has class `pipeml_fold_features` so
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  passes `cohort = batch_var`.
- [`prepare_multideconv_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_multideconv_folds.md),
  [`prepare_celltfusion_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_celltfusion_folds.md)
  (`R/prepare_folds.R`) moved into pipeML (multideconv/CellTFusion in
  Suggests + Remotes; the old functions are NOT deleted from those
  packages yet, user’s decision). Verified identical features to the
  packages’ own functions.
- `R/prepare_folds_reduction.R`:
  [`prepare_pca_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_pca_folds.md)
  (prcomp),
  [`prepare_nmf_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_nmf_folds.md)
  (NMF basis on training; scores of every sample, training included, by
  `nnls` on the basis),
  [`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md)
  (top-variance genes, `blockwiseModules`, grey dropped; eigengenes =
  PC1 of genes standardized with training mean/SD, sign = correlation
  with module mean; identical to
  [`WGCNA::moduleEigengenes()`](https://rdrr.io/pkg/WGCNA/man/moduleEigengenes.html)
  on the training samples),
  [`prepare_wtcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wtcna_folds.md)
  ([`CellTFusion::compute.WTCNA()`](https://verapancaldilab.github.io/CellTFusion/reference/compute.WTCNA.html)
  on TF activities, same eigengenes). WGCNA’s `blockwiseModules()` looks
  up `cor` in its caller’s environment: `fit` binds `cor <- WGCNA::cor`
  (else “unused arguments (weights.x …)”).
- `R/prepare_folds_deg.R` (classification only, use `y`):
  `prepare_deg_folds(method = limma/edgeR/DESeq2, n_genes, enrichment = none/ORA/GSEA, gene_sets, n_sets)`:
  features = top `n_genes` by p (counts: per-sample log-CPM
  `log2((c + 0.5)/(lib + 1) * 1e6)`, lib = sum over all training genes;
  not TMM/VST, which use the other samples), or the `n_sets` sets with
  smallest p (ORA hypergeometric on the top genes, GSEA fgsea on the DE
  statistic) scored as mean of sign(logFC) x z (training mean/SD) over
  the set’s DE / leading-edge genes.
  `prepare_differential_TFs_folds(network = "CollecTRI", method, statistic = "consensus", n_tfs, n_perm, min_size)`
  (rewritten 2026-12-11 without viper, user: “do the differential active
  TFs the way Bioinfo_tools does it”; renamed from
  `prepare_msviper_folds()` at the user’s request): DE signature (t of
  [`deg_table()`](https://verapancaldilab.github.io/pipeML/reference/deg_table.md),
  which gained `method = "voom"` = filterByExpr + TMM + voom as
  BioinfoTools’ `run_deg_analysis()`) scored as one column by
  [`decoupleR::decouple()`](https://saezlab.github.io/decoupleR/reference/decouple.html)
  ([`tf_scores()`](https://verapancaldilab.github.io/pipeML/reference/tf_scores.md)),
  null = signature shuffled among genes `n_perm` times (batches of 100),
  two-sided empirical p `(#|null| >= |obs| + 1)/(n + 1)`, top `n_tfs` by
  p then \|score\|; activity per sample = same statistic on the sample’s
  own log expression / log-CPM (no gene standardization, as
  BioinfoTools), scored with the full network then the selected columns
  (mlm is joint). `gsva` statistic refused (cross-sample). consensus ~90
  s per fold for 1000 perms at 5000 genes (ulm ~15 s); its norm_wsum is
  random, so test activities vary slightly without
  [`set.seed()`](https://rdrr.io/r/base/Random.html). With 100 perms
  many TFs tie at p = 1/101. viper dropped from Suggests. Fixed number
  of genes/sets/TFs (not a p-value cutoff) so a fold never ends with no
  feature. `gene_sets` (2026-12-11, user’s request) = a named list or
  `"KEGG"`/`"REACTOME"`/`"Hallmark"` (msigdbr, added to Suggests;
  msigdbr \>= 10 uses `collection`/`subcollection` and `CP:KEGG_LEGACY`,
  older `category`/`subcategory` and `CP:KEGG`, both handled) or
  `"PROGENy"` (`decoupleR::get_progeny(top = 500)`, membership only,
  weights ignored; downloads from OmniPath, which warns about deprecated
  OmnipathR functions), loaded once by
  [`load_gene_sets()`](https://verapancaldilab.github.io/pipeML/reference/load_gene_sets.md)
  before the folds.
- `prepare_gsva_folds(gene_sets, method = gsva/ssgsea/zscore/plage)`
  (`R/prepare_folds_gsva.R`): the training samples are the reference.
  `gene_sets` also accepts the collection names of
  [`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md)
  ([`load_gene_sets()`](https://verapancaldilab.github.io/pipeML/reference/load_gene_sets.md),
  2026-12-11). `gsva` (since 2026-12-11, user’s decision, was an own
  kernel implementation):
  [`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html) (`gsvaParam`,
  Gaussian) on the training samples for their scores, and on the
  training samples plus one new sample at a time for any other sample
  ([`gsva_against_reference()`](https://verapancaldilab.github.io/pipeML/reference/gsva_against_reference.md);
  GSVA has no reference argument, and scoring all new samples together
  would make each depend on the others). Exact equality with GSVA on
  training; ~0.45 s per new sample at 5,000 genes (own kernel: 0.3 s for
  15 samples; max difference 0.0025). Needs GSVA
  ([`require_package()`](https://verapancaldilab.github.io/pipeML/reference/require_package.md)
  when `gsva` is in `method` or `tunable$method`). `ssgsea` (normalized
  by the training range), `zscore` and `plage` (training mean/SD,
  training SVD `u / d`) stay own code, equal to GSVA 1.50 on training.
- Per-sample features (2026-12-11, user: mix of leaky features rebuilt
  per fold + per-sample ones; “do not add more arguments for the user”):
  internal `build_fold_features(..., per_sample)` (exported
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)
  is a thin wrapper without it). `per_sample(x)` runs once on the
  training samples (cached by `identical(x)` for the final-mode call),
  its columns are appended to fit()/project() features in each fold and
  computed on new samples by `test`; fit() may then return zero columns.
  `sample_independent(fun, x)` decides: computes `fun` on x and on its
  first half (`withr::with_seed(1)`), keeps columns where each sample is
  unchanged.
  [`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md)
  runs it on a synthetic 10-sample TPM (~18 s at call time, RIR is slow)
  and finds CYT, Roh_IS, IFNy, Ayers_expIS, Tcell_inflamed, TLS, IMPRES,
  MSI
  ([`run_easier()`](https://verapancaldilab.github.io/pipeML/reference/run_easier.md));
  fit() only learns chemokines/Davoli_IS/RIR. With tunable `scores`, the
  per-sample scores of all candidates are always included.
- `prepare_easier_folds(scores, num_rounds)`
  (`R/prepare_folds_easier.R`): per-sample scores by
  [`easier::compute_scores_immune_response()`](https://rdrr.io/pkg/easier/man/compute_scores_immune_response.html);
  chemokines (PC1), Davoli_IS (training ranks; new samples: ECDF among
  training) and RIR (training gene means, bins, random sets kept as
  weights) learned on training. Equal to easier on the training samples
  (same seed). easier’s TF activity (TCGA reference) and LR/CC pairs are
  per sample; its pathway activity uses a cohort VST (leaky) but is not
  offered: `project()` only gets the TPM.
- `prepare_moon_folds(network = "CollecTRI", tf_network, method, statistic, n_tfs, n_nodes, n_steps, n_perm, min_size)`
  (`R/prepare_folds_moon.R`; rewritten 2026-12-11, user asked for
  DEG-based anchors): anchors =
  [`differential_tfs()`](https://verapancaldilab.github.io/pipeML/reference/differential_tfs.md)
  (shared with
  [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md):
  [`deg_table()`](https://verapancaldilab.github.io/pipeML/reference/deg_table.md)
  signature,
  [`tf_scores()`](https://verapancaldilab.github.io/pipeML/reference/tf_scores.md),
  permutation p) top `n_tfs` that are in the pruned PKN, values =
  signature scores; pruning/compression as CellTBool’s MOON_network.qmd;
  contrast MOON picks the `n_nodes` upstream nodes; features =
  per-sample MOON on the training network with the sample’s anchor
  activities
  ([`tf_activity()`](https://verapancaldilab.github.io/pipeML/reference/tf_activity.md):
  [`log_expression()`](https://verapancaldilab.github.io/pipeML/reference/log_expression.md)
  standardized with training mean/SD, then
  [`tf_scores()`](https://verapancaldilab.github.io/pipeML/reference/tf_scores.md)).
  CellTBool itself chose anchors unsupervised (\|ulm\| \> 2 in \>= 20%
  of samples, mean activity as input). Shared helpers in
  `R/prepare_folds_deg.R`:
  [`check_tf_options()`](https://verapancaldilab.github.io/pipeML/reference/check_tf_options.md),
  [`differential_tfs()`](https://verapancaldilab.github.io/pipeML/reference/differential_tfs.md),
  [`log_expression()`](https://verapancaldilab.github.io/pipeML/reference/log_expression.md).
  Gide (5000 genes, ulm, 100 perms, CollecTRI as PKN): 46 s, anchors
  IRF1/STAT1/SPI1/CIITA…, test AUROC 0.78. With CollecTRI as PKN the
  upstream nodes are TFs only; a COSMOS multilayer network gives
  kinases/receptors.
- cosmosR exports `moon()`/`decompress_moon_result()` only from 1.19.1
  (GitHub) / 1.20.0 (Bioconductor 3.23, R 4.6); Bioc \<= 3.22 (CI
  oldrel) does not: they are called through
  [`getExportedValue()`](https://rdrr.io/r/base/ns-reflect.html) (else R
  CMD check WARNING) and
  [`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md)
  stops with a message; the MOON test skips. The GSVA test uses the
  parameter-object API (`gsvaParam()` …), available in GSVA 1.50 and the
  only one in GSVA 2 (CI failed on `gsva(matrix, sets, method = )`,
  2026-12-11).
- `prepare_aracne_folds()` (ARACNe-AP via java) was removed on
  2026-12-11 at the user’s request (not needed).
- `prepare_racing_folds(deconv, cc_network, expr_threshold, zero_threshold)`
  (`R/prepare_folds_racing.R`): NNLS cell-type profiles on training,
  passed as `cell_expr_profile` to
  [`RaCInG::prepare_input_files()`](https://rdrr.io/pkg/RaCInG/man/prepare_input_files.html)
  (pairs/L/R fixed); everything else in RaCInG is per patient (checked);
  `zero_threshold` applied on training columns. `deconv` = matrix
  covering new samples, or a function of TPM. RaCInG fails on 1 sample:
  the row is duplicated. RaCInG is not in DESCRIPTION since 2026-12-17
  (user’s decision: the repository became private and CI could not
  install the Remotes); its functions are called through
  [`getExportedValue()`](https://rdrr.io/r/base/ns-reflect.html) (else R
  CMD check WARNING) and
  [`require_package()`](https://verapancaldilab.github.io/pipeML/reference/require_package.md)
  stops if it is missing.
- `prepare_mofa_folds(views, n_factors, scale_views)`
  (`R/prepare_folds_mofa.R`): MOFA2 (basilisk) on training; every sample
  = posterior mean `(W'TW + I)^-1 W'T x` (T = 1/var of training
  residuals), correlation 1.000 with MOFA’s Z on training. mofapy2
  prints to stdout (not silenceable from R).
- Names:
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  builds `train_data` with `data.frame(check.names = FALSE)` only when
  `custom$build` inherits `pipeml_fold_features` (else HLA-A became
  HLA.A and gene matching silently failed, e.g. easier’s Tcell_inflamed
  was NA);
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)
  gives the models
  [`make.names()`](https://rdrr.io/r/base/make.names.html) names. Other
  fold functions keep syntactic input names: caret’s rpart fails on
  non-syntactic names.
- Not normalization/filtering (user: preprocessing belongs to the
  pipeline, like scaling). `project()` gets only the feature table:
  features needing other data for new samples (counts for a frozen VST)
  cannot be offered as they stand.

### Cross-Validation Strategies

- Default: Repeated stratified k-fold
- Multi-cohort: Leave-One-Dataset-Out (LODO) via
  [`construct_stratified_cohort_folds()`](https://verapancaldilab.github.io/pipeML/reference/construct_stratified_cohort_folds.md)
  (k folds within each cohort, merged across cohorts)
- Leave-one-cohort-out inner CV (added 2026-12-05, classification only):
  `train_models(inner_cv = "leave_one_cohort_out", batch_var = ...)`
  builds one fold per cohort with
  [`construct_leave_one_cohort_out_folds()`](https://verapancaldilab.github.io/pipeML/reference/construct_leave_one_cohort_out_folds.md)
  (train on the other cohorts, validate on that cohort; folds named
  `Out_<cohort>`; stops if \< 2 cohorts or a cohort has a single class).
  `k_folds`, `n_rep` and `LODO` are then ignored. The `dataset` column
  is added to `train_data` when `LODO = TRUE` or
  `inner_cv = "leave_one_cohort_out"`. Default `inner_cv = "kfold"`
  keeps the previous behaviour.
- Fold summary: always the mean and SD across resamples since 2026-12-10
  (user’s decision, for consistency: before, `cv_summary = "median"`
  (default) or `"mean"`, while the leaderboard and
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  always used the mean). `cv_summary` was removed (the deprecated
  aliases ignore a value other than `"mean"` with a warning).
  [`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
  takes one value per resample (group by `Resample` + hyperparameters),
  then the mean across resamples, so every fold weighs the same;
  survival
  [`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md)
  (`c_index_mean`, `c_index_sd`) and
  [`compute_cv_CINDEX()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_CINDEX.md)
  (`Mean_CINDEX`, `SD_CINDEX`) do the same on one C-index per resample;
  classification
  [`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md)
  (provisional Accuracy tuning) uses mean/SD too.
  `AUROC_median`/`AUPRC_median` were removed: `CV_metrics` (from
  [`compute_cv_AUC()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_AUC.md),
  which returns only `Top_model` and `CV_metrics`) has `model`,
  `Mean_<metric>`, `SD_<metric>` for AUROC, AUPRC, Brier, LogLoss.
  Survival `C_index_median` -\> `C_index_mean`, then (2026-12-10, user’s
  decision) replaced by `CV_metrics` (`model`, `Mean_CINDEX`,
  `SD_CINDEX`, from `compute_cv_CINDEX()$CINDEX_summary`), so
  `res$CV_metrics`, [`summary()`](https://rdrr.io/r/base/summary.html)
  and
  [`selected_model_name()`](https://verapancaldilab.github.io/pipeML/reference/selected_model_name.md)
  (`CV_metrics$model[1]`) work the same for both tasks.
  [`plot_cv_metric()`](https://verapancaldilab.github.io/pipeML/reference/plot_cv_metric.md)
  always reads `Mean_<metric>`/`SD_<metric>` (no `stat`/`spread`).
  Within a resample the per-row AUROC/AUPRC/Accuracy are collapsed with
  [`median()`](https://rdrr.io/r/stats/median.html) (constant within a
  resample), not a cross-fold summary.
- First use: multideconv paper, nested LODO on 6 melanoma cohorts
  (outer: one held-out cohort; inner: leave-one-cohort-out on the 5
  training cohorts, `cv_summary = "mean"`; pooled scaling done in the
  paper’s fold function wrapper, not in pipeML). The paper script was
  not switched to
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).

### Survival parity (2026-12-09, user’s request)

- [`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md)
  (`R/survival_cv.R`) was rewritten: draws the seed, builds the folds
  (rsample `vfold_cv` stratified by event, or cohort x event with
  `batch_var`, or
  [`construct_leave_one_cohort_out_folds()`](https://verapancaldilab.github.io/pipeML/reference/construct_leave_one_cohort_out_folds.md)),
  builds one task per fold (row indices) or per fold x tunable
  combination (fold-file tables), then for each model a `foreach` over
  tasks seeded by `seed + 1000 * model_i + task_i` calls
  [`evaluate_survival_configs()`](https://verapancaldilab.github.io/pipeML/reference/evaluate_survival_configs.md)
  (all grid rows of one model on one fold).
  [`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md)
  and the sanity check follow; the final fit builds the custom features
  once per selected parameter key, and a failed final fit warns and
  drops the model (`wrapper_train_best_hyperparams_survival()` removed).
  Use `task[["train"]]`, never `task$train`: `$` partially matches
  `train_idx` (bug found 2026-12-09: every fit got an integer vector).
- [`survival_model_registry()`](https://verapancaldilab.github.io/pipeML/reference/survival_model_registry.md),
  `select_survival_models(methods, tune_grids)`,
  [`survival_grid()`](https://verapancaldilab.github.io/pipeML/reference/survival_grid.md)
  (random search samples `tune_length` rows of a 20-level grid; a user
  grid is used as is). Mean mode: `c_index_mean`/`c_index_sd` per
  configuration, `Mean_CINDEX`/`SD_CINDEX` in
  [`compute_cv_CINDEX()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_CINDEX.md).
- Covariates are not penalized by `proportional_hazards_glmnet`
  (`set_engine("glmnet", penalty.factor = )`);
  [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
  handles `time`/`event` (boruta stops for survival;
  [`select_features()`](https://verapancaldilab.github.io/pipeML/reference/select_features.md)
  survival `auc` = \|C-index - 0.5\| by
  [`survival::concordancefit`](https://rdrr.io/pkg/survival/man/concordancefit.html),
  `lasso` = Cox `cv.glmnet`).
- Stacking
  ([`build_stacked_survival()`](https://verapancaldilab.github.io/pipeML/reference/build_stacked_survival.md),
  `R/stacking.R`): glmnet Cox meta-learner (alpha 0, lambda 0.001,
  lower.limits 0) on scaled OOF risk scores; per-resample CV C-index
  trained on the other samples of the same repeat; final meta on
  per-sample OOF means with a Breslow baseline; `finalModel` of class
  `pipeml_survival_stack` (handled by
  [`predict_and_evaluate_survival()`](https://verapancaldilab.github.io/pipeML/reference/predict_and_evaluate_survival.md)
  and
  [`compute_time_dependent_metrics()`](https://verapancaldilab.github.io/pipeML/reference/compute_time_dependent_metrics.md)).
  Skipped with tunable feature parameters (user’s decision, 2026-12-09:
  not implemented, the stack has a single `Test_features`).
- Threshold
  ([`fit_survival_threshold()`](https://verapancaldilab.github.io/pipeML/reference/fit_threshold.md)):
  risk scores of the fold models and of the final model are on different
  scales (glmnet example: OOF -0.77 to 1.05, final model -0.35 to 0.48),
  so `"logrank"` picks the best percentile (10th-90th by 5) of the OOF
  risk and `"median"` the 50th, applied to the final model’s risk on its
  training samples
  ([`get_model_predictor()`](https://verapancaldilab.github.io/pipeML/reference/get_model_predictor.md)).
  A number is a risk score of the final model. Without threshold the
  test set is split at its own median.
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  returns `Risk_groups`
  ([`risk_group_metrics()`](https://verapancaldilab.github.io/pipeML/reference/risk_group_metrics.md):
  Threshold, N_low, N_high, HR + CI, log-rank p) and `Risk_group`.
- Calibration is not offered for survival (a risk score is not a
  probability at one time).
- [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  survival: per-resample C-index, OOF risk via
  [`oof_rows()`](https://verapancaldilab.github.io/pipeML/reference/oof_rows.md);
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
  Summary: `CV_CINDEX`, `Test_CINDEX` (+ CI), `Test_IBS`, chance band,
  risk-group columns;
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  survival `Performance` via
  [`prediction_summary()`](https://verapancaldilab.github.io/pipeML/reference/prediction_summary.md),
  `Pooled_metrics` = Cox stratified by cohort
  ([`pooled_metrics()`](https://verapancaldilab.github.io/pipeML/reference/pooled_metrics.md)).
- [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  now always passes `batch_var`, so its inner folds are stratified by
  cohort (before, plain k-fold unless `LODO = TRUE`).

### Outer LODO, fold processing and prediction checks (`R/lodo.R`, added 2026-12-07, classification only, not yet committed)

- Added as separate functions so that `machine_learning.R` is barely
  touched: the only change there is
  `compute_prediction(constant_sd = 0.05)`, which calls
  [`check_constant_predictions()`](https://verapancaldilab.github.io/pipeML/reference/check_constant_predictions.md)
  on `predict$yes` (warning if the SD of the test probabilities is below
  `constant_sd`; `NA` disables it). `Boruta` added to Suggests.
- `compute_lodo(features, target_var, positive_class, cohort, ...)`: for
  each cohort,
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  on the other cohorts (`batch_var` = their cohorts; `...` passes
  `inner_cv`, etc., with pipeML’s defaults), then builds the held-out
  features with what was learned on the training cohorts and calls
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and
  [`compute_permutation_auroc()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md).
  Every cohort is held out and predicted by every model (`held_out`,
  `all_models` removed 2026-12-10). Returns `Performance` (one row per
  held-out cohort x model), `Predictions` (selected model),
  `Model_predictions`, `Models` (always; `keep_models` removed on
  2026-12-09).
  - Custom features: `fold_construction_fun` requires
    `test_construction_fun(custom_output, test_data)`
    (e.g. [`multideconv::replicate_deconvolution_subgroups`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.html)).
    `fold_cohort_arg` names a fold-function argument that receives the
    training cohorts of each split (e.g. `"batch"` for
    `prepare_multideconv_folds`).
  - Defaults: `scaling = "pooled"`, `feature_selection = "none"`.
    `n_perm` is not an argument since 2026-12-10 (user’s decision):
    always 1000 permutations (the deprecated
    [`compute_LODO.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
    ignores another value with a warning). With `scaling = "none"` and
    no selection, the fold function is passed unchanged (plain pipeML
    path if it is `NULL`).
- `with_fold_processing(fold_fun, scaling, feature_selection, impute, covariates)`
  returns a fold function. It calls `fold_fun` (or
  [`prepare_identity_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_identity_folds.md)
  if `NULL`), then for each fold file in `Results/` learns feature
  selection and then scaling on `train_data` and applies them to
  `test_data` (fold rows matched to `folds` by `fold_name`; fallback:
  complement of `rowIndex`; tunable-argument fold files, a list per
  combination, are handled). For the final model (`bestune`) the custom
  output becomes
  `list(Features = <fold_fun output>, Selected_features, Scaling)`.
  Takes an extra `cohort` argument (via `fold_construction_args_fixed`;
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  sets it).
- ComBat (`scaling = "combat"`, 2026-12-11, user asked batch-effect
  removal per fold with simple code; a value of `scaling`, not a new
  argument): `compute_scaling(method = "combat")` = pooled center (grand
  mean) and SD of residuals after cohort means (as sva), then
  [`combat_cohort()`](https://verapancaldilab.github.io/pipeML/reference/combat_cohort.md)
  (sva’s `it.sol` parametric EB gamma/delta) per training cohort; output
  = (S - gamma)/sqrt(delta) = sva::ComBat’s output centred/scaled by the
  pooled values (test equal to sva 3.48 at 1e-6; sva not a dependency).
  New cohort:
  [`combat_cohort()`](https://verapancaldilab.github.io/pipeML/reference/combat_cohort.md)
  on its own standardized features (features only, as within_cohort).
  One-sample cohort: mean only; no prior (1 feature, var 0): own
  mean/SD.
- Scaling
  ([`compute_scaling()`](https://verapancaldilab.github.io/pipeML/reference/compute_scaling.md),
  [`apply_scaling()`](https://verapancaldilab.github.io/pipeML/reference/apply_scaling.md)):
  `pooled` = one mean/SD per feature from the training samples, applied
  to validation/held-out samples. `within_cohort` = one mean/SD per
  feature and cohort; a cohort seen in training uses its training
  values, a new cohort (LOCO validation cohort, held-out cohort) uses
  its own mean/SD (features only, no outcome). SD 0 or one sample:
  centred only.
- Feature selection
  ([`select_features()`](https://verapancaldilab.github.io/pipeML/reference/select_features.md)):
  `auc` = top 20 (`n_features` of the internal
  [`select_features()`](https://verapancaldilab.github.io/pipeML/reference/select_features.md))
  by \|univariate AUROC - 0.5\|; `lasso` = non-zero coefficients of
  [`glmnet::cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html)
  (binomial, 5-fold, `lambda.min`); `boruta` = Confirmed + Tentative.
  Fewer than 2 kept: the top 2 by `auc`, with a warning. In the paper,
  Boruta inside the folds lowered the held-out AUROC (0.588 vs 0.599)
  while raising the inner one, so selection stays off by default.
- `compute_permutation_auroc(scores, positive, n_perm, seed)`: rank
  AUROC (`auroc_rank()`), the labels shuffled `n_perm` times (same
  shuffles for all columns); chance band = 2.5th-97.5th percentile,
  one-sided p = (1 + \#null \>= obs) / (n_perm + 1), `p_adjusted` =
  max-T over the columns. Shuffles drawn from the session’s random
  numbers (no seeding since 2026-12-09).

### Parallelization

- `foreach %dopar%` on the `future` framework (`doFuture`) since
  2026-12-08 (before:
  [`parallel::makeCluster()`](https://rdrr.io/r/parallel/makeCluster.html) +
  `doParallel`). The internal `parallel_backend(ncores)` (`R/utils.R`)
  is called where the parallel loops start (standard classification
  path; standard survival CV; survival custom folds with tunable
  arguments): with `ncores > 1` it sets
  `future::plan(multisession, workers = ncores)` for the call; with
  `ncores = NULL`/1 it uses the plan set by the user
  ([`future::plan()`](https://future.futureverse.org/reference/plan.html),
  e.g. Slurm via `future.batchtools`) and returns `FALSE` (sequential)
  if that plan is `sequential`. It registers doFuture, sets
  `doFuture.rng.onMisuse = "ignore"` (the survival loop iterations seed
  themselves; caret’s per-resample seeds come from the main session) and
  `future.globals.maxSize = Inf`, and restores the previous plan,
  `%dopar%` backend and options when the calling function exits
  ([`withr::defer`](https://withr.r-lib.org/reference/defer.html), also
  on error). `unregister_dopar()` was removed.
- future workers attach the **installed** pipeML and evaluate the loop
  body where only exported functions are visible: functions of a package
  namespace are not sent as globals (doParallel exported them before
  2026-12-08), and `foreach(.export = )` does not change this with
  doFuture. An internal function called inside a `%dopar%` body must
  therefore be bound locally before the loop
  (`compute_ml_survival <- compute_ml_survival`, as in both survival
  loops), otherwise the workers stop with “could not find function”. The
  internal functions it calls in turn resolve in the installed
  namespace, so with
  [`devtools::load_all()`](https://devtools.r-lib.org/reference/load_all.html)
  run
  [`devtools::install()`](https://devtools.r-lib.org/reference/install.html)
  first if the installed pipeML is older (R CMD check and CI are not
  affected: workers use the session’s
  [`.libPaths()`](https://rdrr.io/r/base/libPaths.html)).
- future workers keep the working directory they were started in
  (checked 2026-12-08): a fold function that uses the user’s plan and
  saves `Results/fold_*.rds` from inside its parallel loop writes to the
  wrong folder (the
  [`run_fold_function()`](https://verapancaldilab.github.io/pipeML/reference/run_fold_function.md)
  fallback then moves the files with a warning, or
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html) fails if the folder
  does not exist). Fold functions should return the fold results from
  the workers and save the files in their own process.
- XGBoost uses internal threading — external parallel is disabled to
  avoid contention
- Classification with `fold_construction_fun` trains the models
  sequentially: `ncores` is not used there (parallelism belongs to the
  fold function). The survival custom-fold branch with tunable arguments
  runs the parameter combinations of each fold in parallel.
- Survival custom-fold branch with tunable arguments: since 2026-10-03
  it runs sequentially (`%do%`) when `ncores` is `NULL` or 1, and
  creates one cluster for all folds when `ncores > 1`. Before, it always
  called `makeCluster(ncores)` inside the fold loop, so the default
  `ncores = NULL` made a 0-worker cluster and stopped with “subscript
  out of bounds”.
- Workers are released also on error (the deferred restore of
  [`parallel_backend()`](https://verapancaldilab.github.io/pipeML/reference/parallel_backend.md)).
  Any [`on.exit()`](https://rdrr.io/r/base/on.exit.html) added to
  [`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md)
  or
  [`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md)
  must use `add = TRUE`, or it would replace that restore.

### Hyperparameter Tuning

- Metric-based optimization: AUROC or AUPRC (classification), C-index
  (survival)
- Other classification metrics (since 2026-12-07):
  `classification_metrics` (in `R/metrics.R`) = AUROC, AUPRC, Brier,
  LogLoss (since 2026-12-10, user’s decision: BalancedAccuracy, F1 and
  MCC removed from cross-validation and from `metric`, because they
  could only be taken at 0.5 there, the threshold being chosen
  afterwards on the same out-of-fold predictions; they stay in
  `compute_prediction()$Scores` at the model’s threshold, and
  [`calculate_scores()`](https://verapancaldilab.github.io/pipeML/reference/calculate_scores.md)
  still returns them; caret’s own Accuracy/Kappa columns remain in
  `$resample`).
  [`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
  computes a separate `scores` table (Brier, LogLoss) per resample x
  hyperparameters (not added to `Prediction_folds`, whose per-threshold
  F1/MCC columns would clash), joins its median (or mean) to
  `Results_folds` and the selected configuration’s values to
  `Resample_matrix`. Brier and LogLoss are minimized (`direction = -1`).
  [`compute_cv_AUC()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_AUC.md)
  returns `CV_metrics` (all metrics per model, sorted by the selection
  metric; `Top_model` from it for the new metrics), output as
  `res$CV_metrics`. The branch of
  [`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
  for `hyperparameters = NULL` was removed on 2026-12-10 (every caller
  passes hyperparameter names;
  `group_vars = c("Resample", hyperparameters)`).
- With tunable fold arguments the final models keep their selected
  feature parameters in `$Feature_parameters` (their `bestTune` holds
  the model hyperparameters only), so
  [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  can select their out-of-fold rows in `$pred`.
- Random search: the user asked (2026-12-10) whether to draw the random
  values inside pipeML’s own grid ranges (caret’s are wider: glmnet
  `lambda = 2^runif(-10, 3)` up to 8, knn `k` up to n/3, svm `C` up to
  1024, rpart can give \< `len` values after
  [`unique()`](https://rdrr.io/r/base/unique.html)) and decided to leave
  caret’s ranges.
- Random search (since 2026-12-07, classification):
  `search = "random"` + `tune_length` call caret’s
  `info$grid(len = tune_length, search = "random")` in
  [`model_grid()`](https://verapancaldilab.github.io/pipeML/reference/model_grid.md),
  once, after the folds (standard path) or after the fold function
  (custom path, on `grid_data`), so the grid is the same in every fold.
  LASSO/RIDGE keep `alpha` 1/0, treebag `parameter = "none"`, user grids
  are kept. No Bayesian search: each iteration would need a sequential
  CV round (custom folds rebuilt), and CV noise at omics sample sizes
  swamps the gain.
- Time limit: `max_runtime_mins` was removed on 2026-12-09 (user’s
  decision); the deprecated aliases ignore it with a warning.
- Grid search within CV folds → best params applied to full training
  data
- Standard classification path: caret tunes on Accuracy and fits
  `finalModel` with those values;
  [`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md)
  re-tunes by `metric`
  ([`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md))
  and retrains every model on all training samples with that `bestTune`
  ([`caret_train()`](https://verapancaldilab.github.io/pipeML/reference/caret_train.md)
  with `trainControl(method = "none")`, as the custom-fold path does),
  re-attaching `$results`, `$pred`, `$resample` and `$bestTune`. Before
  2026-10-01 only `$bestTune` was replaced, so the returned model was
  still the Accuracy-tuned one.
- Custom-fold classification path:
  [`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md)
  detects tunable fold arguments with
  `!is.data.frame(all_loaded[[1]][[1]][[1]])` (before 2026-12-07:
  `length(all_loaded[[1]][[1]]) > 3`, wrong with 3 models or fewer). It
  selects `bestTune` on Accuracy; each branch must copy `res$bestTune`
  from
  [`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
  into the model before the final `train(method = "none")`. The branch
  without tunable arguments did not do this before 2026-10-01.
- treebag has no hyperparameters: its entry in the `hyperparams` lists
  is `"parameter"` (the column caret fills with `"none"`), not `NULL`.
  With `NULL`,
  [`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
  takes a branch that gives every resample the same AUROC (SD 0).
- Custom-fold path, final fit (2026-12-13, user’s report): the features
  rebuilt on all training samples can be fewer than the fold features on
  which `mtry` was selected (ranger: “mtry can not be larger than number
  of variables”); the final-fit loop of
  [`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md)
  passes `mtry` capped at the number of final features (`final_tune`),
  while `fit$bestTune` keeps the CV value (needed to find the OOF rows
  in `$pred`). Test in test-models.R (fails without the fix).
- Custom-fold path: the `rf` `mtry` grid is sized from `grid_data`, the
  fold training table with the fewest features, read from the fold files
  before the loop. It must be the same in every fold (the sanity check
  requires each setting in all resamples), so it cannot be sized per
  fold; the raw `train_data` has an unrelated number of columns.
- Grids: since 2026-12-07 both classification paths use
  [`get_tune_grid()`](https://verapancaldilab.github.io/pipeML/reference/get_tune_grid.md)
  (computed once: on the training samples in the standard path, on
  `grid_data` in the custom path); before, the standard path used
  caret’s default grids. The GLMNET grid has `alpha` 0.25/0.5/0.75 (was
  0/1, the same models as RIDGE/LASSO). New grids: ranger (`rf`‘s `mtry`
  x gini/extratrees x min.node.size 1/10), pam (5 thresholds from
  `pamr.train()` on the data, as caret), spls (K 1-3 capped at p, eta
  0.1/0.5/0.9, kappa 0.5), sda (diagonal x lambda 0.1/0.5/0.9),
  naive_bayes (usekernel). Since 2026-10-03 `lambda` is log-spaced
  (`10^seq(-3, 0, length = 20)`, before `seq(0.001, 1, length = 20)`,
  where 18 of 20 values were \>= 0.05) and the custom `svmRadial`
  `sigma` is estimated from `grid_data` (quantiles of 1/\|x - x’\|^2
  over all sample pairs on scaled features, deterministic so the grid is
  the same in every fold; before fixed at 0.01/0.05/0.1, too large with
  many features).
- Survival grids
  ([`get_default_hyperparams()`](https://verapancaldilab.github.io/pipeML/reference/get_default_hyperparams.md)):
  only arguments that parsnip passes to the engine are tuned. Since
  2026-10-03 the partykit tree has no `cost_complexity` (dropped by
  parsnip: 5 identical trees per configuration before) and the
  (inactive) mboost grid has only `trees`, `min_n`, `tree_depth` (was
  5^7 = 78,125 configurations, with 3 dropped arguments and
  `loss_reduction` outside mincriterion’s 0-1 range). `bag_tree_rpart`
  tunes `trees` (number of bags, 25 to 100): `bag_tree()` has no such
  argument and `set_args(trees = )` is silently ignored
  ([`ipred::bagging()`](https://rdrr.io/pkg/ipred/man/bagging.html)
  built 25 trees for every value before 2026-10-03), so
  [`compute_ml_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_ml_survival.md)
  and `wrapper_train_best_hyperparams_survival()` pass it with
  `set_engine("rpart", nbagg = !!n_bags)`.
- [`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
  sorts `Prediction_folds` by resample, hyperparameters and decreasing
  `yes` before `bind_cols(metrics)`, because `metrics` comes out in that
  order. `$pred` is therefore sorted that way, not in caret’s order.

### Shuffled labels and baselines (`R/model_checks.R`, 2026-12-13, user’s request, not committed)

- User’s spec: (1) shuffle training labels and rerun the whole pipeline
  on request, CV + test AUC per shuffle, p-value and null
  mean/SD/percentiles, 100 shuffles with a message recommending
  1000; (2) `baselines` argument, same folds/tuning/selection/methods,
  paired test comparison with CI and p-value, a plot, per cohort and
  pooled under LODO, nothing when `NULL`; (3) tutorial advice in the
  [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
  section (no code). Minimal code, few arguments.
- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  stores its arguments (after `match.arg`, minus `features_train` and
  `baselines`) in `attr(res, "arguments")`;
  `compute_label_shuffle(res, features_train, test_data, target_var/time_var/event_var)`
  (body in the internal `label_shuffle(..., n_shuffles)`, called with
  100; the tests call it with 2-3) reruns `do.call(train_models, ...)`
  with the outcome permuted (within `batch_var` groups; survival
  time/event together; vectors unnamed so
  [`check_sample_vectors()`](https://verapancaldilab.github.io/pipeML/reference/check_sample_vectors.md)
  passes). The number of shuffles is fixed at 100, not an argument
  (user’s decision, 2026-12-13, after I had made it one); no message
  about it (user’s decision, 2026-12-13). Its example is in `\dontrun`
  (100 trainings); a7 runs it on a LASSO-only fit (~3 min). Reported
  metric: AUROC (classification, whatever `metric` selects) or C-index,
  CV = `Mean_` of the selected model, test = `auroc_rank()` /
  `concordancefit(reverse = TRUE)` of
  [`predict()`](https://rdrr.io/r/stats/predict.html). A shuffle where
  every model predicts a constant (“No model can be selected”, matched
  on the message) counts as 0.5 with `Selected_model = "none"` (dropping
  it would bias the null upward); other failures NA + warning. p = (1 +
  \#null \>= obs)/(n + 1).
- `baselines` (last argument of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)):
  named list of column names of `features_train` (kept in the main
  model) or data frames of other variables (main never sees them; their
  names in `attr(res, "baseline_columns")`, removed from test data by
  [`drop_columns()`](https://verapancaldilab.github.io/pipeML/reference/drop_columns.md)
  in
  [`evaluate_test_set()`](https://verapancaldilab.github.io/pipeML/reference/evaluate_test_set.md),
  [`predict.pipeml_fit()`](https://verapancaldilab.github.io/pipeML/reference/pipeml_fit.md),
  [`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)).
  [`train_baselines()`](https://verapancaldilab.github.io/pipeML/reference/train_baselines.md)
  trains each one BEFORE the main model inside
  [`withr::with_preserve_seed()`](https://withr.r-lib.org/reference/with_seed.html)
  (RNG initialised with `runif(1)` if the session has no seed), so each
  baseline gets the same folds (folds are drawn first, from the outcome
  only) and the main model is identical to a run without baselines
  (tested). Baseline variables coded by
  [`encode_covariates()`](https://verapancaldilab.github.io/pipeML/reference/encode_covariates.md)
  and given as plain features (not covariates: glmnet fails with every
  penalty factor 0); a single column is duplicated (`<name>_copy`:
  glmnet needs 2 columns); no
  `custom_features`/`feature_selection`/`covariates`; a failing baseline
  is skipped with a warning. Its `Model$Test_features` codes the test
  variables then applies its own test step.
- [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (not
  [`evaluate_test_set()`](https://verapancaldilab.github.io/pipeML/reference/evaluate_test_set.md),
  so
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
  does not repeat it) adds `Baseline_comparison` after everything else
  (RNG):
  [`compare_baselines()`](https://verapancaldilab.github.io/pipeML/reference/compare_baselines.md)
  = 1000 paired bootstrap resamples stratified by class/event, AUROC
  (`auroc_rank`) or C-index of Main and each baseline,
  `Difference = Main - baseline`, two-sided p =
  `2 * (1 + min(#d <= 0, #d >= 0)) / (B + 1)`.
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  translates categorical covariate names to their 0/1 columns, splits
  data-frame baselines by cohort, compares the selected model per
  cohort, and
  [`pool_baselines()`](https://verapancaldilab.github.io/pipeML/reference/pool_baselines.md)
  adds `Cohort = "Pooled"` = mean over cohorts (equal weights) with
  intervals from the mean of the cohorts’ bootstrap replicates;
  baselines missing in a cohort are left out of the pool. Baselines in
  LODO are trained without
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)’s
  scaling.
- [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
  (point + 95% CI per model, facet per cohort, labels “Diff.” and p;
  ASCII only: the pdf device used by R CMD check examples cannot draw Δ,
  CI failed on 2026-12-13) and
  [`plot_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/plot_label_shuffle.md)
  (histograms, observed line, observed and p in the facet titles).

### Choosing among the trained models (`R/model_selection.R`, classification, added 2026-12-09)

- User’s request: the CV winner is not always the best on another
  cohort, so predict with all models and let the user choose. I warned
  that choosing on test/held-out performance makes it optimistic (docs:
  section “Choosing a model from its test performance” in
  [`?select_model`](https://verapancaldilab.github.io/pipeML/reference/select_model.md),
  a1 and a4 vignettes); the max-T `Chance_pvalue`
  ([`compute_permutation_chance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_chance.md)
  on all models’ scores) accounts for the comparison.
- `select_model(x, model)`: for a `pipeml_fit`,
  `$Model <- model_of(res, model)` (the `ML_Models` entry +
  `Test_features` with that model’s custom output +
  [`fit_calibration()`](https://verapancaldilab.github.io/pipeML/reference/fit_calibration.md)
  if `attr(res, "calibrate")`, set by
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
  `$Custom_output` from `$Custom_output_per_model`,
  `attr(, "selected_model")` (read first by
  [`selected_model_name()`](https://verapancaldilab.github.io/pipeML/reference/selected_model_name.md),
  so [`print()`](https://rdrr.io/r/base/print.html), `autoplot()` and
  [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  follow). For
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  output: `$Predictions` from `$Model_predictions`,
  `$Performance$Selected`, and
  [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
  on each `$Models`.
- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  returns `$Custom_output_per_model` (custom output per model) only with
  tunable fold arguments; with fixed arguments all models share
  `$Custom_output` (one object: storing it per model would multiply the
  size of a saved result).
- `compute_prediction_models(res, test_data, target_var, positive_class, models)`:
  `compute_prediction(select_model(res, m))` per model (output
  captured), `Summary` sorted as `res$CV_metrics`.
  [`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md):
  one curve -\>
  [`get_curves()`](https://verapancaldilab.github.io/pipeML/reference/get_curves.md)
  with bands; several -\> `get_curves(LODO = TRUE)` with AUC vectors
  named by curve (`Curve` column). For LODO output: `cohort` = all
  models in one cohort, a single `models` = that model in every cohort,
  neither = `$Predictions`.
- [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  always predicts with every model since 2026-12-10; only the deprecated
  [`compute_LODO.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
  (without `all_models = TRUE`) drops `Model`, `Selected` and keeps the
  selected rows.

### Calibration (`calibrate = TRUE`, classification, since 2026-12-09)

- Platt scaling of the selected model only: `fit_calibration(model)`
  (`R/prediction.R`) takes its out-of-fold rows of `$pred` at `bestTune`
  (+ `Feature_parameters`), every repeat (not averaged), with the
  outcome from `$trainingData$.outcome[rowIndex]` (`$pred` has no `obs`
  column), and fits `glm(target ~ log_odds, quasibinomial)` with Platt’s
  targets `(N+ + 1)/(N+ + 2)` and `1/(N- + 2)` (finite when the OOF
  predictions separate the classes). Stored as
  `$Model$Calibration = c(a, b)`; `NULL` with a warning if `b <= 0`.
  Fitted in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  and
  [`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
  before
  [`add_test_features()`](https://verapancaldilab.github.io/pipeML/reference/add_test_features.md).
- Fitted on the log-odds of p, not on p (decided 2026-12-09 after
  testing on the breast cancer data): on p, the output is limited to
  `plogis(a)`-`plogis(a + b)`, so even a calibrated SVM got worse (test
  Brier 0.028 -\> 0.033); on log-odds `a = 0, b = 1` is the identity
  (SVM unchanged: a = -0.06, b = 1.00), while overconfident models are
  corrected (naive Bayes b = 0.24, test log-loss 0.458 -\> 0.150; KNN
  0.384 -\> 0.120). Probabilities are clipped at 1e-15, not 1e-6: 1e-6
  created ties among naive Bayes’s near-0/1 probabilities and changed
  its AUROC.
- Applied by
  [`calibrate_probability()`](https://verapancaldilab.github.io/pipeML/reference/fit_calibration.md)
  in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  (after
  [`check_constant_predictions()`](https://verapancaldilab.github.io/pipeML/reference/check_constant_predictions.md),
  on the raw probabilities) and
  [`predict.pipeml_fit()`](https://verapancaldilab.github.io/pipeML/reference/pipeml_fit.md).
  Not applied to the CV results (`CV_metrics`, `$pred`: the curve is
  learned on them), nor to SHAP, permutation importance or partial
  dependence
  ([`get_model_predictor()`](https://verapancaldilab.github.io/pipeML/reference/get_model_predictor.md):
  raw probability).
  [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  removes `$Calibration` (as `$Test_features`) before matching
  `res$Model`. Survival stops if `calibrate = TRUE`.
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  passes it through `...`.

### Decision threshold (`threshold`, classification, since 2026-12-09, item 17)

- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)/[`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
  `threshold = 0.5` (number), `"youden"`, `"sensitivity"` or
  `"specificity"` (reach `threshold_target`, default 0.9).
  [`fit_threshold()`](https://verapancaldilab.github.io/pipeML/reference/fit_threshold.md)
  (`R/prediction.R`) chooses it on the selected model’s OOF rows
  ([`oof_predictions()`](https://verapancaldilab.github.io/pipeML/reference/fit_calibration.md),
  shared with
  [`fit_calibration()`](https://verapancaldilab.github.io/pipeML/reference/fit_calibration.md);
  calibrated if `$Calibration`), candidates = midpoints between
  consecutive distinct OOF probabilities (and 0/1 ends); positive =
  `p >= threshold`. Fitted after calibration.
- Stored in `$Model$Threshold` only when not 0.5 (so the default
  `res$Model` stays identical to its `ML_Models` entry;
  [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  removes `$Threshold` before matching anyway).
  `attr(res, "threshold") = list(rule, target)` lets
  [`model_of()`](https://verapancaldilab.github.io/pipeML/reference/model_of.md)/[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
  re-choose it for another model.
- [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md):
  `Scores` at the model’s threshold (0.5 if none), `Confusion`
  (Threshold, TP, FN, TN, FP) and `Threshold_metrics`
  ([`threshold_metrics()`](https://verapancaldilab.github.io/pipeML/reference/threshold_metrics.md)
  in `R/metrics.R`: Sensitivity, Specificity, PPV, NPV,
  BalancedAccuracy, bootstrap CI by `rbinom` on TP among positives and
  TN among negatives = stratified bootstrap; drawn after
  [`bootstrap_auc()`](https://verapancaldilab.github.io/pipeML/reference/bootstrap_auc.md),
  so the AUROC CIs are unchanged).
- [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
  `Performance` gains `Threshold`, `Sensitivity`, `Specificity` (+
  `_lower`/`_upper`,
  [`threshold_columns()`](https://verapancaldilab.github.io/pipeML/reference/threshold_columns.md))
  in every mode; `Pooled_metrics` =
  [`threshold_metrics()`](https://verapancaldilab.github.io/pipeML/reference/threshold_metrics.md)
  on the summed confusion counts of `$Predictions`
  (`pooled_threshold_metrics()`, recomputed by
  [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)).
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
  Summary: `Threshold`, `Test_Sensitivity`, `Test_Specificity` (+ CI).
  CV results (`CV_metrics`) keep 0.5. Survival stops if `threshold` is
  not 0.5.

### Chance level per metric and per-model pooling (2026-12-10, user’s decisions)

- `compute_prediction()$Performance` has `Chance_pvalue` after
  `Baseline` for every row (the separate `$Chance_pvalue` element was
  removed): one-sided p-value of the model being no better than
  `Baseline`. AUROC/AUPRC/C-index:
  [`chance_classification()`](https://verapancaldilab.github.io/pipeML/reference/chance_classification.md)/[`chance_survival()`](https://verapancaldilab.github.io/pipeML/reference/chance_classification.md)
  (`R/prediction.R`), `n_perm` index permutations drawn last (same RNG
  draws as the old AUROC/C-index chance, so that p-value is unchanged;
  shuffling gives on average the baseline). Brier/LogLoss/IBS (user’s
  decision, after I pointed out that shuffled outcomes score worse than
  the baseline, e.g. IBS p = 0.005 with a CI containing the baseline):
  bootstrap p-values, `bootstrap_scores()$Pvalue` (stratified, so the
  baseline is constant) and
  `compute_time_dependent_metrics()$ibs_pvalue` (paired with the KM
  reference on the same resamples). The per-model `Predictions` of
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)/[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  also get them (user: NA was confusing;
  [`evaluate_test_set()`](https://verapancaldilab.github.io/pipeML/reference/evaluate_test_set.md)
  default `n_perm = 1000` there; only the deprecated
  [`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
  passes 0). The shuffled AUPRC is vectorised in
  [`chance_classification()`](https://verapancaldilab.github.io/pipeML/reference/chance_classification.md)
  (same tie handling as
  [`calculate_auc_prc_resample()`](https://verapancaldilab.github.io/pipeML/reference/calculate_auc_prc_resample.md),
  which was too slow for 1000 shuffles per model).
- `compute_lodo()$Pooled_metrics` =
  `pooled_metrics_by_model(model_predictions)`: one block per model
  (`Model` column) over all held-out cohorts (user: the goal is to
  choose one model; before, the selected model of each cohort was pooled
  = the whole pipeline).
  [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
  no longer recomputes it. The deprecated
  [`compute_LODO.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
  keeps the old pooling.

### Per-sample vectors and survival threshold default (2026-12-10, user’s decisions)

- `check_sample_vectors(data, ..., data_name)` (`R/utils.R`): length =
  rows, and if the vector is named and the table has real row names
  (`.row_names_info() > 0` for data frames), same samples in the same
  order, else stop (user chose an error over reordering). Called in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md),
  [`evaluate_test_set()`](https://verapancaldilab.github.io/pipeML/reference/evaluate_test_set.md)
  (so
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)),
  [`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
  and
  [`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md).
  Before, nothing was checked: vectors were taken by position.
- Survival `threshold = NULL` -\> `"median"` in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (risk groups fixed at training).
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  still splits at the test median only for a model without `$Threshold`.

### Time-dependent survival metrics (test set only, since 2026-12-09, item 19)

- [`compute_time_dependent_metrics()`](https://verapancaldilab.github.io/pipeML/reference/compute_time_dependent_metrics.md)
  (`R/survival_evaluation.R`), called by
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  survival (argument `eval_times`, last; `train_and_predict(eval_times)`
  returns `Time_metrics` and `IBS`): `predict(type = "survival")` on a
  grid (`n_grid = 20` times from 0 to `max(eval_times)` plus
  `eval_times`),
  [`parsnip::.censoring_weights_graf()`](https://parsnip.tidymodels.org/reference/censoring_weights.html)
  (censoring model of the workflow = training samples), yardstick
  `roc_auc_survival()`/`brier_survival()` at `eval_times` and
  `brier_survival_integrated()` on the grid. Default `eval_times` =
  quartiles of the training event times (`$trainingData`).
  `ibs_reference` = IBS of the training Kaplan-Meier curve given to
  every sample.
- CIs: 1000 resamples stratified by event, all in one grouped yardstick
  call (`group_by(b)`): about 10-15 s per prediction (ungrouped calls
  were ~0.03 s each). AUC is bootstrapped at `eval_times` only (on the
  20-time grid it took 26 s).
- Not in the CV (user asked for the metrics; decided 2026-12-09):
  survival probabilities cost ~0.1 s per fit (prediction + metrics)
  against a few ms for the C-index, for every configuration x fold. All
  6 active models support `type = "survival"` (checked 2026-12-09).

### Covariates and imputation (`covariates`, `impute`, classification, since 2026-12-09, `R/covariates.R`)

- [`setup_covariates()`](https://verapancaldilab.github.io/pipeML/reference/setup_covariates.md)
  (called by
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  [`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md),
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md))
  codes the covariates once with
  [`encode_covariates()`](https://verapancaldilab.github.io/pipeML/reference/encode_covariates.md)
  (numeric kept; character/factor/logical -\> k - 1 dummies
  `<name>_<level>`, reference = first factor level or alphabetical
  first; NA in a categorical covariate and unseen test levels stop) and
  wraps the fold function with
  `with_fold_processing(scaling = "none", impute, covariates = coded names)`,
  unless it already inherits `pipeml_fold_processing`
  ([`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  wraps it itself). `test_fun` becomes
  [`covariate_test_fun()`](https://verapancaldilab.github.io/pipeML/reference/covariate_test_fun.md),
  whose `attr(, "covariates")` lets
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)/[`predict()`](https://rdrr.io/r/stats/predict.html)
  take them from `colData`.
- [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
  sets the covariates aside before the user’s fold function (which never
  sees them), adds them back to each table by row name (or by position:
  `train_idx`/`rowIndex`), imputes medians learned on each fold’s
  training rows (features + covariates; a feature without any training
  value is dropped), never selects covariates out, scales them with the
  features. Custom output: `Selected_features`, `Scaling`, `Imputation`,
  `Covariates`.
- `impute = "none"` stops on any NA in the features. Survival supports
  `covariates` and `impute` too (test-covariates.R; the elastic-net Cox
  model does not penalize the covariates).
- glmnet models (LASSO/RIDGE/GLMNET, any `method = "glmnet"`) get
  `penalty.factor = 0` for the covariates (user’s decision, 2026-12-09,
  after a collaborator’s note on dummies dropped one by one by LASSO):
  `caret_train(covariates = )` computes it from
  `setdiff(colnames(data), "target")` (glmnet’s x columns in that
  order); every
  [`caret_train()`](https://verapancaldilab.github.io/pipeML/reference/caret_train.md)
  call of
  [`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md)
  and `compute_custom_k_fold_CV(covariates = )` passes it. Numeric
  covariates stay linear (one coefficient per unit).

### Feature preprocessing: removed (user’s decision, 2026-12-09)

- The near-zero-variance and \|r\| \> 0.9 filters
  (`preprocess_features()`, `preprocess = TRUE` by default since
  2026-10-02) were removed: the models receive every feature given.
  `preprocess` stays in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)/[`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
  with default `NULL`: any value gives a deprecation warning and is
  ignored (not passed to the internals, which no longer have it).
  [`check_numeric_features()`](https://verapancaldilab.github.io/pipeML/reference/check_numeric_features.md)
  (`R/utils.R`) keeps the numeric check, in the standard paths only
  (classification
  [`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md),
  survival
  [`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md));
  the tables of a fold function are the user’s responsibility.
- Custom folds: `grid_data` is the fold training table with the fewest
  features (sizes the `rf` grid; survival re-sizes the forests’ `mtry`
  from it, since 2026-10-03). The held-out table is still cut to the
  training table’s columns.
- `wrapper_train_best_hyperparams_survival()` returns `NULL` with a
  warning if the final fit fails, so that model is excluded
  ([`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md)
  stops with a clear message only if no model is left, in both paths).
  Its `Model$bestTune` holds the model hyperparameters only, as in
  classification; the feature parameters are in
  `custom_output$Parameters`.
- Removed on 2026-12-10 (dead code): the commented-out
  `wrapper_train_best_hyperparams_classification()`, the unused
  `file_name` argument of
  [`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md),
  [`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md),
  [`compute_cv_AUC()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_AUC.md)
  and
  [`compute_cv_CINDEX()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_CINDEX.md)
  (plot files are always `AUROC_CV_methods.pdf`, `AUPRC_CV_methods.pdf`,
  `CINDEX_CV_methods.pdf`), and the unused `pred_type` assignments of
  [`predict_and_evaluate_survival()`](https://verapancaldilab.github.io/pipeML/reference/predict_and_evaluate_survival.md).
  Scripts used for the audit (every internal function called, no unused
  argument, no internal function named in user help pages) are not kept
  in the repository.

### Reproducibility (no `set.seed()` in the package since 2026-12-09, Bioconductor rule; user’s decision)

- The user calls [`set.seed()`](https://rdrr.io/r/base/Random.html)
  before a pipeML function: folds, random models, bootstrap/permutation
  resamples and SHAP background samples are drawn from the session’s
  random numbers. BiocCheck warns on any
  [`set.seed()`](https://rdrr.io/r/base/Random.html) call in `R/` (it
  parses the code; text in strings and comments is fine).
- `seed` arguments were removed on 2026-12-09; only the deprecated
  aliases take `seed`
  ([`with_old_seed()`](https://verapancaldilab.github.io/pipeML/reference/name_args.md):
  warning, then the call inside
  [`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html),
  which restores the session’s stream).
- caret draws per-resample seeds for its parallel workers from the main
  session’s RNG, so `ncores > 1` gives the classification results of a
  sequential run.
- [`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md)
  draws `seed <- sample.int(1e8, 1)` from the session first; `%dopar%`
  iterations seed themselves with
  `withr::local_seed(seed + 1000L * model_i + task_i)` (one task per
  fold, or per fold x tunable combination), and the final training with
  `withr::local_seed(seed)`, so results do not depend on `ncores`.
  [`withr::local_seed()`](https://withr.r-lib.org/reference/with_seed.html)
  seeds correctly but in withr 3.0.2 never restores the previous state
  (its deferred restore calls
  [`on.exit()`](https://rdrr.io/r/base/on.exit.html) inside the deferred
  code), so it acts like
  [`set.seed()`](https://rdrr.io/r/base/Random.html);
  [`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html)
  does restore (checked 2026-12-09).
- [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
  draws the background samples (if more than 200; `bg_n` was an argument
  until 2026-12-10, removed at the user’s request, fixed at 200 inside
  the function) and runs
  [`kernelshap::kernelshap()`](https://rdrr.io/pkg/kernelshap/man/kernelshap.html)
  sequentially: its `parallel = TRUE` does not seed its workers, so its
  results would change between runs.
- Randomness inside a user-supplied `fold_construction_fun` that runs
  its own parallel workers is not covered.

### SHAP

- `compute_shap_values(model_trained, task_type)` explains the **final
  model** (trained on all training samples with `bestTune`) on all its
  training samples, which are also the background data. Classification:
  the caret `train` object and its `$trainingData`; survival:
  `$finalModel` and `$trainingData`.
- `$trainingData` always holds the final model’s features, so each
  feature has one fixed definition (custom-fold features are computed
  once on all training samples). For survival,
  [`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md)
  stores the custom `training_set` on the custom path and `df_all`
  (minus `strata`) on the standard path.
- The output data frame (samples x features) carries the model’s average
  prediction in `attr(, "baseline")`; baseline + row sums = the sample’s
  prediction.
- Fold models are not saved during CV: SHAP doesn’t use them.

### Output files (since 2026-12-07)

- Nothing is written to the working directory unless `return = TRUE`:
  then the CV plots
  ([`compute_cv_AUC()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_AUC.md),
  [`compute_cv_CINDEX()`](https://verapancaldilab.github.io/pipeML/reference/compute_cv_CINDEX.md))
  and prediction plots go to `output_dir` (default `"Results"`, created
  by
  [`output_file()`](https://verapancaldilab.github.io/pipeML/reference/output_file.md)).
  [`get_curves()`](https://verapancaldilab.github.io/pipeML/reference/get_curves.md)
  and
  [`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
  save only when given `output_dir` (default `NULL`;
  [`get_curves()`](https://verapancaldilab.github.io/pipeML/reference/get_curves.md)
  returns `invisible(list(ROC, PRC))`).

### Explanations (`R/shap.R`, since 2026-12-07)

- `get_model_predictor(model, task_type)` returns `fit`, `X` (training
  features) and `pred_fun`; it is the former body of
  [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
  moved as it was, now shared with
  [`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
  and
  [`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md).
  [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
  (200 background samples, not an argument).
- Permutation importance: classification AUROC by ranks
  (`auroc_rank()`), survival
  `survival::concordance(Surv ~ risk, reverse = TRUE)`; shuffles from
  the session’s random numbers. With `test_data`, `Test_features` is
  applied as in
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

### Performance Curves (`compute_prediction()` → `get_curves()`)

- AUROC/AUPRC are stored as `list(estimate, lower, upper)`: `estimate`
  is the value on the full test set, and the CI comes from 1000
  bootstrap resamples
  ([`bootstrap_auc()`](https://verapancaldilab.github.io/pipeML/reference/bootstrap_auc.md),
  drawn from the session’s random numbers: the CI changes between calls
  without [`set.seed()`](https://rdrr.io/r/base/Random.html)). Since
  2026-10-03 both bootstraps are stratified:
  [`bootstrap_auc()`](https://verapancaldilab.github.io/pipeML/reference/bootstrap_auc.md)
  resamples positives and negatives separately (before, a resample with
  one class gave NaN and
  [`quantile()`](https://rdrr.io/r/stats/quantile.html) stopped
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
  e.g. 20 test samples with 2 positives), and
  [`compute_cindex_ci()`](https://verapancaldilab.github.io/pipeML/reference/compute_cindex_ci.md)
  resamples events and censored samples separately (before, resamples
  without events were silently dropped by `na.rm = TRUE`).
- The shaded bands are pointwise 95% bootstrap bands.
  [`bootstrap_auc()`](https://verapancaldilab.github.io/pipeML/reference/bootstrap_auc.md)
  evaluates each resample’s curve on a 101-point grid with straight
  lines between consecutive points
  ([`roc_at_grid()`](https://verapancaldilab.github.io/pipeML/reference/roc_at_grid.md),
  [`prc_at_grid()`](https://verapancaldilab.github.io/pipeML/reference/prc_at_grid.md)),
  as
  [`get_curves()`](https://verapancaldilab.github.io/pipeML/reference/get_curves.md)
  draws the curves (`geom_line()`) and as AUROC/AUPRC are integrated
  (trapezoids), returned as `Curve_bands`. Before 2026-10-03 the ROC was
  read as a staircase (best sensitivity at FPR \<= x: band up to ~0.16
  below the drawn curve on diagonal segments from tied probabilities)
  and the PR curve at the next point (gap up to ~0.13 even without
  ties). `get_curves(roc_band, prc_band)` draws them under the curve;
  the LODO branch draws no band.
- Tied probabilities: the curves are built from cumulative TP/FP counts
  over samples sorted by decreasing probability
  ([`calculate_auc_roc_resample()`](https://verapancaldilab.github.io/pipeML/reference/calculate_auc_roc_resample.md),
  [`calculate_auc_prc_resample()`](https://verapancaldilab.github.io/pipeML/reference/calculate_auc_prc_resample.md),
  [`get_sensitivity_specificity()`](https://verapancaldilab.github.io/pipeML/reference/get_sensitivity_specificity.md)).
  Samples with the same probability get the counts at the end of their
  tie group (`stats::ave(tp, yes, FUN = max)`); without this,
  AUROC/AUPRC depend on the row order (a constant predictor scored 1 or
  0 with rows sorted by class).
  [`calculate_auroc()`](https://verapancaldilab.github.io/pipeML/reference/calculate_auroc.md)
  starts the curve at (0, 0) and
  [`calculate_auprc()`](https://verapancaldilab.github.io/pipeML/reference/calculate_auprc.md)
  at recall 0 with the precision of the first point, so a perfect model
  has AUPRC 1 and a constant one has AUPRC = prevalence.

### Outcome Alignment (deprecated `train_and_predict()`, `old_train_and_predict()`)

- Labels are taken from `coldata` by row name
  (`coldata[rownames(features_train), , drop = FALSE]`), so they follow
  the feature rows’ order; missing samples are an error. Never subset
  with `%in%` and then attach columns by position — that silently
  scrambled labels whenever feature rows weren’t in `coldata` order.

------------------------------------------------------------------------

## Bundled Example Datasets

| Dataset | Content |
|----|----|
| `data_example_classification` | Breast Cancer Wisconsin (from mlbench) |
| `data_example_survival` | Lung cancer survival (from survival package) |
| `counts_example` | Gene expression matrix — Gide et al. 2019 melanoma cohort (4.4 MB) |
| `coldata_example` | Metadata with anti-PD-1 therapy response labels for Gide cohort |

Access via `data(dataset_name)` after
[`library(pipeML)`](https://verapancaldilab.github.io/pipeML/).

------------------------------------------------------------------------

## Development Workflow

### Code Style

- 2-space indentation (configured in pipeML.Rproj)
- Roxygen2 for all exported function documentation
- Run
  [`devtools::document()`](https://devtools.r-lib.org/reference/document.html)
  after any signature or documentation changes (regenerates `man/` and
  `NAMESPACE`)
- Never edit `man/` or `NAMESPACE` directly

### Building & Checking

``` r

devtools::load_all()       # Load package in dev mode
devtools::document()       # Regenerate docs & NAMESPACE
devtools::check()          # Full R CMD check
devtools::build_vignettes() # Build vignettes
pkgdown::build_site()      # Rebuild docs website
```

### CI/CD (GitHub Actions)

- **R-CMD-check:** Runs on push/PR to main — tests macOS, Windows,
  Ubuntu across R devel/release/oldrel-1
- **pkgdown:** Auto-deploys website to `gh-pages` branch on push to main
  or release

### Testing

- `testthat` (v3) suite in `tests/testthat/`: helpers
  ([`check_numeric_features()`](https://verapancaldilab.github.io/pipeML/reference/check_numeric_features.md),
  hyperparameter grids, example data,
  [`ensure_caret()`](https://verapancaldilab.github.io/pipeML/reference/ensure_caret.md)),
  survival helpers (failed fits, empty `bestTune`, predictions without
  outcome,
  [`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md)
  exclusion of failed configurations) and end-to-end workflows
  (training, prediction, SHAP additivity/reproducibility; standard and
  custom folds).
- `test-models.R` (added 2026-12-07): model registry validation, grids,
  standard path with `methods`/`custom_models`/`tune_grids`/`stacking`
  (OOF rows used by the ensemble reproduce each resample’s AUROC, SHAP
  additivity of STACK), custom folds with 2 models and tunable
  arguments, deprecated aliases. The new model packages (ranger, pamr,
  spls, sda, naivebayes) are in Suggests.
- `test-lodo.R` (added 2026-12-07) covers the `R/lodo.R` helpers: pooled
  and within-cohort scaling, feature selection (`auc`, fallback to 2
  features), permutation chance level (p-values, max-T, rank AUROC) and
  the near-constant warning, and
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  end to end (within-cohort scaling, plain path, fold function with
  `test_construction_fun` and `fold_cohort_arg`). `make_cohorts()`
  shifts every feature by cohort.
- `test-explain.R` (added 2026-12-07): permutation importance, partial
  dependence, SHAP summary plot (survival part `skip_on_ci()`).
  `test-models.R` also covers
  [`calculate_scores()`](https://verapancaldilab.github.io/pipeML/reference/calculate_scores.md),
  selection by Brier, `CV_metrics` and
  [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  (standard path and tunable fold arguments).
- End-to-end tests are `skip_on_cran()`; the survival training test
  (several minutes) is also `skip_on_ci()`, so run
  [`devtools::test()`](https://devtools.r-lib.org/reference/test.html)
  locally before releasing.
- Tests run in a temporary working directory (`local_temp_wd()` in
  `helper-data.R`, which no longer creates `Results/`), since pipeML
  writes plots to `Results/` with `return = TRUE`.
- `test-output.R` (added 2026-12-07): nothing written to the working
  directory, plots in `output_dir`, the fallback for fold files written
  to the working directory, `test_construction_fun` (with
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and
  [`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)).
  `test-models.R` also covers random search.
- Vignettes a1-a4 are evaluated since 2026-12-09 (Bioconductor:
  BiocCheck warns at \>= 50% unevaluated chunks), with small settings
  (`k_folds = 3`, `n_rep = 1`, all models in a1/a3); `pipeML.Rmd`
  (install code), the a5 fold-function chunks (WGCNA on the Gide data,
  minutes per fold), the survival loops of a4, a2’s one-step survival
  training and a3’s survival SHAP section (uses `res_survival` of a2,
  static figure) stay `eval = FALSE`, as do a1’s covariates example (no
  clinical data) and `custom_models` example (`pls` not in Suggests).
  Building the vignettes takes a few minutes. Runnable examples on 16 of
  19 exported man pages (BiocCheck requires 80%; survival parts in
  `\dontrun`, since CI’s `--as-cran` runs `\donttest`).

------------------------------------------------------------------------

## Common Tasks

### Adding a new ML algorithm

1.  Add an entry at the end of
    [`ml_model_registry()`](https://verapancaldilab.github.io/pipeML/reference/ml_model_registry.md)
    (`R/model_registry.R`): name, caret method, grid key,
    `allow_parallel` (`FALSE` if the model has its own threads)
2.  Add its grid in
    [`get_tune_grid()`](https://verapancaldilab.github.io/pipeML/reference/get_tune_grid.md)
    (deterministic, from the data only)
3.  Add its package to Suggests, and document it in
    [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
    (`@param methods`, Details) and `a1_classification.Rmd`

### Adding a new metric

1.  Add calculation helper (follow
    [`calculate_auroc()`](https://verapancaldilab.github.io/pipeML/reference/calculate_auroc.md)
    pattern)
2.  Wire into
    [`calculate_cv_metrics()`](https://verapancaldilab.github.io/pipeML/reference/calculate_cv_metrics.md)
    and
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)

### Modifying the vignettes

Every exported function is shown in at least one article (2026-12-10):
a1 = training, cross-validation folds (`inner_cv` table), prediction
(`$Chance`),
[`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md),
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md),
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md),
[`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md),
the
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
options (grids, stacking, threshold, calibration, covariates/imputation,
scaling/feature selection), SHAP; a2 = the same for survival plus
[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
(`$KM`, `$AUC`); a3 = SHAP, permutation importance, partial dependence;
a4 =
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md);
a5 = a quick evaluated PCA-in-each-fold example and
[`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)/[`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md)
before the WGCNA walk-through. Deprecated functions have no section.
Each article has evaluated plots.

The vignettes follow multideconv’s layout: `pipeML.Rmd` is a short
landing page and each topic is an article `aN_<topic>.Rmd`, listed in
both the navbar `articles` menu and the `articles:` index of
`_pkgdown.yml`. A new article must be added in both places. Run
[`devtools::build_vignettes()`](https://devtools.r-lib.org/reference/build_vignettes.html)
to test locally. The pkgdown CI will publish on merge to main.

------------------------------------------------------------------------

## Notes & Gotchas

- The implementation is split by topic (see Repository Structure;
  `machine_learning.R` until 2026-12-07). Internal helpers are not
  exported — check NAMESPACE before assuming a function is public.

- caret must be *attached*, not just loaded: its `"knn"` model code
  calls `knn3()` without a namespace prefix, so a knn fit with
  `trainControl(method = "none")` fails with
  `could not find function "knn3"` otherwise. Classification entry
  points call the internal
  [`ensure_caret()`](https://verapancaldilab.github.io/pipeML/reference/ensure_caret.md).

- Bootstraps
  ([`bootstrap_auc()`](https://verapancaldilab.github.io/pipeML/reference/bootstrap_auc.md),
  [`compute_cindex_ci()`](https://verapancaldilab.github.io/pipeML/reference/compute_cindex_ci.md))
  draw from the session’s random numbers since 2026-12-09 (before: fixed
  seed 123 with
  [`withr::local_preserve_seed()`](https://withr.r-lib.org/reference/with_seed.html)).
  Survival CV evaluates folds with
  `predict_and_evaluate_survival(ci = FALSE)`: the bootstrap CI (about
  1.5 s per call, ~180 configurations per fold) was computed and
  discarded for every fit.

- Don’t add [`set.seed()`](https://rdrr.io/r/base/Random.html) calls
  anywhere in `R/` (Bioconductor); where a result must not depend on
  `ncores`, draw integer seeds from the session first and use
  [`withr::local_seed()`](https://withr.r-lib.org/reference/with_seed.html)/[`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html)
  (see Reproducibility).

- Roxygen markdown is enabled (`Roxygen: list(markdown = TRUE)`): write
  `95%`, not `95\%` (it becomes `\\%` in the Rd, which comments out the
  rest of the line; 7 such lines in `R/lodo.R`/`R/model_selection.R`
  fixed on 2026-12-09), and avoid `[a, b]`-style ranges in plain text
  (parsed as links). Run
  [`devtools::check_man()`](https://devtools.r-lib.org/reference/check_man.html)
  after doc edits.

- Bioconductor tarball limit 5 MB (2026-12-09: 4.43 MB): `data/*.rda`
  are xz-compressed (`tools::resaveRdaFiles(compress = "xz")`,
  counts_example 4.47 -\> 3.39 MB) and `.Rbuildignore` excludes
  `vignettes/Results`, `vignettes/pipeML_preview.html` and the
  README-only figures (`man/figures/MLpipeline*.png`, `pipeML.svg`;
  `logo.png` is used by the Rd). Check the size after adding data or
  figures.

- CRAN and Bioconductor don’t allow non-CRAN/Bioconductor dependencies
  (none since 2026-12-08, see Key Dependencies).

- `SummarizedExperiment` input (2026-12-08 to 2026-12-09) was removed at
  the user’s request: features are given as a table.

- Survival models need the `censored` package (in Suggests) to register
  parsnip’s “censored regression” engines. Every survival entry point
  calls the internal
  [`ensure_censored()`](https://verapancaldilab.github.io/pipeML/reference/ensure_censored.md),
  which loads its namespace; users don’t need
  [`library(censored)`](https://github.com/tidymodels/censored).
  Survival formulas must use `survival::Surv(...)`, not bare `Surv(...)`
  — the bare form only works when some other package happened to attach
  `survival`.

- Survival risk score documented for users (2026-12-10, user’s request)
  in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  Details (“Survival risk score”: higher = event expected sooner; scale
  per model: Cox/STACK linear predictor = log relative hazard, flexsurv
  -linear predictor, trees -predicted time; not comparable across models
  or folds; C-index definition) and a2 section “What the risk score
  means”, with pointers from
  [`?compute_prediction`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
  [`?pipeml_fit`](https://verapancaldilab.github.io/pipeML/reference/pipeml_fit.md),
  [`?compute_shap_values`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md),
  [`?plot_survival_performance`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
  and a3. Prediction types checked 2026-12-10: Cox, glmnet and flexsurv
  use `linear_pred`; partykit tree, rpart bagging and aorsf have only
  `time`/`survival`, so they use `time`.

- censored \>= 0.4.0 returns `NA` for `type = "time"` when a sample’s
  survival curve stays above 0.5 (median not reached; seen with
  `bag_tree_rpart`, 16 of 167 lung samples).
  [`predict_and_evaluate_survival()`](https://verapancaldilab.github.io/pipeML/reference/predict_and_evaluate_survival.md)
  replaces it with the largest training time
  (`workflows::extract_mold(fit)$outcomes`), i.e. the lowest risk
  (2026-12-11; found when the pkgdown CI, with censored 0.4.0, failed in
  [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  while local censored 0.3.5 gave no NA).

- Direction of survival predictions: parsnip/censored return every
  prediction type as “higher = longer survival”, including `linear_pred`
  of Cox models (`censored:::predict_linear_pred._coxph()` negates the
  log hazard by default, `increasing = TRUE`).
  [`yardstick::concordance_survival_vec()`](https://yardstick.tidymodels.org/reference/concordance_survival.html)
  expects that direction, so
  [`predict_and_evaluate_survival()`](https://verapancaldilab.github.io/pipeML/reference/predict_and_evaluate_survival.md)
  computes the C-index first and only then negates all predictions into
  risk scores (higher = higher risk), which is what `preds`, the
  Kaplan-Meier risk groups and the survival SHAP values use. Before
  2026-10-02 nothing was negated (the `pred_type` set inside the
  `tryCatch` handlers never reached the outer variable), so “High risk”
  labelled the longest survivors.

- `multideconv` is a remote (GitHub) dependency — not on CRAN.
  Installation requires
  `remotes::install_github("VeraPancaldiLab/multideconv")`.

- SHAP computation via
  [`kernelshap::kernelshap()`](https://rdrr.io/pkg/kernelshap/man/kernelshap.html)
  can be memory-intensive on large datasets (it predicts on (feature
  subsets x background samples) rows per sample; kernelshap warns when
  this exceeds 2e5).

- xgboost \>= 3 breaks caret’s own `"xgbTree"` model (the booster is an
  ALTREP object: `modelFit$xNames <- ...` fails with “ALTLIST classes
  must provide a Set_elt method”). All
  [`caret::train()`](https://rdrr.io/pkg/caret/man/train.html) calls
  that may get `"xgbTree"` go through the internal
  [`caret_train()`](https://verapancaldilab.github.io/pipeML/reference/caret_train.md),
  which substitutes
  [`xgbtree_model()`](https://verapancaldilab.github.io/pipeML/reference/xgbtree_model.md)
  (booster stored in `modelFit$booster`) and resets `$method` to
  `"xgbTree"`. Use
  [`caret_train()`](https://verapancaldilab.github.io/pipeML/reference/caret_train.md)
  for any new call site.

- caret 7.1-0 (CI, 2026-12-11) changed `xgbTree`: new hyperparameters
  `lambda`/`alpha` (with `defaults`, so `finalModel$tuneValue` had
  columns `bestTune` lacked: test-workflows failed on every CI job),
  `loop`/`sort` that use them, random grid drawing them, and a `check`
  requiring xgboost \>= 3.
  [`xgbtree_model()`](https://verapancaldilab.github.io/pipeML/reference/xgbtree_model.md)
  keeps the 7 old parameters, drops `defaults`/`check`, filters caret’s
  grid, and has its own base-R `loop` (identical to caret 6.0.94’s,
  checked) and `sort`;
  [`model_grid()`](https://verapancaldilab.github.io/pipeML/reference/model_grid.md)
  uses
  [`xgbtree_model()`](https://verapancaldilab.github.io/pipeML/reference/xgbtree_model.md)
  for xgbTree. Tested with caret 6.0.94/xgboost 1.7 and caret
  7.1/xgboost 3.2.

- CI (R 4.5.3, all OS, 2026-12-11): `test-survival-helpers.R` “survival
  predictions are risk scores” got a `pipeML_fit_error` from
  [`compute_ml_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_ml_survival.md)
  (cox_ph or partykit); not reproduced locally with censored 0.4.0,
  parsnip 1.7.0, partykit 1.3-2, caret 7.1. The test now `fail()`s with
  the fit’s error message, to read on the next CI run.

- XGBoost parallel contention: when running in parallel, XGBoost nthread
  is set to 1 internally to prevent nested parallelism crashes.

- The `docs/` directory is gitignored — pkgdown output is built and
  deployed by CI only.

- `compute_shap_values(model_trained, ...)` takes `res` (a `pipeml_fit`)
  or `res$Model` from
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (for classification, the caret `train` object). It stops with a clear
  error if given another object (e.g. `res$ML_Models`).

- The C-index plot uses the same helper as the classification plots
  ([`plot_cv_metric()`](https://verapancaldilab.github.io/pipeML/reference/plot_cv_metric.md),
  mean +/- SD).

- Survival CV,
  [`aggregate_results()`](https://verapancaldilab.github.io/pipeML/reference/aggregate_results.md):
  a configuration is excluded if its fit failed or its C-index is `NA`
  (e.g. a held-out fold without events) in at least one resample, with a
  message, so all configurations are summarized over the same resamples.
  Before 2026-10-03 an `NA` C-index was silently dropped
  (`na.rm = TRUE`).

- Survival LODO:
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  /
  [`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
  now pass `LODO` and `batch_id = "dataset"` to
  [`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md),
  which builds cohort x event stratified folds and then drops `dataset`
  and `strata`, so the cohort is not a predictor. Before 2026-09-28,
  survival LODO never built cohort folds: text cohort labels crashed and
  numeric labels were silently used as a predictor.

## Known Issues / TODO

### Open bugs

- Cosmetic: on precision-recall plots, the curve’s final vertical drop
  at recall = 1 (to precision = prevalence) falls below the confidence
  band, which ends at the first threshold reaching full recall.

### Performance

- **[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)’s
  cost depends on the model’s prediction speed and on the number of
  background samples**: it runs one
  [`kernelshap::kernelshap()`](https://rdrr.io/pkg/kernelshap/man/kernelshap.html)
  call on the final model (sequential), whose cost grows with samples x
  background samples (quadratic up to 200 background samples). Measured
  on 73 samples x 118 features (2026-12-08): `glmnet` 47 s (fastshap
  `nsim = 100`: 19 s), `xgbTree` 41 s (fastshap: 18 s); same ranking as
  fastshap (correlation of mean \|SHAP\| 1.000). The number of
  background samples is fixed at 200 (user’s decision, 2026-12-10).
