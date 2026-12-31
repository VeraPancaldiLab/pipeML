# Changelog

## pipeML (development version)

### New features

- `train_models(shuffle_labels = TRUE)` reruns the whole pipeline (all
  models, tuning and selection) on shuffled training labels (within each
  cohort with `batch_var`) `n_shuffles` times (default 100) and stores
  the cross-validation AUROC (C-index) of each shuffle in
  `res$Label_shuffle`;
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  adds the test AUROC (C-index) of each shuffle (`$Label_shuffle`):
  mean, SD, percentiles and the p-value of the real model (smallest
  p-value `1 / (n_shuffles + 1)`).
  [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
  draws them (`$Shuffle`).
  `compute_label_shuffle(res, features_train, n_shuffles)` does the same
  for a model already trained, without training it again. Not available
  in
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).
- `train_models(baselines = )`: baseline models (column names of the
  features, e.g. a signature or the clinical covariates, or a data frame
  of other variables) trained with the same folds, models, tuning and
  selection rule as the main model.
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  return `Baseline_comparison`: the test AUROC (C-index) of each model
  and the paired bootstrap difference with the main model, with its 95%
  interval and p-value (per held-out cohort and pooled for
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)).
  [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
  draws it. Without `baselines`, nothing changes.
- [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
  returns a named list: the bars with 95% intervals (`AUROC` or
  `CINDEX`), the ROC curves of every model with 95% pointwise bootstrap
  bands (`ROC`, classification) or the Kaplan-Meier curves of the risk
  groups of every model with their 95% confidence bands (`KM`,
  survival), and `Shuffle` with `shuffle_labels = TRUE`.
- `train_models(independent_features = )` and
  `compute_lodo(independent_features = )`: with `custom_features`, names
  of numeric columns measured on each sample alone (e.g. the expression
  of PD-L1) that skip the fold function and are added to the features it
  builds, in each fold and in the test samples. They are ordinary
  features (penalized, selected and scaled), unlike `covariates`.
  Example in the custom cross-validation article (multideconv subgroups
  with immunotherapy biomarkers).
- [`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md)
  only builds the scores learned on the training samples (chemokines,
  Davoli_IS, RIR); the per-sample easier scores (CYT, IFNy, TLS, …) are
  given as columns of the features in `independent_features`. The
  internal `per_sample` mechanism of the fold functions was removed.
- `prepare_celltfusion_folds(tfs, pathways)`: precomputed TF activities
  (not scaled, from each sample alone) are not recomputed in every fold;
  with `batch_var` they are z-scored within the training cohorts of each
  fold, as `CellTFusion()` does. Its `...` was replaced by the
  `CellTFusion()` arguments that change the features, with the same
  defaults; only those of the TF network and of the cell groups can be
  tuned.
- Every `prepare_*_folds()` function stops when `tunable` names an
  argument that does not take a single value (gene sets, networks,
  views, input matrices, …), with the list of the tunable ones. Every
  help page has an example with
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  and
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).
- [`combine_folds()`](https://verapancaldilab.github.io/pipeML/reference/combine_folds.md)
  joins several fold functions made with
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)
  or `prepare_*_folds()` (e.g. multideconv subgroups and CellTFusion
  cell groups): in each fold every one builds its global dataset
  features on the training samples, side by side; optional `columns` per
  function; their tunable parameters are tuned together. Per-sample
  features stay in `independent_features`.
- [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md):
  the bars show a bracket from the main model to each baseline with the
  difference and its significance stars; the subtitle names the test
  (two-sided paired bootstrap, 1000 stratified resamples).
- Classification with `custom_features` uses `ncores` (or the
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)):
  every model of every fold is trained in parallel (XGboost and RANGER
  with one thread each), with the same results as sequentially.
  `future.apply` added to Imports.
- `compute_lodo(save_dir = )`: the results of each held-out cohort are
  saved as soon as it finishes, and a run that was stopped continues
  where it stopped (cohorts already saved are read, not trained again).
  The trained models are then kept in these files only, not in memory
  (`Models` is `NULL`).
- [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  scales the features within each cohort by default
  (`scaling = "within_cohort"`, was `"pooled"`); the deprecated
  [`compute_LODO.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
  keeps `"pooled"`.
- `plot_shap_summary(type = )` draws, besides the beeswarm plot
  (default), a bar plot of the mean absolute SHAP values (`"bar"`), a
  waterfall plot of one sample (`"waterfall"`, `sample`) and a
  dependence plot of one feature (`"dependence"`, `feature`). The SHAP
  article shows each one with its interpretation, and explains how to
  read a partial dependence plot.
- [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
  and
  [`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md)
  are internal:
  `train_models(impute, feature_selection, scaling, covariates)` and
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  apply them, and
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)/[`predict()`](https://rdrr.io/r/stats/predict.html)
  build the test features.
- Articles renamed (Classification tasks, Survival tasks, Interpreting
  models with SHAP values, Multi-cohort analysis, Leakage-aware custom
  cross-validation, Prebuilt fold functions for omics data, Baselines
  comparisons); new “Baselines comparisons”; shuffled labels in the
  classification article; metrics (AUROC, AUPRC, Brier score, log-loss)
  defined; progress messages hidden; “Prebuilt fold functions for omics
  data” follows the paper’s table; every article is shorter, and the
  survival article shows each option of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  with an example.

### Bug fixes

- Trained models no longer keep a reference to pipeML’s internal objects
  (every fold model, the fold function and its data): a
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  result saved for one held-out cohort went from 3.9 GB to the size of
  its models and data.

- Parallel runs need `future (>= 1.80.0)` and
  `future.apply (>= 1.21.0)`: older versions (future 1.49.0 to 1.76.0)
  sent every task to each worker, so a worker’s memory grew with the
  number of folds x models (out of memory with 16 models on large data).

- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (classification): a model none of whose hyperparameter combinations
  has class probabilities in every fold (e.g. an SVM in small folds) is
  excluded with a warning; the run stopped with “No hyperparameter
  combination could compute class probabilities in every fold”.

- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (classification): every model fit has its own seed, drawn from one
  base seed of the run (as in survival): one per fold and hyperparameter
  setting in the cross-validation (caret’s resample seeds), one for the
  final fits. The random models (`RF`, `RANGER`, `BAG`, `XGboost`, …) no
  longer depend on the random numbers used by a fold construction
  function or by the other models: with the same features, the
  cross-validation and the final models are the same with and without
  `custom_features`. Results of random models change compared with
  earlier versions (same
  [`set.seed()`](https://rdrr.io/r/base/Random.html)).

- `prepare_nmf_folds(seed = 123)`: NMF starts from the same seed in
  every fit (it started from a random point, so the factors depended on
  the random numbers of the session, also for the final model).

- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  with `custom_features` (classification): a model that cannot be fitted
  in a fold (e.g. `SPLSDA` with its sparsest `eta`, “infinite or missing
  values in ‘x’”) no longer stops the whole training: that
  hyperparameter combination is excluded with a warning, as caret does
  in its own resampling and as the survival models already did.

- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  with `custom_features`: `mtry` of the random forests (`RF`, `RANGER`)
  is chosen on the features of the folds; when the features built on all
  training samples are fewer, it is now capped at their number for the
  final model (ranger stopped with “mtry can not be larger than number
  of variables”). `bestTune` keeps the value selected in
  cross-validation.

## pipeML 0.0.3

Results of this version can differ from those of version 0.0.2, even
with the same seed: the default models and the hyperparameter grids
changed, and the random numbers are drawn differently. To reproduce an
analysis run with version 0.0.2, install it with
`pak::pkg_install("VeraPancaldiLab/pipeML@v0.0.2")`.

### Breaking changes

- The cross-validation metrics are always summarized by their mean and
  SD across folds, each fold weighted equally: hyperparameter tuning,
  model selection, `CV_metrics`,
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), `autoplot()`, the
  leaderboard,
  [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
  and
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  all use the same values (`cv_summary` removed; before, the default was
  the median and MAD, with larger folds weighing more). `AUROC_median`
  and `AUPRC_median` are removed: `CV_metrics` has the mean and SD of
  every metric (`Mean_AUROC`, `SD_AUROC`, …). Survival: `C_index_median`
  is removed:
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  returns `CV_metrics` for survival too (`model`, `Mean_CINDEX`,
  `SD_CINDEX`), as [`summary()`](https://rdrr.io/r/base/summary.html)
  does.
- Simpler functions with fewer arguments. The old functions still work,
  with a deprecation warning, and translate their old arguments (see
  `?pipeML-deprecated`):
  - [`compute_features.training.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
    is now
    [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
    and
    [`compute_LODO.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
    is now
    [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).
  - Training and prediction are always two separate steps:
    [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
    then
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).
    [`train_and_predict()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
    (formerly
    [`compute_features.ML()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md))
    is deprecated.
  - The task type and the positive class are stored at training:
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
    [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md),
    [`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
    and
    [`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md)
    no longer have `task_type`, and
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
    [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
    and
    [`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
    no longer have `positive_class`.
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    takes the output of
    [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
    (`res`), not one of its models (`res$Model`).
  - [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
    predicts each held-out cohort with every trained model (`all_models`
    removed; `Selected` marks the model selected by the inner
    cross-validation) and holds out every cohort (`held_out` removed).
    `feature_selection = "auc"` keeps 20 features (`n_features` removed,
    also from
    [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)).
    The chance levels of
    [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md),
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
    [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
    and
    [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
    always use 1000 permutations (`n_perm` removed).
  - [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    returns the same elements for classification and survival:
    `Performance` (one row per metric: `Estimate`, 95% CI
    `Lower`/`Upper`, and `Baseline`, the value of a model without
    information; classification AUROC, AUPRC, Brier, LogLoss; survival
    CINDEX, IBS), `Predictions` (one row per sample: classification
    `no`, `yes`, predicted class `group`, `observed`; survival `risk`,
    risk `group`, `time`, `event`), `Threshold_metrics` (classification:
    sensitivity, specificity, PPV, NPV, balanced accuracy, F1 and MCC at
    the decision threshold, with 95% CI; survival: threshold, group
    sizes, hazard ratio and log-rank p-value) and `Chance_pvalue`, plus
    `Confusion` (classification) and `Time_metrics` (survival). They
    replace `AUC`, `Scores`, `preds`, `c_index`, `c_index_lower`,
    `c_index_upper`, `ibs`, `ibs_lower`, `ibs_upper`, `ibs_reference`,
    `Risk_groups`, `Risk_group` and `time_metrics`.
  - [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md):
    `Custom_outputs` (custom output of each model, with tunable fold
    arguments) is now `Custom_output_per_model`.
  - Survival: `train_models(threshold = NULL)` now means `"median"`: the
    risk groups are always defined at training (median risk score of the
    training samples), never on the test samples.
  - [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
    no longer has `bg_n` (always at most 200 background samples).
  - The per-sample vectors (`target_var`, `time_var`, `event_var`,
    `batch_var`, `cohort`) must have one value per row of the features;
    named vectors must name the same samples as the row names, in the
    same order (error otherwise).
  - [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md):
    the permutation p-value against chance is a column of `Performance`
    (`Chance_pvalue`, next to `Baseline`) for every metric, instead of a
    separate element for the AUROC (C-index) only: label permutations
    for AUROC, AUPRC and C-index, bootstrap against the baseline for
    Brier, LogLoss and IBS.
  - `compute_lodo()$Pooled_metrics` gives each model over all held-out
    cohorts (column `Model`), instead of the selected model of each
    cohort pooled together.
  - `compute_lodo()$Performance` has the columns of
    `compute_prediction_models()$Summary` (plus `Cohort`): `Test_AUROC`
    (was `AUROC`), `CV_AUROC` (was `Inner_AUROC`), `Test_Sensitivity`,
    `Test_HR`, …, and now also the test AUPRC (survival: IBS). P-value
    columns end in `_pvalue` (`Chance_pvalue`, `Difference_pvalue`,
    `Logrank_pvalue`);
    [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
    no longer has `Difference`; `Algorithm` is removed.
  - Survival models of
    [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
    have the element names of a caret model of classification:
    `finalModel` (was `Model_object`), `resample` (was
    `Resample_matrix`; now one row per resample, columns `CINDEX` and
    `Resample`), `results` (was `Results_folds`) and `pred` (was
    `Prediction_folds`). `results` has `Mean_<metric>` and `SD_<metric>`
    per hyperparameter combination in both tasks, and `pred` only the
    out-of-fold predictions (`yes` for classification, `risk` for
    survival).
  - [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    no longer lists `Metrics` (the points of the ROC and
    precision-recall curves) and `Curve_bands` (their bootstrap bands):
    they are only used by
    [`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
    and are kept as attributes (`attr(pred, "metrics")`,
    `attr(pred, "curve_bands")`).
  - The cohort folds are used when `batch_var` is given (`LODO`
    removed).
  - `output_dir` replaces `return`, `file_name` and the plot sizes:
    plots are saved in `output_dir` when it is given, and nothing is
    written otherwise.
  - `custom_features` replaces `fold_construction_fun`,
    `fold_construction_args_fixed`, `fold_construction_args_tunable`,
    `test_construction_fun` and `fold_cohort_arg`: either a fold
    construction function, or a list with `build`, `fixed`, `tunable`,
    `test` and `cohort_arg`. With a `test` function,
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    always builds the test features from the raw test data.
  - `random_search` (a number of combinations per model) replaces
    `search` and `tune_length`.
  - `threshold` takes `0.5`, `"youden"`, `c(sensitivity = 0.9)` or
    `c(specificity = 0.9)` (`threshold_target` removed).
  - [`compute_permutation_auroc()`](https://verapancaldilab.github.io/pipeML/reference/pipeML-deprecated.md)
    is deprecated: the chance level of the AUROC (C-index for survival)
    is returned by
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    (`$Chance_pvalue`),
    [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md),
    [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
    and
    [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md).
  - Removed: `seed` (call
    [`set.seed()`](https://rdrr.io/r/base/Random.html) first),
    `preprocess`, `trait.positive` (now `positive_class`), `file.name`,
    `constant_sd`, `n_groups` in
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    (still in
    [`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)),
    `build_features`, `max_runtime_mins`, and the `SummarizedExperiment`
    input (features are given as a table).
    [`get_curves()`](https://verapancaldilab.github.io/pipeML/reference/get_curves.md)
    is no longer exported:
    [`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
    draws the curves of a
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    output.
  - One plot function per task, taking the output of
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
    [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
    or
    [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
    [`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
    (ROC and precision-recall curves) and
    [`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md),
    which now takes that output instead of `df_test` and `prediction`
    (the observed times and events are taken from it) and returns the
    Kaplan-Meier curves of the risk groups (`$KM`) and the
    time-dependent AUC (`$AUC`).
- The preprocessing filters were removed: near-constant features and one
  of each pair of features with \|r\| \> 0.9 are no longer removed
  (before, by default, once before the cross-validation or inside each
  fold with a custom fold function). The models receive every feature
  given; results change for analyses that had redundant or near-constant
  features.
- pipeML no longer sets the random seed (Bioconductor rule): call
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  and the other functions to reproduce their results. The folds, the
  random models, the seeds of the parallel workers and the bootstrap and
  permutation resamples are all drawn from the random numbers of the
  session, so the results do not depend on `ncores`. The confidence
  intervals of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  therefore change between calls unless
  [`set.seed()`](https://rdrr.io/r/base/Random.html) is called first.
- Classification trains 16 models by default instead of 11 (see below),
  so another model may be selected.
- Both cross-validation paths (with and without custom features) use the
  same hyperparameter grids. Before, the standard path used caret’s
  default grids.
- The GLMNET grid uses `alpha` 0.25, 0.5 and 0.75. Before, it was 0 and
  1, the same models as RIDGE and LASSO.
- pipeML no longer creates `Results/` when it is loaded, and writes
  nothing to the working directory unless `output_dir` is given. The
  fold construction function is run in a temporary working directory, so
  its fold files (still written to the relative `Results/`) never mix
  with those of another run; files it reads must be given with absolute
  paths.
- [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  always returns the trained models (`keep_models` removed), and its
  inner folds are stratified by cohort.

### New features

- Classification and survival have the same options: choice of models
  and grids, random search, leave-one-cohort-out inner cross-validation,
  stacked ensemble, decision threshold, clinical covariates, imputation,
  feature selection and scaling inside the folds, leaderboard,
  prediction with every model,
  [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md),
  permutation chance level and
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).
  Calibration is for classification only.
- Five classification models: `RANGER` (random forest, ranger), `PAM`
  (nearest shrunken centroids), `SPLSDA` (sparse PLS discriminant
  analysis), `SDA` (shrinkage discriminant analysis) and `NAIVE_BAYES`.
  Their packages are suggested: a model whose package is not installed
  is skipped with a warning.
- `methods` chooses the models to train and `tune_grids` replaces the
  grid of a model (classification and survival); model names can be
  given in any case (`"lasso"`). `custom_models` adds any caret model
  (classification). The default grids are listed in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md).
- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  gains `scaling` and `feature_selection`, learned inside each fold as
  in
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).
- `random_search` tunes each model on random hyperparameter
  combinations, drawn once so that they are the same in every fold. A
  model given a grid in `tune_grids` or `custom_models` keeps that grid.
- `stacking = TRUE` adds a stacked ensemble of the trained models
  (`STACK`), ranked with the other models: classification, a logistic
  regression with non-negative weights on their out-of-fold
  probabilities; survival, an elastic-net Cox model with non-negative
  weights on their out-of-fold risk scores. Not available when the
  custom features have tunable arguments.
- Survival: `inner_cv = "leave_one_cohort_out"`, and
  `threshold = "median"`, `"logrank"` or a risk score to split new
  samples into a low-risk and a high-risk group (the percentile of the
  out-of-fold risk scores applied to the final model).
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  returns the hazard ratio of the high-risk group and the log-rank
  p-value (`Threshold_metrics`), the time-dependent AUC and Brier score
  at follow-up times (`eval_times`, by default the quartiles of the
  training event times; `Time_metrics`) and the integrated Brier score
  (`IBS` in `Performance`), with 95% bootstrap confidence intervals and
  the integrated Brier score of the Kaplan-Meier curve of the training
  samples as baseline.
- Multi-cohort validation:
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  (outer leave-one-dataset-out loop, classification and survival),
  [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
  (feature selection and scaling learned inside each fold) and
  [`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md).
- [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  returns the chance level of the test AUROC (C-index): the value
  reached when the outcomes of the test samples are shuffled (1000
  times): the permutation p-value `$Chance_pvalue`.
- More metrics: `metric` can also be `"Brier"` or `"LogLoss"`. All the
  metrics are computed in every resample (`$resample`, `$results`) and
  summarized for every model in `CV_metrics`.
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  returns them on the test set (`Performance`), with the balanced
  accuracy, F1 score and MCC at the model’s decision threshold
  (`Threshold_metrics`); these are not computed in cross-validation,
  where they could only be taken at 0.5 (the threshold is chosen
  afterwards on the same out-of-fold predictions).
- [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  compares the trained models: p-value of the difference of each one
  with the selected model from the corrected resampled t-test (Nadeau
  and Bengio 2003, `Difference_pvalue`), and the permutation p-value of
  the out-of-fold AUROC (C-index) against chance, adjusted for picking
  the best model (`Chance_pvalue`).
- [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
  applies every trained model to the test samples and compares their
  cross-validation and test performance, with a permutation p-value
  against chance adjusted for the number of models compared
  (`Chance_pvalue`, also in `compute_lodo()$Performance`).
  [`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
  (ROC and precision-recall curves) and
  [`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
  (Kaplan-Meier curves and time-dependent AUC) draw one or several
  models, and
  [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
  makes another trained model the selected one.
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  predicts each held-out cohort with every model. A model chosen from
  its test performance has an optimistic test performance: see
  [`?select_model`](https://verapancaldilab.github.io/pipeML/reference/select_model.md).
- Explanations beyond SHAP values:
  [`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md),
  [`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
  and
  [`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md).
  [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
  stores the feature values of the samples in `attr(, "features")`.
- [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  warns when the predicted probabilities of the test samples are nearly
  constant.
- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  returns an object of class `pipeml_fit` (still the same list) with
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and `autoplot()`
  methods, accepted directly by the other functions
  (e.g. `compute_shap_values(res)`).
- `calibrate = TRUE` (classification) calibrates the predicted
  probabilities of the selected model by Platt scaling, learned on its
  out-of-fold predictions and applied by
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html). The ranking
  of the samples (AUROC, AUPRC) does not change; Brier score and
  log-loss do.
- `threshold` (classification) chooses the decision threshold of the
  selected model on its out-of-fold predictions.
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  returns the sensitivity, specificity, predictive values and balanced
  accuracy of the test samples at that threshold with bootstrap
  confidence intervals (`Threshold_metrics`) and the confusion counts
  (`Confusion`).
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  reports the threshold, sensitivity and specificity of each held-out
  cohort and the metrics over all held-out cohorts (`Pooled_metrics`).
- `covariates` names clinical variables (age, sex, stage, …) that are
  always kept as predictors: the fold construction function does not
  receive them, and feature selection never removes them. Categorical
  covariates are coded as one 0/1 column per level except the first (the
  reference level). The glmnet models (LASSO, RIDGE, GLMNET, elastic-net
  Cox) do not penalize them.
- `impute = "median"` fills missing values with the medians of the
  training samples of each fold, instead of stopping. The medians of all
  training samples are used for the test samples.
- Parallel computing uses the `future` framework (`doFuture`) instead of
  `doParallel`. `ncores` works as before; with `ncores = NULL`, pipeML
  uses the plan set with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html),
  so the same code runs on several local cores
  (`future::plan(future::multisession, workers = 4)`) or on a computing
  cluster (for example Slurm with `future.batchtools`). Results do not
  depend on the plan.
- SHAP values are computed with `kernelshap` (CRAN) instead of
  `fastshap`, which was archived from CRAN.
  [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
  uses at most 200 background samples (drawn at random with more
  training samples). On 73 samples x 118 features the feature ranking is
  the same as with `fastshap`, at about 2.4 times the computing time;
  the values are not identical. pipeML no longer depends on any package
  outside CRAN.
- `fold_features(fit, project, fixed, tunable, sample_data)` makes the
  `custom_features` of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  from two functions: `fit()` learns an analysis on the training samples
  of a fold (it can also take their outcome `y` and their `cohort`), and
  `project()` builds the same features for other samples. It runs them
  in each fold and for the final model, writes the fold files, checks
  the features returned, and stops with the fold’s name if a step fails.
  Features are given to `fit()` and `project()` with their own names
  (e.g. HLA-A), and to the models with syntactic names.
- `scaling = "combat"` in
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (needs `batch_var`),
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  and
  [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md):
  batch effects between cohorts removed by ComBat (parametric empirical
  Bayes, as [`sva::ComBat()`](https://rdrr.io/pkg/sva/man/ComBat.html),
  without depending on sva), learned on the training samples of each
  fold; a cohort not seen in training is corrected with its own location
  and scale, from its features only.
- Ready-made fold functions, made with
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md),
  for analyses that use the other samples or the outcome:
  [`prepare_pca_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_pca_folds.md),
  [`prepare_nmf_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_nmf_folds.md),
  [`prepare_wgcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wgcna_folds.md),
  [`prepare_wtcna_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_wtcna_folds.md)
  (CellTFusion’s TF modules),
  [`prepare_mofa_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_mofa_folds.md),
  [`prepare_gsva_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_gsva_folds.md)
  (GSVA, ssGSEA, z-score and PLAGE scored against the training samples,
  on your own gene sets or on KEGG, REACTOME, Hallmark or PROGENy by
  name; GSVA by [`GSVA::gsva()`](https://rdrr.io/pkg/GSVA/man/gsva.html)
  on the training samples plus one new sample at a time),
  [`prepare_deg_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_deg_folds.md)
  (limma, limma-voom, edgeR or DESeq2, optionally summarized by ORA or
  GSEA gene sets: your own, or KEGG, REACTOME, Hallmark or PROGENy by
  name),
  [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md)
  (differentially active TFs: a decoupleR statistic on the DE signature,
  permutation p-values, as BioinfoTools’ `compute.TFs.activity.DEG()`;
  CollecTRI by default),
  [`prepare_moon_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_moon_folds.md)
  (COSMOS/MOON: differentially active TFs, found as in
  [`prepare_differential_TFs_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_differential_TFs_folds.md),
  are the anchors; each sample’s MOON scores of the anchors and of the
  upstream nodes are its features),
  [`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md)
  (easier’s immune response scores; chemokines, Davoli_IS and RIR
  learned on the training samples; the scores of one sample alone
  computed once, before the folds),
  [`prepare_racing_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_racing_folds.md)
  (RaCInG), and
  [`prepare_multideconv_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_multideconv_folds.md)
  and
  [`prepare_celltfusion_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_celltfusion_folds.md)
  (moved from multideconv and CellTFusion). Their packages are
  suggested, not required.

### Documentation

- The vignettes are split into articles (classification, survival,
  interpreting models, multi-cohort validation, custom folds), with a
  short “Get started” page. Every exported function is shown in at least
  one article, the examples are evaluated, and the deprecated functions
  are no longer described.

### Bug fixes

- Survival models predicting a time (bagged trees, conditional inference
  tree, oblique random forest): with censored \>= 0.4.0, a sample whose
  median survival is not reached got no prediction (NA), which stopped
  [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md).
  It now gets the longest observed time of the training samples (the
  lowest risk).
- [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  did not find the selected model when the custom features had a test
  function.
- With custom features, the features of the final models (all training
  samples) are built once, or once per combination of tunable feature
  parameters, instead of once per model (16 times by default). With a
  fold function that uses random numbers, all models now get the same
  features, and the final models can differ slightly from pipeML 0.0.2.
- With tunable feature parameters and 3 models or fewer, the fold
  results were read with the wrong structure.
- caret 7.1-0 added the hyperparameters `lambda` and `alpha` to its
  `xgbTree` model: the XGBoost model of pipeML keeps the same 7
  hyperparameters with every version of caret.

### Internal

- Fewer dependencies: `reshape2` and `tune` are no longer imported, and
  `tidyverse`, `tidymodels`, `cowplot`, `recipes` and `coin` are no
  longer suggested (none was used). The packages of the models are
  suggested: install pipeML with
  `pak::pkg_install("VeraPancaldiLab/pipeML", dependencies = TRUE)` to
  get all of them.

- `R/machine_learning.R` was split into files by topic, without changing
  the code.

- Tests for
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  and for the survival options.
