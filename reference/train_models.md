# Train machine learning or survival models with custom cross-validation

Trains several models with repeated k-fold cross-validation and
hyperparameter tuning, selects the best one and trains it on all
training samples. Classification (two classes) and survival tasks are
supported, with:

- stratified k-fold cross-validation, stratified by cohort too when
  `batch_var` is given;

- leave-one-cohort-out cross-validation (`inner_cv`);

- features built inside each fold by a user function
  (`custom_features`), so that global dataset features (computed from
  several samples at once) do not leak information from the validation
  samples.

Predict new samples with
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

## Usage

``` r
train_models(
  features_train,
  task_type = c("classification", "survival"),
  target_var = NULL,
  positive_class = NULL,
  time_var = NULL,
  event_var = NULL,
  metric = NULL,
  k_folds = 10,
  n_rep = 5,
  batch_var = NULL,
  inner_cv = c("kfold", "leave_one_cohort_out"),
  methods = NULL,
  custom_models = NULL,
  tune_grids = NULL,
  stacking = FALSE,
  random_search = NULL,
  custom_features = NULL,
  independent_features = NULL,
  scaling = c("none", "pooled", "within_cohort", "combat"),
  feature_selection = c("none", "auc", "lasso", "boruta"),
  covariates = NULL,
  impute = c("none", "median"),
  calibrate = FALSE,
  threshold = NULL,
  ncores = NULL,
  output_dir = NULL,
  baselines = NULL,
  shuffle_labels = FALSE,
  n_shuffles = 100
)
```

## Arguments

- features_train:

  A data frame (or matrix) of numeric features, with samples in rows and
  features in columns (with `custom_features`, the input of the fold
  function, e.g. gene expression, from which it builds the features in
  each fold). Covariate columns named in `covariates` can be of any
  type. Missing values stop the training unless `impute = "median"`.

- task_type:

  Character. Prediction task type: `"classification"` or `"survival"`.

- target_var:

  Character, factor or numeric vector. Class of each sample
  (classification): one value per sample, in the same order as the rows
  of `features_train`, without missing values. This and the other
  per-sample vectors (`time_var`, `event_var`, `batch_var`) must have
  one value per row; if they have names and `features_train` has row
  names, the names must be the same samples in the same order (otherwise
  an error).

- positive_class:

  A single value of `target_var` (same type), the positive class. All
  other values form the negative class. It is stored with the models, so
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  does not need it.

- time_var:

  Numeric vector. Survival/follow-up time of each sample, in the same
  order as the rows of `features_train` (required for survival tasks).

- event_var:

  Numeric vector of 0/1. Event indicator of each sample (1 = event
  occurred, 0 = censored), in the same order as the rows of
  `features_train` (required for survival tasks).

- metric:

  Character. Performance metric for model selection and tuning
  (classification):

  - `"AUROC"` - area under the ROC curve (used when `NULL`)

  - `"AUPRC"` - area under the precision-recall curve

  - `"Brier"` - Brier score (mean squared difference between the
    predicted probability and the outcome; the lower, the better)

  - `"LogLoss"` - log-loss (the lower, the better)

  All of them are computed in every resample and reported in
  `CV_metrics`. None of them needs a decision threshold. The metrics at
  a threshold (sensitivity, specificity, balanced accuracy, F1, MCC) are
  computed on the test set by
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
  at the threshold of the model (see `threshold`): in cross-validation
  they could only be computed at 0.5, since the threshold is chosen
  afterwards on the same out-of-fold predictions. Survival models are
  always selected by the concordance index (C-index); `metric` is
  ignored.

- k_folds:

  Integer. Number of folds of the k-fold cross-validation: each fold is
  used once to validate the models trained on the other folds.
  Default: 10. Not used with `inner_cv = "leave_one_cohort_out"`.

- n_rep:

  Integer. Number of times the k-fold cross-validation is repeated with
  new random folds (`k_folds` x `n_rep` resamples). Default: 5. Not used
  with `inner_cv = "leave_one_cohort_out"`.

- batch_var:

  Character or factor vector. Cohort/batch of each sample, in the same
  order as the rows of `features_train`. With `inner_cv = "kfold"`, the
  folds are then stratified by cohort and outcome (each cohort needs at
  least `k_folds` samples for classification). The cohort is not used as
  a predictor. Required with `inner_cv = "leave_one_cohort_out"`.

- inner_cv:

  Character. How the training samples are split into folds to tune the
  hyperparameters and select the model. The two options answer different
  questions:

  - `"kfold"` (default): repeated k-fold cross-validation. The samples
    are split at random into `k_folds` folds (stratified by outcome, and
    by cohort when `batch_var` is given, so that every fold holds
    samples of every cohort); each fold is predicted by the models
    trained on the other folds, and this is repeated `n_rep` times with
    new random splits (`k_folds` x `n_rep` folds). The validation
    samples come from the same cohorts as the training samples, so the
    model selected is the one that best predicts new samples of these
    cohorts.

  - `"leave_one_cohort_out"`: one fold per cohort of `batch_var`. The
    models are trained on all the other cohorts and validated on the
    whole left-out cohort (folds named `Out_` followed by the cohort).
    The validation samples always come from a cohort the models have not
    seen, so the model selected is the one that best predicts a new
    cohort (another centre, platform or batch): use it before predicting
    an external cohort, or inside
    [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).
    `batch_var` is required (at least 2 cohorts, each with samples of
    both classes, or with events for survival). `k_folds` and `n_rep`
    are not used: the folds are fixed by the cohorts, so there is
    nothing to repeat. With few cohorts, the estimate rests on few folds
    and varies more; every cohort weighs the same in the mean, whatever
    its size.

- methods:

  Character vector. Models to train, by name (see Details).
  Classification: `"BAG"`, `"RF"`, `"C50"`, `"GLMNET"`, `"KNN"`,
  `"CART"`, `"LASSO"`, `"RIDGE"`, `"SVM_radial"`, `"SVM_linear"`,
  `"XGboost"`, `"RANGER"`, `"PAM"`, `"SPLSDA"`, `"SDA"`,
  `"NAIVE_BAYES"`. Survival: `"cox_ph_survival"`,
  `"proportional_hazards_glmnet"`, `"survreg_flexsurv"`,
  `"decision_tree_partykit"`, `"bag_tree_rpart"`, `"rand_forest_aorsf"`.
  `NULL` (default): all of them; models whose package is not installed
  are then skipped with a warning (a model named in `methods` whose
  package is missing stops with an error). Names can be given in any
  case (`"lasso"` for `"LASSO"`); an unknown name stops with the list of
  available models.

- custom_models:

  Named list of other caret models to train in addition to `methods`
  (classification). Each element is a caret method name (e.g.
  `list(PLS = "pls")`, tuned on caret's default grid of 3 values per
  hyperparameter, computed once on the training data) or a list with
  `method` (a caret method name or a caret custom model definition) and
  `grid` (data frame of hyperparameter combinations, one column per
  hyperparameter), e.g.
  `list(PLS = list(method = "pls", grid = data.frame(ncomp = 1:5)))`.

- tune_grids:

  Named list of data frames replacing the default hyperparameter grid of
  the models with these names (the names of `methods`, in any case; one
  column per hyperparameter, named as in the default grid of the model,
  see Details; one row per combination), e.g.
  `list(KNN = data.frame(k = c(5, 15, 25)))` or
  `list(proportional_hazards_glmnet = expand.grid(penalty = 10^(-3:0), mixture = c(0.5, 1)))`.

- stacking:

  Logical. If `TRUE`, a stacked ensemble of the trained models is added
  as `"STACK"`, trained on the out-of-fold predictions of the models
  (see Details). It is ranked with the other models and can be selected.
  Default: `FALSE`. Not available with tunable arguments of
  `custom_features`.

- random_search:

  `NULL` (default) or a positive whole number.

  - `NULL`: grid search. Every combination of the default grid of each
    model is evaluated; its values are fixed in pipeML or computed from
    the training data (see Details).

  - A number, e.g. `random_search = 5`: random search. For each model, 5
    new combinations are drawn at random over the range of each
    hyperparameter: they are not taken from the default grid (not its
    first 5 rows). Classification: drawn by the random search of caret
    for each model (e.g. `lambda` of the glmnet models on a log scale,
    `k` of KNN as whole numbers). Survival: 5 rows drawn at random from
    a finer grid over the same ranges as the default grid (20 values per
    hyperparameter instead of 5). Any number can be given, also more
    than the size of the default grid; fewer combinations are evaluated
    if some are drawn twice (or, for survival, if the finer grid has
    fewer rows).

  The combinations are drawn once, before the models are fitted, so
  every fold evaluates the same ones; they come from the random numbers
  of the session (use
  [`set.seed()`](https://rdrr.io/r/base/Random.html)). LASSO and RIDGE
  keep `alpha` at 1 and 0, a model without hyperparameters is trained
  once, and grids given in `tune_grids` or `custom_models` are used as
  they are.

- custom_features:

  Features built inside each fold, so that global dataset features are
  learned on the training samples of each fold only. Either a fold
  construction function, or a list with:

  - `build`: the fold construction function (see below);

  - `test` (optional): a function `function(custom_output, test_data)`
    building the features of new samples from a table in the same format
    as `features_train`, with the custom output of `build` learned on
    all training samples (e.g.
    [`multideconv::replicate_deconvolution_subgroups`](https://verapancaldilab.github.io/multideconv/reference/replicate_deconvolution_subgroups.html)).
    It is stored with the selected model (`$Model$Test_features`), so
    that
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    is given the test samples in the same format as `features_train`
    (e.g. gene expression) and builds their features itself;

  - `fixed`: list of arguments of `build` fixed across cross-validation
    and final training;

  - `tunable`: list of arguments of `build` tuned as hyperparameters
    (candidate values);

  - `cohort_arg`: name of an argument of `build` that receives
    `batch_var`.

  `build` is called with `data` (the training features plus the outcome:
  a `target` column coded `"no"`/`"yes"` for classification, `time` and
  `event` columns for survival), `folds` and `bestune`. It must remove
  the outcome columns before building features:

  - `bestune = NULL` - build the features of every fold (for every
    combination of the tunable arguments, if any) and save them. The
    function can run its own parallel workers for this.

  - `bestune` provided - rebuild features on the full dataset using the
    selected parameters, and return a list with the features plus the
    outcome columns, any custom output, and `bestune` (with tunable
    arguments: a data frame with the selected values of these
    arguments).

  The function should save each fold as `"Results/fold_<fold name>.rds"`
  (a relative path: pipeML runs it with the working directory set to a
  temporary folder, so these files never reach your working directory;
  give files the function reads as absolute paths), a list with:

  - `train_data` - training features plus the outcome columns

  - `test_data` - test features (plus `time` and `event` for survival)

  - `obs_test` - observed outcomes of the test samples, in the order of
    the rows of `test_data` (classification)

  - `rowIndex` - row indices of the test samples in `data`

  - `fold_name` - name of the fold

  - `params` - data frame with the values of the tunable arguments used
    (only with tunable arguments)

  With tunable arguments, the file of a fold contains a list with one
  such element per combination. Use `impute`, `feature_selection` and
  `scaling` to add imputation, feature selection and scaling learned
  inside the folds, after the features are built;
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  then applies them to the test samples.

- independent_features:

  Character. Only with `custom_features`: names of columns of
  `features_train` that are per-sample features (measured on each sample
  alone, not global dataset features), so they do not need to be built
  inside the folds, e.g. the expression of a biomarker such as PD-L1
  (`"CD274"`), the tumour mutational burden or a score computed per
  sample. They must be numeric. The fold construction function does not
  receive them; they are added to the features it builds in each fold
  and to the test features, and are then used as any other feature
  (imputed, selected and scaled; penalized in the glmnet models, unlike
  `covariates`). The test samples given to
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) must have
  these columns. `NULL` (default): every column of `features_train` goes
  to the fold construction function.

- scaling:

  Character: `"none"` (default), `"pooled"` (each feature centred and
  scaled with the mean and SD of the training samples of each fold,
  applied to its validation samples and, for the final model, to the
  test samples), `"within_cohort"` (each cohort of `batch_var` with its
  own mean and SD; needs `batch_var`) or `"combat"` (batch effects
  between the cohorts of `batch_var` removed by ComBat, learned on the
  training samples; a new cohort gets its own location and scale, from
  its features only). Learned inside the folds, after `custom_features`.
  With `"within_cohort"` or `"combat"`,
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) treat all the
  samples they are given as one new cohort, scaled with its own mean and
  SD: give them one cohort at a time, with enough samples. The default
  is `"none"` here but `"within_cohort"` in
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
  in `train_models()`, any scaling sends classification through the
  custom-fold path, and SHAP values, permutation importance and partial
  dependence are then given on the scaled features. glmnet and the SVMs
  scale the features themselves and tree models do not depend on scale;
  KNN does, so scale features of very different ranges for it.

- feature_selection:

  Character. Feature selection learned on the training samples of each
  fold (after `custom_features`), and on all the training samples for
  the final model;
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  keeps the same features in the test samples. `"none"`: all the
  features are kept. `"auc"`: the 20 features with the largest
  univariate effect, \|AUROC - 0.5\| (survival: \|C-index - 0.5\|), so
  that features associated in either direction are kept. `"lasso"`: the
  features with a non-zero coefficient in a LASSO model (logistic, or
  Cox for survival) whose penalty is chosen by 5-fold cross-validation
  ([`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html),
  `lambda.min`). `"boruta"` (classification only, needs the Boruta
  package): the features confirmed or tentative in
  [`Boruta::Boruta()`](https://rdrr.io/pkg/Boruta/man/Boruta.html). If
  fewer than 2 features are kept, the 2 with the largest univariate
  effect are used, with a warning. Covariates are never removed.
  Default: `"none"`.

- covariates:

  Character. Names of clinical covariate columns of `features_train`,
  e.g. age, sex or stage. Unlike `target_var` or `batch_var`, which are
  not predictors and are given as vectors, covariates are predictors:
  they stay in the feature table (and in the test features given to
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html)), and
  `covariates` names them. They are always kept: the fold construction
  function does not receive them (its features are built from the other
  columns), and the feature selection never removes them. In LASSO,
  RIDGE, GLMNET and the elastic-net Cox model they are not penalized
  (`penalty.factor = 0`): their coefficients are not shrunk, and all the
  0/1 columns of a categorical covariate are kept together; the other
  models use them as any feature. Numeric covariates are used as they
  are (one coefficient per unit in linear models: code an ordinal
  variable such as stage as a factor if that is not wanted); character,
  factor or logical covariates become one 0/1 column per level except
  the first (the reference: the first level of a factor, otherwise the
  first in alphabetical order), named `<covariate>_<level>`. The test
  samples must have the same columns, without new levels. `NULL`
  (default): no covariates.

- impute:

  Character. `"none"` (default): stops if a feature has missing values.
  `"median"`: missing values of the features and of numeric covariates
  are filled with the median of the training samples of each fold (the
  medians of all training samples are used for the final model and the
  test samples). Missing values in a categorical covariate are not
  filled.

- calibrate:

  Logical (classification). If `TRUE`, the predicted probabilities of
  the selected model are calibrated by Platt scaling: a logistic curve,
  `1 / (1 + exp(-(a + b * log(p / (1 - p)))))`, fitted on its
  out-of-fold predictions `p` (selected hyperparameters, every repeat),
  maps them to the observed frequency of the positive class (`b < 1`:
  the model was overconfident; `b > 1`: its probabilities were squeezed
  towards the middle). The curve is stored in `$Model$Calibration` and
  applied by
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html). The ranking
  of the samples, and therefore AUROC and AUPRC, do not change;
  probability-based scores (Brier, log-loss) and the decision threshold
  do. The cross-validation results are not calibrated. Default: `FALSE`.
  Not available for survival: the survival probabilities come from each
  model's own baseline hazard, and recalibrating them is not a
  one-parameter step.

- threshold:

  Number or character. Decision threshold of the selected model, chosen
  on its out-of-fold predictions (selected hyperparameters, every
  repeat), so that the test samples are not used to choose it. Stored in
  `$Model$Threshold`; with
  [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md),
  the threshold of the new model is chosen by the same rule.

  - Classification: samples with a predicted probability (calibrated
    with `calibrate = TRUE`) of at least the threshold are predicted as
    positive. A number between 0 and 1 (`NULL`, the default: 0.5),
    `"youden"` (maximum of sensitivity + specificity - 1),
    `c(sensitivity = 0.9)` (highest threshold reaching that sensitivity)
    or `c(specificity = 0.9)` (lowest threshold reaching that
    specificity).
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    reports the sensitivity, specificity, predictive values and balanced
    accuracy of the test samples at that threshold. The cross-validation
    results (`CV_metrics`) keep 0.5.

  - Survival: risk score separating the low-risk and high-risk groups.
    Risk scores have no common scale between the fold models and the
    final model, so the rules choose a percentile, applied to the final
    model's risk scores on the training samples: `"median"` (50th
    percentile), `"logrank"` (the percentile, from the 10th to the 90th,
    whose cut of the out-of-fold risk scores has the largest log-rank
    statistic), or a number (a risk score of the final model). `NULL`
    (default): `"median"`, so the threshold is always fixed at training,
    never on the test samples.
    [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
    reports the hazard ratio of the high-risk group and the log-rank
    test.

- ncores:

  Integer. Number of CPU cores for parallelization (the cross-validation
  folds are processed in parallel). Default: `NULL`: the plan set with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  is used (for example
  `future::plan(future::multisession, workers = 4)`, or a cluster
  scheduler with future.batchtools), and the computation is sequential
  if no plan was set. For classification with `custom_features`, the
  features of the folds are built first (in parallel only with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)),
  then every model of every fold is trained in parallel (one thread each
  for XGboost and RANGER).

- output_dir:

  Character. Folder where the cross-validation performance plots are
  saved (created if needed). `NULL` (default): nothing is written.

- baselines:

  Named list of baseline models, each trained on its own variables, to
  show what the main model adds to them. Each element is either column
  names of `features_train` (e.g. a published signature, or the clinical
  covariates of the main model: `list(clinical = c("age", "stage"))`),
  or a data frame of other variables of the training samples, in the
  same order, that the main model does not use (e.g.
  `list(clinical = clinical_train)`; the test data given to
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  must then contain these columns too). Each baseline is trained with
  the same arguments as the main model (same folds, models, tuning and
  selection rule), without `custom_features` or `feature_selection`;
  categorical variables are coded as 0/1 columns, as covariates. They
  are stored in `$Baselines`, and
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  and
  [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  compare them with the main model on the same test samples
  (`Baseline_comparison`,
  [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)).
  `NULL` (default): no baseline.

- shuffle_labels:

  Logical. `TRUE`: after training, the models are trained again
  `n_shuffles` times with the same arguments (all models, tuning and
  selection), after shuffling the outcome of the training samples
  (within each cohort when `batch_var` is given; survival times and
  events together). Shuffled labels carry no information, so the
  cross-validation AUROC (survival: C-index) of the model selected in
  each shuffle shows what the whole pipeline reaches by chance: with
  many features and few samples, the best of many tuned models can reach
  a high cross-validation AUROC on noise. Stored in `$Label_shuffle`;
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  adds the test AUROC (C-index) of the shuffles, and
  [`plot_baselines()`](https://verapancaldilab.github.io/pipeML/reference/plot_baselines.md)
  draws them. It takes `n_shuffles` times the time of the training.
  Default `FALSE`. To do it later without training again:
  [`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md).

- n_shuffles:

  Integer. Number of shuffles with `shuffle_labels = TRUE`. Default 100.

## Value

A named list of class `pipeml_fit` (see
[`?pipeml_fit`](https://verapancaldilab.github.io/pipeML/reference/pipeml_fit.md)
for its [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`predict()`](https://rdrr.io/r/stats/predict.html) and `autoplot()`
methods):

- Model:

  The selected model, trained on all training samples: a caret `train`
  object (classification) or a list (survival) with the same elements:
  `$finalModel` (the fitted model; survival: a fitted workflow),
  `$bestTune` (the selected hyperparameters), `$resample` (the
  performance of the selected hyperparameters in each resample: `AUROC`,
  `AUPRC`, `Brier`, `LogLoss`, or `CINDEX`, and `Resample`), `$results`
  (one row per hyperparameter combination: `Mean_<metric>`,
  `SD_<metric>` across resamples, as in `CV_metrics`), `$pred` (the
  out-of-fold predictions of every combination: `Resample`, `rowIndex`,
  the hyperparameters and `yes`, the probability of the positive class,
  or `risk`, the risk score) and `$trainingData` (the training features
  and outcome). Survival models also have `$model` (the model name). Its
  decision threshold is in `$Threshold` (see `threshold`).

- ML_Models:

  All trained models, each trained on all training samples.
  Classification: models that predict the same value for all training
  samples are excluded.

- CV_metrics:

  One row per model, with the mean and SD across the cross-validation
  folds of every metric (classification: `Mean_AUROC`, `SD_AUROC`,
  `Mean_AUPRC`, `SD_AUPRC`, `Mean_Brier`, `SD_Brier`, `Mean_LogLoss`,
  `SD_LogLoss`, sorted by `metric`; survival: `Mean_CINDEX`,
  `SD_CINDEX`, sorted by the C-index). The selected model is the first
  row. See
  [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  to compare them.

- Custom_output:

  Only with `custom_features`: the custom output returned by its
  function on all training samples and, with tunable arguments, the
  selected feature parameters in `$Parameters`.

- Custom_output_per_model:

  Only with tunable arguments of `custom_features`: its custom output
  for each model (used by
  [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)).

- Baselines:

  Only with `baselines`: the output of `train_models()` for each
  baseline.

- Label_shuffle:

  Only with `shuffle_labels = TRUE`: `Summary` (`Metric` (`CV_AUROC` or
  `CV_CINDEX`), the `Observed` value of the selected model, the mean,
  SD, 2.5th, 50th and 97.5th percentiles of the values with shuffled
  labels (`Null_mean`, `Null_SD`, `Null_lower`, `Null_median`,
  `Null_upper`) and `Pvalue`,
  `(1 + #shuffles >= observed) / (n_shuffles + 1)`), `Null_distribution`
  (one row per shuffle: the model selected, `Selected_model`, `"none"`
  when every model predicted a constant, counted as 0.5, and its value)
  and `Models` (the model selected in each shuffle).

The arguments of the call (except `features_train` and `baselines`) are
kept in `attr(res, "arguments")`, so that the baselines and the shuffles
are trained in the same way. With a `test` function in
`custom_features`, or with covariates, imputation, scaling or feature
selection, `Model$Test_features` holds the function building the test
features and the custom output of the selected model.

## Details

Classification trains and tunes up to 16 algorithms with caret: bagged
trees (`BAG`, `treebag`), random forest (`RF`, `rf`; `RANGER`,
`ranger`), C5.0 (`C50`), elastic net (`GLMNET`), lasso (`LASSO`), ridge
(`RIDGE`), k-nearest neighbours (`KNN`), CART (`CART`, `rpart`), radial
and linear SVM (`SVM_radial`, `SVM_linear`), XGBoost (`XGboost`,
`xgbTree`), and four models suited to high-dimensional omics data:
nearest shrunken centroids (`PAM`, `pamr`), sparse PLS discriminant
analysis (`SPLSDA`, `spls`), shrinkage discriminant analysis (`SDA`,
`sda`) and naive Bayes (`NAIVE_BAYES`, `naivebayes`). The hyperparameter
grids are the same with and without `custom_features`. Survival trains
and tunes 6 models with parsnip and censored: Cox PH
(`cox_ph_survival`), elastic-net Cox (`proportional_hazards_glmnet`),
parametric AFT (`survreg_flexsurv`), conditional inference tree
(`decision_tree_partykit`), bagged CART (`bag_tree_rpart`) and oblique
random survival forest (`rand_forest_aorsf`). The best model is selected
by the cross-validation `metric` (classification) or C-index (survival);
every model is trained on all training samples with its tuned
hyperparameters, so
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
can switch to another one.

**Survival risk score.** Every survival model predicts a risk score for
each sample ([`predict()`](https://rdrr.io/r/stats/predict.html),
`compute_prediction()$Predictions$risk`, SHAP values, risk groups). A
higher risk score means a higher risk: the event (coded 1 in
`event_var`, e.g. death or progression) is expected sooner, so a shorter
predicted survival; a lower risk score means the event is expected
later. The risk score ranks the samples; it is not a probability, and
its scale depends on the model:

- `cox_ph_survival`, `proportional_hazards_glmnet`: the linear predictor
  of the Cox model, the log of the relative hazard (a difference of 1
  between two samples means that the hazard of the first, its
  instantaneous rate of events, is e = 2.72 times that of the second);

- `survreg_flexsurv`: the linear predictor of the parametric
  (accelerated failure time) model, which increases with the predicted
  survival time, with its sign reversed;

- `decision_tree_partykit`, `bag_tree_rpart`, `rand_forest_aorsf`: the
  predicted survival time with its sign reversed (e.g. -400 for a
  predicted survival of 400 days);

- `STACK`: the linear predictor of its Cox meta-model (as for the Cox
  models).

The modelling library (parsnip) returns all these predictions so that
higher values mean longer survival; pipeML reverses their sign so that
all the models are read the same way. Because the scales differ, the
risk scores of two models (or of models fitted on different samples,
e.g. in different folds) cannot be compared directly: only the order of
the samples given by one model counts. The C-index measures that order:
the share of comparable pairs of samples in which the sample with the
higher risk score has its event first (0.5: random, 1: perfect).

Default grids (used with `random_search = NULL`): every combination of a
set of values per hyperparameter. The values are set in pipeML to cover
the usual range of each hyperparameter with few fits, for example
`lambda` of LASSO, RIDGE and GLMNET 20 values from 0.001 to 1 on a log
scale (GLMNET `alpha` 0.25, 0.5 and 0.75), KNN `k` 3, 5, 7, 9, 11, CART
`cp` 10 values from 0.001 to 0.1, SVM_linear `C` 0.25 to 4, XGboost
`nrounds` 100, 300, 500, `max_depth` 3, 6, 9 and `eta` 0.01, 0.1, 0.3.
Some are computed from the training data: `mtry` of RF and RANGER (20%,
55% and 90% of the features), `sigma` of SVM_radial (from the distances
between samples) and `threshold` of PAM (from
[`pamr::pamr.train()`](https://rdrr.io/pkg/pamr/man/pamr.train.html));
they are computed once, so every fold uses the same values. Survival
grids take 5 evenly spaced values over the default range of each
hyperparameter in dials (e.g. `penalty` from 1e-10 to 1 on a log scale,
`mixture` from 0 to 1), with `min_n` capped by the size of the folds. To
see the values of a model, train it and look at its results, e.g.
`res$ML_Models$KNN$results` (classification) or
`res$ML_Models$proportional_hazards_glmnet$results` (survival).
Hyperparameters of each model (the column names to use in `tune_grids`)
and number of combinations:

- Classification: `BAG` none (trained once); `RF` `mtry` (3); `C50`
  `trials`, `model`, `winnow` (6); `GLMNET` `alpha`, `lambda` (60);
  `KNN` `k` (5); `CART` `cp` (10); `LASSO` and `RIDGE` `alpha` (fixed at
  1 and 0), `lambda` (20); `SVM_radial` `sigma`, `C` (9); `SVM_linear`
  `C` (5); `XGboost` `nrounds`, `max_depth`, `eta`, `gamma`,
  `colsample_bytree`, `min_child_weight`, `subsample` (27); `RANGER`
  `mtry`, `splitrule`, `min.node.size` (12); `PAM` `threshold` (5);
  `SPLSDA` `K`, `eta`, `kappa` (9); `SDA` `diagonal`, `lambda` (6);
  `NAIVE_BAYES` `laplace`, `usekernel`, `adjust` (2).

- Survival: `cox_ph_survival` and `survreg_flexsurv` none;
  `proportional_hazards_glmnet` `penalty`, `mixture` (25);
  `decision_tree_partykit` `tree_depth`, `min_n` (25); `bag_tree_rpart`
  `trees` (5); `rand_forest_aorsf` `trees`, `min_n`, `mtry` (75).

Each combination is evaluated in every fold (`k_folds` x `n_rep` fits):
with `random_search = 5`, GLMNET is tuned on 5 new random combinations
instead of the 60 of its default grid.

With `stacking = TRUE`, the meta-learner of the ensemble is trained on
the out-of-fold predictions of the models: a logistic regression
(classification) or a Cox model on the scaled risk scores (survival),
with non-negative weights. Its cross-validation performance is estimated
on the same resamples (for each resample, it is trained on the
out-of-fold predictions of the other samples). As for H2O's stacked
ensembles, this estimate is slightly optimistic, since the models'
hyperparameters were selected on the same resamples. The final ensemble
combines the models trained on all training samples; its weights are in
`$Stack_weights`.

The models receive every feature given: no feature is removed before
training (near-constant and highly correlated features were removed
before pipeML 0.0.3). When `custom_features` is provided, the features
of each fold are built by its function on the training part and applied
to the held-out part, and the final models are trained on the features
it builds on all training samples. See
[`vignette("a5_custom_folds", package = "pipeML")`](https://verapancaldilab.github.io/pipeML/articles/a5_custom_folds.md).

The random numbers (folds, random models, random search) are drawn from
the random number state of the session: call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before this function
for reproducible results (also with `ncores`). Randomness inside a fold
construction function that runs its own parallel workers is not covered:
seed those workers inside it.

## Examples

``` r
# --- Classification ---
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123) # folds and random models are drawn from the random numbers of the session
# Two models and few folds, so that the example runs in seconds (by default, 16 models are compared)
res <- train_models(features_train = X,
                    target_var = y,
                    task_type = "classification",
                    positive_class = "1",
                    metric = "AUROC",
                    methods = c("LASSO", "CART"),
                    k_folds = 3,
                    n_rep = 1)
#> Best ML model found:  LASSO 
#> Returning model trained
res
#> pipeML model (classification)
#> Selected model: LASSO - trained on 683 samples and 9 features
#> Cross-validation AUROC (mean over 3 resamples): 0.995 (SD 0.002)
#> 2 models compared: see summary() and autoplot()
res$CV_metrics
#>   model Mean_AUROC    SD_AUROC Mean_AUPRC    SD_AUPRC Mean_Brier   SD_Brier
#> 1 LASSO  0.9953170 0.002066564  0.9903044 0.004401446 0.03044072 0.00498293
#> 2  CART  0.9568736 0.002770052  0.9224129 0.023731010 0.04509582 0.00860571
#>   Mean_LogLoss SD_LogLoss
#> 1    0.1277987 0.01210337
#> 2    0.3609685 0.12770700

if (FALSE) { # \dontrun{
# --- Survival (six models: takes a few minutes) ---
data(data_example_survival)
X <- data_example_survival[, setdiff(colnames(data_example_survival), c("time", "status"))]
set.seed(123)
res_survival <- train_models(features_train = X,
                             task_type = "survival",
                             time_var = data_example_survival$time,
                             event_var = data_example_survival$status,
                             k_folds = 5,
                             n_rep = 2,
                             ncores = 2)
res_survival
summary(res_survival)
} # }
```
