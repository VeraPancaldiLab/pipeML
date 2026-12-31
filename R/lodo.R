# Outer leave-one-dataset-out (LODO) prediction, and steps applied inside the cross-validation folds
# (feature selection, scaling), plus checks of the held-out predictions (chance level, near-constant predictions).
# Classification and survival.

#' Leave-one-dataset-out (LODO) training and prediction
#'
#' Outer loop of a nested leave-one-dataset-out validation: each cohort is held out in turn, the models are trained
#' and selected on the other cohorts with \code{train_models()} (inner cross-validation), and every trained model
#' predicts the held-out cohort once (the one selected by the inner cross-validation is marked \code{Selected}). Everything learned from the data (custom features, imputation,
#' feature selection, scaling) is learned on the training cohorts only and then applied to the held-out cohort.
#' Classification (give \code{target_var} and \code{positive_class}) or survival (give \code{time_var} and
#' \code{event_var}).
#'
#' @param features Data frame or matrix of numeric features (rows = samples of all cohorts, columns = features;
#'   with \code{custom_features}, the input of the fold function, e.g. gene expression), with the covariate columns
#'   if \code{covariates} is given. Missing values are allowed with
#'   \code{impute = "median"}.
#' @param target_var Character, factor or numeric vector with the class of each sample (same order as the rows of \code{features}),
#'   for classification, without missing values.
#' @param positive_class A single value of \code{target_var} (same type), the positive class (classification); all other values
#'   form the negative class.
#' @param cohort Character or factor vector with the cohort of each sample (same order as the rows of \code{features}). This and the
#'   other per-sample vectors must have one value per row; if they have names and \code{features} has row names,
#'   the names must be the same samples in the same order (otherwise an error).
#' @param time_var,event_var Numeric vectors. Survival time and event indicator (1 = event, 0 = censored) of each sample, in the order
#'   of the rows of \code{features}, for survival. Give either \code{target_var} and \code{positive_class}
#'   (classification) or \code{time_var} and \code{event_var} (survival).
#' @param custom_features Optional features built inside the folds (see \code{train_models()}): a list with
#'   \code{build} (fold construction function), \code{test} (function \code{function(custom_output, test_data)}
#'   building the features of the held-out samples with the custom output of \code{build} learned on the training
#'   cohorts, e.g. \code{function(out, x) multideconv::replicate_deconvolution_subgroups(out, x)}; required with
#'   \code{build}), \code{fixed} (list of fixed arguments of \code{build}) and \code{cohort_arg} (name of an
#'   argument of \code{build} that receives the cohort of the training samples of each split, e.g. \code{"batch"}
#'   for a fold construction function with a \code{batch} argument).
#' @param independent_features Character. Only with \code{custom_features}: names of numeric columns of
#'   \code{features} measured on each sample alone (e.g. the expression of PD-L1, \code{"CD274"}), which skip the
#'   fold construction function and are used as ordinary features. See \code{train_models()}. \code{NULL} (default):
#'   none.
#' @param scaling Character. \code{"within_cohort"} (default): each cohort is centred and scaled with its own mean
#'   and SD, so that differences of scale between cohorts are removed; a cohort not seen in training (the held-out cohort, or the validation
#'   cohort of leave-one-cohort-out) uses its own mean and SD (computed from its features only, never its outcome).
#'   A feature with an SD of 0 is only centred. \code{"pooled"}: each feature is centred and scaled with the mean and
#'   SD of all the training samples, and these values are applied to the validation samples of each fold and to the
#'   held-out cohort. \code{"combat"}: batch effects between the cohorts removed by ComBat (parametric empirical Bayes, as
#'   \code{sva::ComBat()}), learned on the training samples; a cohort not seen in training gets its own location and
#'   scale, estimated from its features only. The corrected features are centred and scaled with the mean and SD of
#'   the training samples. \code{"none"}: no scaling. Learned inside each fold, after
#'   \code{custom_features}.
#' @param feature_selection Character. Feature selection learned on the training samples of each fold (and, for the model
#'   that predicts a held-out cohort, on all its training cohorts). \code{"none"}: all the features are kept. \code{"auc"}: the 20 features with the largest univariate
#'   effect, |AUROC - 0.5| (survival: |C-index - 0.5|), so that features associated in either direction are kept.
#'   \code{"lasso"}: the features with a non-zero coefficient in a LASSO model (logistic, or Cox for survival) whose
#'   penalty is chosen by 5-fold cross-validation (\code{glmnet::cv.glmnet()}, \code{lambda.min}).
#'   \code{"boruta"} (classification only, needs the \pkg{Boruta} package): the features confirmed or tentative in
#'   \code{Boruta::Boruta()}. If fewer than 2 features are kept, the 2 with the largest univariate effect are used,
#'   with a warning. Covariates are never removed.
#'   Default: \code{"none"}.
#' @param covariates Character. Names of clinical covariate columns of \code{features} (e.g. age, sex, stage),
#'   always kept as predictors and not penalized by the glmnet models; categorical covariates are coded as 0/1
#'   columns. See \code{train_models()}. \code{NULL} (default): no covariates.
#' @param impute Character. \code{"none"} (default): stops if a feature has missing values. \code{"median"}: missing values are
#'   filled with the median of the training samples of each fold, and the held-out cohort with the medians of its
#'   training cohorts.
#' @param save_dir Character. Folder where the results of each held-out cohort are saved (\code{<cohort>.rds}) as
#'   soon as it finishes. A cohort whose file is already there is read instead of trained again, so a run that was
#'   stopped continues where it stopped (with the same arguments). Each cohort then uses its own random seed, drawn at
#'   the start, so the results do not depend on where the run stopped. The trained models are then kept only in these
#'   files (\code{readRDS(<file>)$Model}), not in memory: \code{Models} is \code{NULL}. \code{NULL} (default):
#'   nothing is saved.
#' @param ... Other arguments of \code{train_models()} (for example \code{inner_cv},
#'   \code{k_folds}, \code{n_rep}, \code{methods}, \code{threshold}, \code{ncores}). With \code{output_dir}, the plots
#'   of each held-out cohort are saved in its subfolder \code{out_<cohort>}.
#'
#' @return A list with \code{Performance}, \code{Predictions} (output of \code{compute_prediction()} of the selected
#'   model, per cohort), \code{Model_predictions} (output of \code{compute_prediction()} per cohort and model),
#'   \code{Models} (output of \code{train_models()} per cohort; \code{NULL} with \code{save_dir}) and \code{Pooled_metrics} (each model over all
#'   held-out cohorts).
#'
#'   \code{Performance} has the columns of \code{compute_prediction_models()$Summary}, with \code{Cohort} first (the
#'   held-out cohort is the test set) and one row per model: \code{Model}, \code{Selected}, the
#'   cross-validation performance (mean across resamples, as in \code{res$CV_metrics}: \code{CV_AUROC} and
#'   \code{CV_AUPRC}; survival \code{CV_CINDEX}), the test performance with its 95% bootstrap interval
#'   (\code{Test_AUROC}, \code{Test_AUPRC}, each with \code{_lower} and \code{_upper}; survival \code{Test_CINDEX}
#'   and \code{Test_IBS}), \code{Chance_pvalue} (permutation p-value of the test AUROC (C-index) against chance,
#'   adjusted for the number of models compared, max-T), the decision \code{Threshold} with
#'   \code{Test_Sensitivity} and \code{Test_Specificity} at that threshold and their 95% intervals (survival: the
#'   risk-group \code{Threshold}, \code{Test_HR}, the hazard ratio of the high-risk group, with its 95% interval and
#'   \code{Test_Logrank_pvalue}; see \code{compute_prediction()}), \code{N_features} and
#'   \code{Prediction_SD} (SD of the predictions: near 0, the model predicts almost the same value for every sample).
#'   \code{Selected} marks the model selected by the inner cross-validation (or by \code{select_model()}). The
#'   chance level comes from 1000 shuffles of the outcome of each held-out cohort. Use
#'   \code{plot_classification_performance()} or \code{plot_survival_performance()} to draw them and
#'   \code{select_model()} to use one model for all the cohorts (see "Choosing a model from its test performance"
#'   in \code{?select_model}).
#'
#'   \code{Pooled_metrics}: each model (column \code{Model}) over all held-out cohorts together. Classification:
#'   sensitivity, specificity, predictive values, balanced accuracy, F1 and MCC from the sums of its true and false
#'   positives and negatives in the cohorts (each cohort classified at the threshold of the model trained without it;
#'   \code{Threshold} is \code{NA} if they differ), with 95% bootstrap confidence intervals. Survival: hazard ratio
#'   of its high-risk group over all held-out cohorts (Cox model stratified by cohort) and stratified log-rank
#'   p-value.
#'
#'   \code{Baseline_comparison}: only with \code{baselines} (passed to \code{train_models()} through \code{...}; give
#'   categorical covariates by their names, and data frames for all the samples): the columns of
#'   \code{compute_prediction()$Baseline_comparison} with \code{Cohort} first, for the model selected in each
#'   held-out cohort and each baseline, and \code{Cohort = "Pooled"}: the mean over the cohorts (each cohort weighs
#'   the same), with intervals and p-values from the means of the bootstrap resamples of the cohorts. Draw it with
#'   \code{plot_baselines()}. The baselines are trained without the scaling of \code{compute_lodo()}.
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' # Three cohorts, for the example
#' cohort <- rep(c("A", "B", "C"), length.out = nrow(X))
#' set.seed(123)
#' lodo <- compute_lodo(X, target_var = y, positive_class = "1", cohort = cohort,
#'                      methods = "LASSO", k_folds = 3, n_rep = 1)
#' lodo$Performance
#' @export
compute_lodo <- function(features, target_var = NULL, positive_class = NULL, cohort, time_var = NULL, event_var = NULL,
                         custom_features = NULL, independent_features = NULL,
                         scaling = c("within_cohort", "pooled", "combat", "none"),
                         feature_selection = c("none", "auc", "lasso", "boruta"), covariates = NULL,
                         impute = c("none", "median"), save_dir = NULL, ...) {
  scaling <- match.arg(scaling)
  feature_selection <- match.arg(feature_selection)
  impute <- match.arg(impute)
  check_sample_vectors(features, target_var = target_var, cohort = cohort, time_var = time_var, event_var = event_var)
  survival <- !is.null(time_var) || !is.null(event_var)
  if (survival && (is.null(time_var) || is.null(event_var))) stop("For survival, give both `time_var` and `event_var`.\n")
  if (!survival && (is.null(target_var) || is.null(positive_class))) {
    stop("Give `target_var` and `positive_class` (classification), or `time_var` and `event_var` (survival).\n")
  }
  custom <- parse_custom_features(custom_features)
  if (!is.null(custom$build) && is.null(custom$test)) {
    stop("With `custom_features`, give its `test` function to build the features of the held-out cohort.\n")
  }
  if (!is.null(independent_features) && is.null(custom$build)) {
    stop("`independent_features` needs `custom_features`: without it, every feature is already used as it is.\n")
  }
  cohort <- as.character(cohort)
  dots <- list(...)
  if (isTRUE(dots$shuffle_labels)) {
    stop("`shuffle_labels` is not available in compute_lodo(): use train_models(shuffle_labels = TRUE) on the ",
         "training cohorts.\n")
  }

  # Covariates coded as numbers (levels learned on all the cohorts: the outcome is not used)
  setup <- setup_covariates(features, covariates, impute, NULL, NULL, independent_features = independent_features)
  features <- setup$features
  covariates <- setup$covariates
  # Baselines (train_models(baselines = )): column names of categorical covariates replaced by their 0/1 columns;
  # data frames of other variables split with the samples
  baselines <- lapply(dots$baselines, function(b) {
    if (is.data.frame(b)) return(b)
    unlist(lapply(b, function(v) {
      if (length(setup$levels[[v]]) > 0) make.names(paste(v, setup$levels[[v]][-1], sep = "_")) else v
    }))
  })
  baseline_data <- do.call(cbind, c(list(features), unname(Filter(is.data.frame, baselines))))
  comparisons <- list()

  # Imputation, feature selection and scaling are added to the fold construction function (or to a function that
  # keeps the features as they are), so that they are learned inside every fold; train_models() stores the function
  # that applies them to the held-out samples
  processing <- scaling != "none" || feature_selection != "none" || impute != "none" || !is.null(covariates) ||
    !is.null(independent_features)
  fold_fun <- custom$build
  if (processing) {
    fold_fun <- with_fold_processing(custom$build, scaling, feature_selection, impute, covariates, independent_features)
  }
  custom$build <- fold_fun

  # Training on the other cohorts, then prediction of the held-out cohort `co` by every model
  hold_out <- function(co) {
    train <- cohort != co
    test <- cohort == co

    # Inner cross-validation and model selection on the training cohorts
    args <- c(list(features_train = features[train, , drop = FALSE],
                   task_type = if (survival) "survival" else "classification",
                   target_var = target_var[train], positive_class = positive_class,
                   time_var = time_var[train], event_var = event_var[train],
                   batch_var = cohort[train],
                   custom_features = if (!is.null(custom$build)) custom,
                   independent_features = independent_features, covariates = covariates, impute = impute),
              dots)
    if (!is.null(dots$output_dir)) args$output_dir <- file.path(dots$output_dir, paste0("out_", make.names(co)))
    if (length(baselines) > 0) {
      args$baselines <- lapply(baselines, function(b) if (is.data.frame(b)) b[train, , drop = FALSE] else b)
    }
    res <- do.call(train_models, args)

    # Every model (each with its own custom output if the fold function has tunable arguments). The held-out features
    # are built by the function stored in the model, with what was learned on the training cohorts
    selected <- selected_model_name(res)
    predicted <- names(res$ML_Models)[order(match(names(res$ML_Models), summary(res)[[1]]))]
    preds <- lapply(stats::setNames(predicted, predicted), function(m) {
      evaluate_test_set(model = if (m == selected) res else select_model(res, m),
                        test_data = features[test, , drop = FALSE], target_var = target_var[test],
                        time_var = time_var[test], event_var = event_var[test])
    })

    performance <- prediction_summary(preds, res, predicted, selected,
                                      if (survival) survival::Surv(time_var[test], event_var[test]) else
                                        target_var[test] == positive_class,
                                      n_perm = 1000)
    comparison <- NULL
    if (!is.null(res$Baselines)) {
      comparison <- compare_baselines(res, prediction_scores(preds[[selected]]),
                                      baseline_data[test, , drop = FALSE], target_var[test], time_var[test],
                                      event_var[test])
    }
    list(Performance = cbind(Cohort = co, performance), Predictions = preds[[selected]], Model_predictions = preds,
         Model = res, Baseline_comparison = comparison)
  }

  performance <- list()
  predictions <- list()
  model_predictions <- list()
  models <- list()
  if (!is.null(save_dir)) {
    dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
    seeds <- stats::setNames(sample.int(1e8, length(unique(cohort))), unique(cohort))
  }
  for (co in unique(cohort)) {
    file <- if (!is.null(save_dir)) file.path(save_dir, paste0(make.names(co), ".rds"))
    if (!is.null(file) && file.exists(file)) {
      message("Held-out cohort: ", co, " (read from ", file, ")")
      saved <- readRDS(file)
    } else {
      message("Held-out cohort: ", co)
      saved <- if (is.null(save_dir)) hold_out(co) else withr::with_seed(seeds[[co]], hold_out(co))
      if (!is.null(file)) saveRDS(saved, file)
    }
    performance[[co]] <- saved$Performance
    predictions[[co]] <- saved$Predictions
    model_predictions[[co]] <- saved$Model_predictions
    if (is.null(save_dir)) models[[co]] <- saved$Model # with save_dir, in the files only (memory)
    comparisons[[co]] <- saved$Baseline_comparison
    rm(saved) # with save_dir, its models would stay in memory during the next cohort
  }

  performance <- do.call(rbind, performance)
  rownames(performance) <- NULL
  out <- list(Performance = performance, Predictions = predictions, Model_predictions = model_predictions,
              Models = if (is.null(save_dir)) models, Pooled_metrics = pooled_metrics_by_model(model_predictions))
  if (length(comparisons) > 0) out$Baseline_comparison <- pool_baselines(comparisons)
  out
}

#' Summary of the predictions of several models on the same test samples
#'
#' Internal helper of \code{compute_lodo()} and \code{compute_prediction_models()}, so both give the same columns:
#' one row per model with its cross-validation performance (\code{CV_}), its test performance with 95% intervals
#' (\code{Test_}), the permutation p-value of the test AUROC (survival: C-index) adjusted for the number of models
#' (max-T), the metrics at the decision threshold (classification) or of the risk groups (survival), and a
#' description of the model.
#'
#' @param preds Named list of outputs of \code{compute_prediction()}, one per model.
#' @param res Output of \code{train_models()}.
#' @param models Names of the models of \code{preds}.
#' @param selected Name of the selected model.
#' @param observed Logical vector (positive class) or \code{survival::Surv} object of the test samples.
#' @param n_perm Number of permutations.
#'
#' @return A data frame.
#'
#' @keywords internal
prediction_summary <- function(preds, res, models, selected, observed, n_perm) {
  survival <- inherits(observed, "Surv")
  scores <- vapply(preds, prediction_scores, numeric(NROW(observed)))
  scores <- matrix(scores, ncol = length(preds), dimnames = list(NULL, names(preds)))
  chance <- compute_permutation_chance(scores, observed, n_perm = n_perm)
  metrics <- if (survival) c("CINDEX", "IBS") else c("AUROC", "AUPRC")
  out <- data.frame(Model = models, Selected = models == selected, row.names = NULL)
  # Cross-validation: mean across resamples (res$CV_metrics); test: the estimate and its 95% interval
  cv <- res$CV_metrics[match(models, res$CV_metrics$model), , drop = FALSE]
  for (metric in intersect(metrics, c("AUROC", "AUPRC", "CINDEX"))) out[[paste0("CV_", metric)]] <- cv[[paste0("Mean_", metric)]]
  for (metric in metrics) {
    for (part in c("estimate", "lower", "upper")) {
      column <- paste0("Test_", metric, c(estimate = "", lower = "_lower", upper = "_upper")[[part]])
      out[[column]] <- vapply(preds, function(p) metric_ci(p, metric)[[part]], numeric(1))
    }
  }
  out$Chance_pvalue <- chance$p_adjusted
  out <- cbind(out, if (survival) risk_group_columns(preds, "Test_") else threshold_columns(preds, "Test_"))
  out$N_features <- vapply(models, function(m) {
    model <- res$ML_Models[[m]]
    if (survival) as.integer(ncol(model$trainingData) - 2) else length(model$coefnames)
  }, integer(1))
  out$Prediction_SD <- apply(scores, 2, stats::sd)
  rownames(out) <- NULL
  out
}

#' Scores of the test samples in an output of compute_prediction()
#'
#' @param prediction Output of \code{compute_prediction()}.
#' @return Classification: probability of the positive class; survival: risk score.
#' @keywords internal
prediction_scores <- function(prediction) {
  if (!is.null(prediction$Time_metrics)) prediction$Predictions$risk else prediction$Predictions$yes
}

#' Components of the custom_features argument
#'
#' Internal helper: \code{custom_features} is a fold construction function, or a list with \code{build},
#' \code{test}, \code{fixed}, \code{tunable} and \code{cohort_arg} (see \code{train_models()}).
#'
#' @param custom_features A function, a list or \code{NULL}.
#' @return A list with the five elements (\code{NULL} when not given).
#' @keywords internal
parse_custom_features <- function(custom_features) {
  parts <- c("build", "test", "fixed", "tunable", "cohort_arg")
  if (is.null(custom_features)) return(stats::setNames(vector("list", 5), parts))
  if (is.function(custom_features)) custom_features <- list(build = custom_features)
  if (!is.list(custom_features) || is.null(names(custom_features)) || !all(names(custom_features) %in% parts)) {
    stop("`custom_features` must be a fold construction function, or a list with elements among: ",
         paste(parts, collapse = ", "), ".\n")
  }
  if (!is.function(custom_features$build)) stop("`custom_features$build` must be a fold construction function.\n")
  if (!is.null(custom_features$test) && !is.function(custom_features$test)) {
    stop("`custom_features$test` must be a function(custom_output, test_data).\n")
  }
  out <- stats::setNames(vector("list", 5), parts)
  out[names(custom_features)] <- custom_features
  out
}

#' Add feature selection and scaling to a fold construction function
#'
#' Wraps a fold construction function so that, after it builds the features, feature selection and then scaling are
#' learned on the training samples of each fold and applied unchanged to its validation samples. For the final
#' model they are learned on all the training samples, and kept in the custom output to be applied to new samples
#' with \code{prepare_test_features()}: \code{train_models()} stores this step with the selected model, so that
#' \code{compute_prediction()} applies it to the test samples. Classification and survival (the data then has
#' \code{time} and \code{event} columns instead of \code{target}).
#'
#' The wrapped function takes an extra argument \code{cohort} (cohort of each row of \code{data}), needed for
#' \code{scaling = "within_cohort"} and \code{"combat"}: \code{train_models()} gives it \code{batch_var}.
#'
#' @param fold_fun Your fold construction function (see \code{custom_features} in \code{train_models()}), run first;
#'   the processing is applied to the features it builds. \code{NULL} (default): the features are used as they are.
#' @param scaling \code{"pooled"} (default): each feature is centred and scaled with the mean and SD of the training
#'   samples of each fold, applied to its validation samples (and, for the final model, the mean and SD of all the
#'   training samples, applied to new samples). \code{"within_cohort"}: each cohort is centred and scaled with its
#'   own mean and SD; a cohort not seen in training uses its own mean and SD. It needs the cohort of each sample:
#'   \code{train_models()} gives \code{batch_var}. A feature with an SD of 0 is only centred. \code{"combat"}: batch effects between the cohorts removed by ComBat (parametric empirical Bayes, as
#'   \code{sva::ComBat()}), learned on the training samples; a cohort not seen in training gets its own location and
#'   scale, estimated from its features only. The corrected features are centred and scaled with the mean and SD of
#'   the training samples.
#'   \code{"none"}: no scaling.
#' @param feature_selection \code{"none"}: all the features are kept. \code{"auc"}: the 20 features with the largest univariate
#'   effect, |AUROC - 0.5| (survival: |C-index - 0.5|), so that features associated in either direction are kept.
#'   \code{"lasso"}: the features with a non-zero coefficient in a LASSO model (logistic, or Cox for survival) whose
#'   penalty is chosen by 5-fold cross-validation (\code{glmnet::cv.glmnet()}, \code{lambda.min}).
#'   \code{"boruta"} (classification only, needs the \pkg{Boruta} package): the features confirmed or tentative in
#'   \code{Boruta::Boruta()}. If fewer than 2 features are kept, the 2 with the largest univariate effect are used,
#'   with a warning. Covariates are never removed.
#'   Default: \code{"none"}.
#' @param impute \code{"none"} or \code{"median"}: missing values are filled with the median of each feature (and
#'   numeric covariate) in the training samples, before selection and scaling. A feature without any value in the
#'   training samples is dropped.
#' @param covariates Names of covariate columns of the features (numeric: \code{train_models(covariates = )} codes
#'   categorical covariates as 0/1 columns before calling the function). \code{NULL} (default): none. They are
#'   not given to \code{fold_fun}, are added back to the features it builds (matched by row), are never removed by
#'   feature selection, and are scaled with the features.
#' @param independent Character. Names of features that are not given to \code{fold_fun} either, but are added back
#'   as ordinary features (imputed, selected and scaled as the features built by \code{fold_fun}). \code{NULL}
#'   (default): none.
#'
#' @return A fold construction function (class \code{pipeml_fold_processing}). Its custom output for the final model
#'   is a list with \code{Features} (the custom output of \code{fold_fun}), \code{Selected_features},
#'   \code{Scaling}, \code{Imputation} (medians) and \code{Covariates}.
#' @keywords internal
with_fold_processing <- function(fold_fun = NULL, scaling = c("pooled", "within_cohort", "combat", "none"),
                                 feature_selection = c("none", "auc", "lasso", "boruta"),
                                 impute = c("none", "median"), covariates = NULL, independent = NULL) {

  scaling <- match.arg(scaling)
  feature_selection <- match.arg(feature_selection)
  impute <- match.arg(impute)
  if (is.null(fold_fun)) fold_fun <- prepare_identity_folds

  # Imputation, selection, then scaling, learned on the training samples and applied to them and to the validation
  # samples. Covariates are always kept. `outcome`: "target" (classification) or "time" and "event" (survival)
  process <- function(train, cohort_train, test = NULL, cohort_test = NULL, outcome) {
    features <- setdiff(colnames(train), c(outcome, covariates))
    imputation <- NULL
    if (impute == "median") {
      imputation <- vapply(train[c(features, covariates)], stats::median, numeric(1), na.rm = TRUE)
      imputation <- imputation[!is.na(imputation)] # no value in the training samples: the feature is dropped
      features <- intersect(features, names(imputation))
      train <- impute_median(train, imputation)
    }
    if (feature_selection != "none") {
      features <- select_features(train[, features, drop = FALSE],
                                  if (identical(outcome, "target")) train$target else train[outcome],
                                  feature_selection)
    }
    scaling_values <- NULL
    if (scaling != "none") {
      scaling_values <- compute_scaling(train[, c(features, covariates), drop = FALSE], scaling, cohort_train)
    }
    custom <- list(Selected_features = features, Scaling = scaling_values, Imputation = imputation,
                   Covariates = covariates)

    train <- cbind(prepare_test_features(train, custom, cohort_train), train[outcome])
    if (!is.null(test)) {
      test <- cbind(prepare_test_features(test, custom, cohort_test), test[intersect(outcome, colnames(test))])
    }
    list(train = train, test = test, custom = custom)
  }

  wrapper <- function(data, folds = NULL, bestune = NULL, cohort = NULL, ...) {
    outcome <- if ("target" %in% colnames(data)) "target" else c("time", "event")
    if (!all(outcome %in% colnames(data))) {
      stop("with_fold_processing() needs a 'target' column (classification) or 'time' and 'event' columns (survival).\n")
    }
    if (feature_selection == "boruta" && !identical(outcome, "target")) {
      stop("feature_selection = \"boruta\" is only available for classification.\n")
    }
    if (scaling %in% c("within_cohort", "combat") && is.null(cohort)) {
      stop("Within-cohort scaling and ComBat need the cohort of each sample: add `cohort` to fold_construction_args_fixed.\n")
    }
    # A fold function made by fold_features() receives the cohort too
    fold_args <- list(...)
    if ("cohort" %in% names(formals(fold_fun))) fold_args$cohort <- cohort
    if (is.null(cohort)) cohort <- rep("all", nrow(data))
    cohort <- as.character(cohort)

    # Covariates and independent features are set aside: the fold function only receives the other features
    cov <- data[, intersect(c(independent, covariates), colnames(data)), drop = FALSE]
    out <- do.call(fold_fun, c(list(data = data[, setdiff(colnames(data), c(independent, covariates)), drop = FALSE],
                                    folds = folds,
                                    bestune = bestune), fold_args))

    # Covariates of the rows of a table built by fold_fun: by row name if they are the names of rows `idx` of
    # data, otherwise by position (rows `idx`, in this order)
    add_covariates <- function(x, idx) {
      if (ncol(cov) == 0) return(x)
      rows <- if (!is.null(rownames(x)) && setequal(rownames(x), rownames(data)[idx])) rownames(x) else idx
      out_cols <- intersect(outcome, colnames(x)) # outcome columns kept last
      cbind(x[setdiff(colnames(x), out_cols)], cov[rows, , drop = FALSE], x[out_cols])
    }

    # Final model: all the training samples
    if (!is.null(bestune)) {
      p <- process(add_covariates(out[[1]], seq_len(nrow(data))), cohort, outcome = outcome)
      out[[1]] <- p$train
      out[[2]] <- c(list(Features = out[[2]]), p$custom)
      return(out)
    }

    # Cross-validation folds: the fold files saved by fold_fun are processed and saved again
    fold_names <- if (is.null(names(folds))) paste0("Fold", seq_along(folds)) else names(folds)
    process_fold <- function(fold) {
      i <- match(fold$fold_name, fold_names)
      train_idx <- if (is.na(i)) setdiff(seq_len(nrow(data)), fold$rowIndex) else folds[[i]]
      p <- process(add_covariates(fold$train_data, train_idx), cohort[train_idx],
                   add_covariates(fold$test_data, fold$rowIndex), cohort[fold$rowIndex], outcome = outcome)
      fold$train_data <- p$train
      fold$test_data <- p$test
      fold
    }
    for (file in list.files("Results", pattern = "^fold_.*\\.rds$", full.names = TRUE)) {
      fold <- readRDS(file)
      # With tunable arguments a fold file holds one fold per combination of their values
      if (is.null(fold$train_data)) fold <- lapply(fold, process_fold) else fold <- process_fold(fold)
      saveRDS(fold, file)
    }
    invisible(NULL)
  }
  class(wrapper) <- c("pipeml_fold_processing", class(wrapper))
  wrapper
}

#' Fold construction function that keeps the features as they are
#'
#' Used by \code{with_fold_processing()} when no fold construction function is given.
#'
#' @param data Features plus the outcome: a \code{target} column (classification), or \code{time} and \code{event}
#'   (survival, kept in the validation table, where the C-index needs them).
#' @param folds List of training row indices, one element per fold.
#' @param bestune Not \code{NULL} for the final model (all samples).
#' @return Fold mode: \code{NULL}, invisibly (the folds are saved in \code{Results/}). Final mode: a list with
#'   \code{data}, the features and \code{bestune}.
#' @keywords internal
prepare_identity_folds <- function(data, folds = NULL, bestune = NULL) {
  outcome <- if ("target" %in% colnames(data)) "target" else c("time", "event")
  features <- setdiff(colnames(data), outcome)
  if (!is.null(bestune)) return(list(data, list(features = features), bestune))

  dir.create("Results", showWarnings = FALSE)
  fold_names <- if (is.null(names(folds))) paste0("Fold", seq_along(folds)) else names(folds)
  for (i in seq_along(folds)) {
    train_idx <- folds[[i]]
    test_idx <- setdiff(seq_len(nrow(data)), train_idx)
    fold <- list(train_data = data[train_idx, , drop = FALSE],
                 test_data = data[test_idx, if (identical(outcome, "target")) features else colnames(data), drop = FALSE],
                 obs_test = data$target[test_idx],
                 rowIndex = test_idx,
                 fold_name = fold_names[i])
    saveRDS(fold, file.path("Results", paste0("fold_", fold_names[i], ".rds")))
  }
  invisible(NULL)
}

#' Apply the imputation, feature selection and scaling learned on the training samples to new samples
#'
#' @param test_data Data frame of the features of the new samples (samples in rows), with the covariate columns if
#'   any: the raw features if no fold function was given to \code{with_fold_processing()}, otherwise the features
#'   built for the new samples (for example by the \code{test} function of \code{custom_features}).
#' @param custom_output Custom output of a function made by \code{with_fold_processing()} (\code{Custom_output} of
#'   \code{train_models()}), with \code{Selected_features}, \code{Scaling} and, if used, \code{Imputation} and
#'   \code{Covariates}.
#' @param cohort Cohort of each new sample, for within-cohort scaling and ComBat. \code{NULL}: the new samples are
#'   one new cohort, scaled with their own mean and SD (ComBat: their own location and scale).
#' @return The selected features and the covariates of the new samples, with missing values filled and scaled.
#' @keywords internal
prepare_test_features <- function(test_data, custom_output, cohort = NULL) {
  check_sample_vectors(test_data, cohort = cohort, data_name = "`test_data`")
  test_data <- as.data.frame(test_data)
  if (!is.null(custom_output$Imputation)) test_data <- impute_median(test_data, custom_output$Imputation)
  X <- test_data[, c(custom_output$Selected_features, custom_output$Covariates), drop = FALSE]
  if (!is.null(custom_output$Scaling)) {
    if (is.null(cohort) && custom_output$Scaling$method != "pooled") cohort <- rep(".new_cohort", nrow(X))
    X <- apply_scaling(X, custom_output$Scaling, cohort)
  }
  X
}

#' Mean and SD used to scale the features
#'
#' @param X Features of the training samples.
#' @param method \code{"pooled"}: one mean and SD per feature from all the samples. \code{"within_cohort"}: one mean
#'   and SD per feature and cohort. \code{"combat"}: pooled mean and SD, then ComBat's location and scale of each
#'   cohort (\code{combat_cohort()}).
#' @param cohort Cohort of each sample (needed for \code{"within_cohort"} and \code{"combat"}).
#' @return A list with the method and the means and SDs. A feature with SD 0 (or a single sample) is only centred.
#' @keywords internal
compute_scaling <- function(X, method = c("pooled", "within_cohort", "combat"), cohort = NULL) {
  method <- match.arg(method)
  mean_sd <- function(M) {
    s <- apply(M, 2, stats::sd)
    s[!is.finite(s) | s == 0] <- 1
    list(center = colMeans(M), scale = s)
  }
  X <- as.matrix(X)
  if (method == "pooled") return(c(list(method = method), mean_sd(X)))

  if (is.null(cohort)) stop("`cohort` is needed for within-cohort scaling and ComBat.\n")
  cohort <- as.character(cohort)
  per_cohort <- list()
  if (method == "combat") {
    # as sva::ComBat() without covariates: grand mean, SD of the residuals after removing each cohort's mean
    residuals <- X - rowsum(X, cohort)[cohort, , drop = FALSE] / as.vector(table(cohort)[cohort])
    pooled <- list(center = colMeans(X), scale = sqrt(colMeans(residuals^2)))
    pooled$scale[!is.finite(pooled$scale) | pooled$scale == 0] <- 1
    S <- sweep(sweep(X, 2, pooled$center, "-"), 2, pooled$scale, "/")
    for (co in unique(cohort)) per_cohort[[co]] <- combat_cohort(S[cohort == co, , drop = FALSE])
    return(list(method = method, features = colnames(X), pooled = pooled, per_cohort = per_cohort))
  }
  for (co in unique(cohort)) per_cohort[[co]] <- mean_sd(X[cohort == co, , drop = FALSE])
  list(method = method, features = colnames(X), per_cohort = per_cohort)
}

#' ComBat location and scale of one cohort
#'
#' Parametric empirical Bayes estimates of \code{sva::ComBat()} (\code{it.sol()}): the mean and variance of each
#' standardized feature in the cohort, shrunk towards the cohort's average over the features.
#'
#' @param S Standardized features of the samples of one cohort (pooled mean and SD).
#' @return A list with \code{center} (gamma) and \code{scale} (square root of delta), as \code{compute_scaling()}.
#' @keywords internal
combat_cohort <- function(S) {
  n <- nrow(S)
  g_hat <- colMeans(S)
  if (n < 2) return(list(center = g_hat, scale = rep(1, ncol(S)))) # one sample: its mean only
  d_hat <- apply(S, 2, stats::var)
  g_bar <- mean(g_hat)
  t2 <- stats::var(g_hat)
  m <- mean(d_hat)
  s2 <- stats::var(d_hat)
  if (ncol(S) < 2 || !is.finite(t2) || !is.finite(s2) || t2 == 0 || s2 == 0) {
    return(list(center = g_hat, scale = sqrt(pmax(d_hat, 1e-12)))) # no prior: the cohort's own mean and SD
  }
  a <- (2 * s2 + m^2) / s2
  b <- (m * s2 + m^3) / s2
  g <- g_hat
  d <- d_hat
  for (i in seq_len(1000)) {
    g_new <- (t2 * n * g_hat + d * g_bar) / (t2 * n + d)
    d_new <- (colSums(sweep(S, 2, g_new, "-")^2) / 2 + b) / (n / 2 + a - 1)
    change <- max(abs(g_new - g) / abs(g), abs(d_new - d) / d, na.rm = TRUE)
    g <- g_new
    d <- d_new
    if (change < 1e-4) break
  }
  list(center = g, scale = sqrt(d))
}

#' Scale features with the values of \code{compute_scaling()}
#'
#' Pooled: every sample is scaled with the training mean and SD. Within-cohort: the samples of a cohort seen in
#' training are scaled with the mean and SD of that cohort's training samples; the samples of a new cohort (a
#' validation cohort of leave-one-cohort-out, or the held-out cohort) with the mean and SD of that cohort itself
#' (its features only, not its outcome).
#'
#' @param X Features to scale.
#' @param scaling Output of \code{compute_scaling()}.
#' @param cohort Cohort of each row of \code{X} (needed for within-cohort scaling).
#' @return A data frame with the scaled features.
#' @keywords internal
apply_scaling <- function(X, scaling, cohort = NULL) {
  center_scale <- function(M, values) sweep(sweep(M, 2, values$center, "-"), 2, values$scale, "/")

  if (scaling$method == "pooled") {
    M <- as.matrix(X[, names(scaling$center), drop = FALSE])
    return(as.data.frame(center_scale(M, scaling)))
  }

  if (is.null(cohort)) stop("`cohort` is needed for within-cohort scaling and ComBat.\n")
  cohort <- as.character(cohort)
  M <- as.matrix(X[, scaling$features, drop = FALSE])
  if (scaling$method == "combat") M <- center_scale(M, scaling$pooled)
  for (co in unique(cohort)) {
    rows <- cohort == co
    values <- scaling$per_cohort[[co]]
    if (is.null(values)) { # cohort not seen in training: its own values, from its features only
      values <- if (scaling$method == "combat") combat_cohort(M[rows, , drop = FALSE]) else
        compute_scaling(M[rows, , drop = FALSE], "pooled")
    }
    M[rows, ] <- center_scale(M[rows, , drop = FALSE], values)
  }
  as.data.frame(M)
}

#' Feature selection on the training samples
#'
#' @param X Features of the training samples.
#' @param target Outcome (\code{"yes"} = positive class, as in pipeML).
#' @param method \code{"auc"}: the \code{n_features} features with the largest univariate effect (|AUROC - 0.5|,
#'   Wilcoxon). \code{"lasso"}: features with a non-zero coefficient in a lasso logistic regression (glmnet, lambda
#'   from 5-fold cross-validation). \code{"boruta"}: features confirmed or tentative in Boruta.
#' @param n_features Number of features kept with \code{"auc"}.
#' @return Names of the selected features. If fewer than 2 are selected, the 2 with the largest univariate effect
#'   are kept instead (several algorithms need at least 2 features), with a warning.
#' @keywords internal
select_features <- function(X, target, method = c("auc", "lasso", "boruta"), n_features = 20) {
  method <- match.arg(method)
  survival <- is.data.frame(target)
  if (survival) {
    surv <- survival::Surv(target$time, target$event)
  } else {
    positive <- target == "yes"
  }

  if (method == "auc") {
    effect <- if (survival) {
      abs(apply(X, 2, function(x) survival::concordancefit(surv, x)$concordance) - 0.5)
    } else {
      abs(apply(X, 2, auroc_rank, positive = positive) - 0.5)
    }
    selected <- names(sort(effect, decreasing = TRUE))[seq_len(min(n_features, ncol(X)))]
  } else if (method == "lasso") {
    if (!requireNamespace("glmnet", quietly = TRUE)) stop("Install glmnet for feature_selection = 'lasso'.\n")
    if (survival) {
      fit <- glmnet::cv.glmnet(as.matrix(X), surv, family = "cox", alpha = 1, nfolds = 5)
      coefs <- as.matrix(stats::coef(fit, s = "lambda.min"))[, 1]
    } else {
      fit <- glmnet::cv.glmnet(as.matrix(X), as.numeric(positive), family = "binomial", alpha = 1, nfolds = 5)
      coefs <- as.matrix(stats::coef(fit, s = "lambda.min"))[-1, 1]
    }
    selected <- names(coefs)[coefs != 0]
  } else {
    if (survival) stop("feature_selection = \"boruta\" is only available for classification.\n")
    if (!requireNamespace("Boruta", quietly = TRUE)) stop("Install Boruta for feature_selection = 'boruta'.\n")
    fit <- Boruta::Boruta(X, factor(positive))
    selected <- names(fit$finalDecision)[fit$finalDecision %in% c("Confirmed", "Tentative")]
  }

  if (length(selected) < 2) {
    warning("Feature selection kept fewer than 2 features: the 2 with the largest univariate effect are used.", call. = FALSE)
    selected <- select_features(X, target, "auc", n_features = 2)
  }
  selected
}

#' Chance level of the AUROC or C-index by permutation
#'
#' The outcomes of the test samples are shuffled \code{n_perm} times; each time the AUROC (classification) or the
#' C-index (survival: the time and event of a sample are shuffled together) of the same predictions is recomputed.
#' This gives the value reached without signal for these samples. With several models predicting the same samples
#' (one column each), \code{p_adjusted} corrects for picking the best of them (max-T: the share of permutations in
#' which the best model reaches the observed value).
#'
#' @param scores Predicted scores: a vector, or a matrix with one column per model. Classification: higher scores for
#'   the positive class; survival: risk scores (higher = shorter survival).
#' @param outcome Classification: logical vector, \code{TRUE} for the positive samples. Survival: a
#'   \code{survival::Surv} object.
#' @param n_perm Number of permutations.
#' @return A data frame with one row per model: observed AUROC (\code{AUROC}) or C-index (\code{CINDEX}), chance band
#'   (\code{Chance_lower}, \code{Chance_upper}: 2.5th and 97.5th percentiles of the permutation values), one-sided
#'   permutation p-value and max-T adjusted p-value.
#' @examples
#' set.seed(1)
#' positive <- rep(c(TRUE, FALSE), each = 20)
#' scores <- cbind(informative = rnorm(40) + positive, noise = rnorm(40))
#' pipeML:::compute_permutation_chance(scores, positive, n_perm = 200)
#' @keywords internal
compute_permutation_chance <- function(scores, outcome, n_perm = 1000) {
  scores <- as.matrix(scores)
  if (is.null(colnames(scores))) colnames(scores) <- paste0("Model", seq_len(ncol(scores)))
  survival <- inherits(outcome, "Surv")
  if (survival) {
    metric <- "CINDEX"
    value <- function(score, y) survival::concordancefit(y, score, reverse = TRUE)$concordance
    shuffle <- function(y) y[sample(nrow(y))]
  } else {
    metric <- "AUROC"
    outcome <- as.logical(outcome)
    value <- function(score, y) auroc_rank(score, y)
    shuffle <- function(y) sample(y)
  }

  observed <- apply(scores, 2, value, y = outcome)
  null_values <- matrix(NA_real_, nrow = n_perm, ncol = ncol(scores))
  for (b in seq_len(n_perm)) {
    shuffled <- shuffle(outcome)
    null_values[b, ] <- apply(scores, 2, value, y = shuffled)
  }
  null_best <- apply(null_values, 1, max)

  p_value <- numeric(ncol(scores))
  p_adjusted <- numeric(ncol(scores))
  for (j in seq_len(ncol(scores))) {
    p_value[j] <- (1 + sum(null_values[, j] >= observed[j])) / (n_perm + 1)
    p_adjusted[j] <- (1 + sum(null_best >= observed[j])) / (n_perm + 1)
  }

  out <- data.frame(Model = colnames(scores),
                    Observed = observed,
                    Chance_lower = apply(null_values, 2, stats::quantile, 0.025),
                    Chance_upper = apply(null_values, 2, stats::quantile, 0.975),
                    p_value = p_value,
                    p_adjusted = p_adjusted,
                    row.names = NULL)
  names(out)[2] <- metric
  out
}

#' Warn when the predictions on a test set are nearly constant
#'
#' A model that gives almost the same probability to every test sample has an unstable AUROC and meaningless
#' threshold-based metrics.
#'
#' @param prob Predicted probabilities of the positive class.
#' @param sd_thr SD below which a warning is given.
#' @return The SD of the predictions (invisibly).
#' @keywords internal
check_constant_predictions <- function(prob, sd_thr = 0.05) {
  s <- stats::sd(prob)
  if (!is.na(sd_thr) && (is.na(s) || s < sd_thr)) {
    warning("Near-constant predictions on the test set (SD of the predicted probabilities = ", signif(s, 2),
            ", below ", sd_thr, "): the AUROC is unstable and threshold-based metrics are not meaningful.", call. = FALSE)
  }
  invisible(s)
}

# AUROC from ranks (Mann-Whitney): probability that a positive sample has a higher score than a negative one
auroc_rank <- function(score, positive) {
  r <- rank(score)
  n_pos <- sum(positive)
  n_neg <- sum(!positive)
  (sum(r[positive]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
}
