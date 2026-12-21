# Deprecated functions and arguments, kept so that existing scripts still run (with a warning). The functions were
# renamed on 2026-12-07; their arguments were simplified in pipeML 0.0.3 (2026-12-09), and train_and_predict() was
# replaced by train_models() followed by compute_prediction().

#' Deprecated functions
#'
#' These functions still work, with a deprecation warning, and accept the arguments of pipeML before 0.0.3:
#' \itemize{
#'   \item \code{compute_features.training.ML()}: use \code{\link{train_models}()}.
#'   \item \code{train_and_predict()} and \code{compute_features.ML()}: use \code{\link{train_models}()}, then
#'     \code{\link{compute_prediction}()}.
#'   \item \code{compute_LODO.ML()}: use \code{\link{compute_lodo}()}.
#'   \item \code{compute_permutation_auroc()}: the chance level is returned by \code{\link{compute_prediction}()}
#'     (\code{Chance_pvalue} of \code{$Performance}), \code{\link{compute_prediction_models}()}, \code{\link{compute_lodo}()} and
#'     \code{\link{compute_leaderboard}()}.
#' }
#' Their old arguments are translated: \code{trait.positive} to \code{positive_class};
#' \code{fold_construction_fun}, \code{fold_construction_args_fixed}, \code{fold_construction_args_tunable},
#' \code{test_construction_fun} and \code{fold_cohort_arg} to \code{custom_features}; \code{return = TRUE} to
#' \code{output_dir} (\code{"Results"} if not given); \code{search = "random"} with \code{tune_length} to
#' \code{random_search}; \code{threshold = "sensitivity"} or \code{"specificity"} with \code{threshold_target} to
#' \code{c(sensitivity = )} or \code{c(specificity = )}; \code{seed} to a call inside \code{withr::with_seed()}.
#' \code{LODO = FALSE} drops \code{batch_var} (the folds are then not stratified by cohort, as before), and
#' \code{file_name}, \code{file.name}, \code{preprocess}, \code{cv_summary} (the mean is always used), \code{task_type} (of the prediction functions),
#' \code{constant_sd}, \code{n_groups}, \code{build_features}, \code{width} and \code{height} are ignored.
#' \code{compute_LODO.ML()} returns the output of \code{compute_lodo()} restricted as before: \code{held_out} keeps
#' only those cohorts, and without \code{all_models = TRUE} \code{Performance} keeps the rows of the selected models
#' only (without \code{Model_predictions}; the chance level is \code{Chance_pvalue}, adjusted for all the models of the cohort); \code{n_features} is ignored (\code{feature_selection = "auc"} keeps 20
#' features).
#'
#' @param ... Arguments of the old function.
#'
#' @return The output of the new function; for \code{train_and_predict()} and \code{compute_features.ML()}, the list
#'   they returned before (\code{Model}, the output of \code{train_models()}, and the test performance).
#'
#' @name pipeML-deprecated
#' @keywords internal
NULL

#' @rdname pipeML-deprecated
#' @export
compute_features.training.ML <- function(...) {
  .Deprecated("train_models", package = "pipeML", msg = "`compute_features.training.ML()` is deprecated; use `train_models()` instead.")
  old_train_models(list(...))
}

#' @rdname pipeML-deprecated
#' @export
train_and_predict <- function(...) {
  .Deprecated("train_models", package = "pipeML",
              msg = "`train_and_predict()` is deprecated; use `train_models()` and then `compute_prediction()`.")
  old_train_and_predict(list(...))
}

#' @rdname pipeML-deprecated
#' @export
compute_features.ML <- function(...) {
  .Deprecated("train_models", package = "pipeML",
              msg = "`compute_features.ML()` is deprecated; use `train_models()` and then `compute_prediction()`.")
  old_train_and_predict(list(...))
}

#' @rdname pipeML-deprecated
#' @export
compute_LODO.ML <- function(...) {
  .Deprecated("compute_lodo", package = "pipeML", msg = "`compute_LODO.ML()` is deprecated; use `compute_lodo()` instead.")
  args <- name_args(list(...), c("features", "target_var", "positive_class", "cohort", "fold_construction_fun",
                                 "fold_construction_args_fixed", "fold_cohort_arg", "test_construction_fun", "scaling",
                                 "feature_selection", "n_features", "covariates", "impute", "held_out", "n_perm",
                                 "constant_sd", "all_models", "seed", "file_name"))
  translated <- translate_old_args(args)
  new_args <- translated$args
  # Removed arguments of compute_lodo(): every cohort is held out and predicted by every model; the old output is
  # rebuilt from the new one
  if (!is.null(new_args$n_features) && new_args$n_features != 20) {
    warning("`n_features` was removed and is ignored: feature_selection = \"auc\" keeps 20 features.", call. = FALSE)
  }
  if (!is.null(new_args$n_perm) && new_args$n_perm != 1000) {
    warning("`n_perm` was removed and is ignored: the chance level uses 1000 permutations.", call. = FALSE)
  }
  held_out <- new_args$held_out
  all_models <- isTRUE(new_args$all_models)
  new_args <- new_args[setdiff(names(new_args), c("n_features", "held_out", "all_models", "n_perm"))]
  if (is.null(new_args$scaling)) new_args$scaling <- "pooled" # old default of compute_LODO.ML()
  out <- with_old_seed(translated$seed, do.call(compute_lodo, new_args))
  if (!is.null(held_out)) {
    keep <- names(out$Predictions) %in% held_out
    out$Performance <- out$Performance[out$Performance$Cohort %in% held_out, , drop = FALSE]
    rownames(out$Performance) <- NULL
    out$Predictions <- out$Predictions[keep]
    out$Model_predictions <- out$Model_predictions[keep]
    out$Models <- out$Models[keep]
  }
  out$Pooled_metrics <- pooled_metrics(out$Predictions) # old output: the selected model of each cohort
  if (!all_models) {
    out$Performance <- out$Performance[out$Performance$Selected,
                                       setdiff(names(out$Performance), c("Model", "Selected"))]
    rownames(out$Performance) <- NULL
    out$Model_predictions <- NULL
  }
  out
}

#' @rdname pipeML-deprecated
#' @export
compute_permutation_auroc <- function(...) {
  .Deprecated("compute_prediction", package = "pipeML",
              msg = paste("`compute_permutation_auroc()` is deprecated: the chance level is returned by",
                          "`compute_prediction()` (`$Performance$Chance_pvalue`), `compute_prediction_models()`, `compute_lodo()` and",
                          "`compute_leaderboard()`."))
  args <- name_args(list(...), c("scores", "positive", "n_perm", "seed"))
  names(args)[names(args) == "positive"] <- "outcome"
  seed <- args$seed
  args$seed <- NULL
  with_old_seed(seed, do.call(compute_permutation_chance, args))
}

# Old arguments of train_models() (before 0.0.3), in their order (positional calls)
old_train_models_args <- c("features_train", "task_type", "target_var", "positive_class", "time_var", "event_var",
                           "metric", "k_folds", "n_rep", "LODO", "batch_var", "file_name", "ncores", "return",
                           "fold_construction_fun", "fold_construction_args_fixed", "fold_construction_args_tunable",
                           "seed", "preprocess", "inner_cv", "cv_summary", "methods", "custom_models", "tune_grids",
                           "stacking", "test_construction_fun", "output_dir", "search", "tune_length",
                           "max_runtime_mins", "calibrate", "covariates", "impute", "threshold", "threshold_target")

#' Helpers of the deprecated functions
#'
#' \code{name_args()} names the positional arguments of a call with the argument names of the old function;
#' \code{translate_old_args()} translates the old arguments into those of pipeML 0.0.3 (see
#' \code{?pipeML-deprecated}); \code{with_old_seed()} evaluates a call inside \code{withr::with_seed()} when a seed was
#' given; \code{old_train_models()} and \code{old_train_and_predict()} run the old functions.
#'
#' @param args List of the arguments of the call.
#' @param old_names Argument names of the old function, in their order.
#' @param seed A seed, or \code{NULL}.
#' @param code Code to evaluate.
#'
#' @return \code{name_args()}: \code{args}, named. \code{translate_old_args()}: a list with \code{args} and
#'   \code{seed}, and \code{output_dir}.
#'
#' @keywords internal
name_args <- function(args, old_names) {
  if (length(args) == 0) return(args)
  given <- if (is.null(names(args))) rep("", length(args)) else names(args)
  free <- setdiff(old_names, given)
  unnamed <- which(given == "")
  given[unnamed] <- free[seq_along(unnamed)]
  names(args) <- given
  args
}

#' @rdname name_args
#' @keywords internal
translate_old_args <- function(args) {
  names(args)[names(args) == "trait.positive"] <- "positive_class"
  names(args)[names(args) == "file.name"] <- "file_name"
  seed <- args$seed
  if (!is.null(seed)) warning("`seed` is deprecated: call set.seed() before this function instead.", call. = FALSE)
  if (!is.null(args$preprocess)) {
    warning("`preprocess` is deprecated and ignored: pipeML no longer removes near-constant or correlated features.",
            call. = FALSE)
  }
  if (!is.null(args$max_runtime_mins)) {
    warning("`max_runtime_mins` was removed and is ignored: every model is trained.", call. = FALSE)
  }
  if (!is.null(args$cv_summary) && !identical(args$cv_summary, "mean")) {
    warning("`cv_summary` was removed and is ignored: the cross-validation metrics are averaged over the folds (mean).",
            call. = FALSE)
  }
  # Without LODO, batch_var was only used by leave-one-cohort-out cross-validation
  if ("LODO" %in% names(args) && !isTRUE(args$LODO) && !identical(args$inner_cv, "leave_one_cohort_out")) {
    args$batch_var <- NULL
  }
  output_dir <- args$output_dir
  if ("return" %in% names(args)) output_dir <- if (isTRUE(args$return)) (if (is.null(output_dir)) "Results" else output_dir)
  custom <- list(build = args$fold_construction_fun, test = args$test_construction_fun,
                 fixed = args$fold_construction_args_fixed, tunable = args$fold_construction_args_tunable,
                 cohort_arg = args$fold_cohort_arg)
  custom <- Filter(Negate(is.null), custom)
  if (identical(args$search, "random")) args$random_search <- if (is.null(args$tune_length)) 10 else args$tune_length
  if (length(args$threshold) == 1 && args$threshold %in% c("sensitivity", "specificity")) {
    args$threshold <- stats::setNames(if (is.null(args$threshold_target)) 0.9 else args$threshold_target, args$threshold)
  }
  dropped <- c("seed", "preprocess", "LODO", "return", "file_name", "fold_construction_fun", "test_construction_fun",
               "fold_construction_args_fixed", "fold_construction_args_tunable", "fold_cohort_arg", "search",
               "tune_length", "threshold_target", "max_runtime_mins", "cv_summary", "constant_sd", "n_groups", "build_features", "width", "height")
  args <- args[setdiff(names(args), dropped)]
  if (length(custom) > 0) args$custom_features <- custom
  if (!is.null(output_dir) || "output_dir" %in% names(args)) args["output_dir"] <- list(output_dir)
  list(args = args, seed = seed, output_dir = output_dir)
}

#' @rdname name_args
#' @keywords internal
with_old_seed <- function(seed, code) {
  if (is.null(seed)) code else withr::with_seed(seed, code)
}

#' @rdname name_args
#' @keywords internal
old_train_models <- function(args) {
  translated <- translate_old_args(name_args(args, old_train_models_args))
  with_old_seed(translated$seed, do.call(train_models, translated$args))
}

#' @rdname name_args
#' @keywords internal
old_train_and_predict <- function(args) {
  args <- name_args(args, c("features_train", "features_test", "coldata", "task_type", "trait", "positive_class",
                            "time_var", "event_var", "metric", "k_folds", "n_rep", "LODO", "batch_id", "file_name",
                            "ncores", "return", "fold_construction_fun", "fold_construction_args_fixed",
                            "fold_construction_args_tunable", "seed", "preprocess", "methods", "custom_models",
                            "tune_grids", "stacking", "test_construction_fun", "output_dir", "search", "tune_length",
                            "max_runtime_mins", "calibrate", "covariates", "impute", "threshold", "threshold_target",
                            "eval_times"))
  if (is.null(args$metric)) args$metric <- "AUROC"
  lodo <- isTRUE(args$LODO) # the cohort (batch_id) was only used with LODO = TRUE
  translated <- translate_old_args(args)
  seed <- translated$seed
  args <- translated$args
  task_type <- args$task_type
  if (length(task_type) != 1 || !task_type %in% c("classification", "survival")) {
    stop("`task_type` must be provided: either 'classification' or 'survival'.\n")
  }
  features_train <- args$features_train
  features_test <- args$features_test
  coldata <- args$coldata
  missing_ids <- setdiff(c(rownames(features_train), rownames(features_test)), rownames(coldata))
  if (length(missing_ids) > 0) {
    stop("These samples are missing from rownames(coldata): ", paste(utils::head(missing_ids, 10), collapse = ", "),
         if (length(missing_ids) > 10) paste0(" ... (", length(missing_ids), " in total)"))
  }
  # Outcomes and cohort: columns of coldata, matched to the feature rows by name; covariates from coldata if they are
  # not features
  train_info <- coldata[rownames(features_train), , drop = FALSE]
  test_info <- coldata[rownames(features_test), , drop = FALSE]
  from_coldata <- setdiff(args$covariates, colnames(features_train))
  features_train <- cbind(features_train, train_info[from_coldata])
  features_test <- cbind(features_test, test_info[from_coldata])
  column <- function(info, name) if (is.null(name)) NULL else info[[name]]

  train_args <- args[setdiff(names(args), c("features_test", "coldata", "trait", "batch_id", "eval_times", "time_var",
                                            "event_var", "features_train"))]
  train_args$features_train <- features_train
  if (task_type == "classification") {
    if (is.null(args$trait)) stop("For classification, both `trait` and `positive_class` must be provided.\n")
    train_args$target_var <- column(train_info, args$trait)
  } else {
    train_args$time_var <- column(train_info, args$time_var)
    train_args$event_var <- column(train_info, args$event_var)
    train_args$metric <- NULL
  }
  if (lodo) {
    if (is.null(args$batch_id)) stop("When `LODO = TRUE`, `batch_id` (column of `coldata` with the cohort of each sample) must be provided.\n")
    train_args$batch_var <- column(train_info, args$batch_id)
  }

  with_old_seed(seed, {
    res <- do.call(train_models, train_args)
    pred <- evaluate_test_set(res, features_test, target_var = column(test_info, args$trait),
                              time_var = column(test_info, args$time_var), event_var = column(test_info, args$event_var),
                              eval_times = args$eval_times, output_dir = translated$output_dir, n_perm = 0)
    if (task_type == "classification") {
      list(Model = res, Metrics = attr(pred, "metrics"),
           AUC = list(AUROC = metric_ci(pred, "AUROC"), AUPRC = metric_ci(pred, "AUPRC")),
           Prediction = pred$Predictions[c("no", "yes")], Curve_bands = attr(pred, "curve_bands"),
           Threshold_metrics = pred$Threshold_metrics, Confusion = pred$Confusion)
    } else {
      ibs <- metric_ci(pred, "IBS")
      list(Model = res, C_index = metric_ci(pred, "CINDEX")$estimate, Prediction = pred$Predictions["risk"],
           Time_metrics = pred$Time_metrics,
           IBS = list(ibs = ibs$estimate, ibs_lower = ibs$lower, ibs_upper = ibs$upper,
                      ibs_reference = pred$Performance$Baseline[pred$Performance$Metric == "IBS"]))
    }
  })
}
