# fold_features(): features built inside each fold from two plain functions (added 2026-12-11). The user writes
# fit() (learn on the training samples) and project() (features of other samples); fold_features() generates the
# fold construction function of custom_features (fold files, final mode, tunable parameters, outcome columns), so
# train_models() and compute_lodo() use it unchanged.

#' Features built inside each fold from a fit and a project function
#'
#' Builds the \code{custom_features} argument of \code{train_models()} and \code{compute_lodo()} from two functions:
#' \code{fit()}, which learns the features on the training samples (for example principal components, co-expression
#' modules or cell subgroups), and \code{project()}, which computes the same features for other samples with what
#' \code{fit()} learned. pipeML calls \code{fit()} on the training samples of each cross-validation fold and
#' \code{project()} on its validation samples, so the validation samples never influence the features; then
#' \code{fit()} on all the training samples for the final model, and \code{project()} on new samples in
#' \code{compute_prediction()} and \code{predict()}.
#'
#' @param fit A function \code{function(x, ...)}. \code{x}: the features of the training samples (samples in rows,
#'   without the outcome). It returns a list with an element \code{features}: the new features of these samples
#'   (one row per sample, in the order of \code{x}), and anything else \code{project()} needs (for example the
#'   learned structure). Its other arguments are given in \code{fixed}, \code{tunable} or \code{sample_data}. Two
#'   argument names are reserved: \code{y} receives the outcome of the training samples (a factor with levels
#'   \code{"no"}, \code{"yes"}, \code{"yes"} being the positive class, or a \code{survival::Surv} object), for
#'   features that use the outcome (for example genes selected by differential expression); \code{cohort} receives
#'   their cohort (\code{batch_var}). Give them only if the features need them.
#' @param project A function \code{function(fitted, x)}. \code{fitted}: the list returned by \code{fit()};
#'   \code{x}: the features of other samples. It returns their new features, with the columns of
#'   \code{fitted$features}. An optional argument \code{cohort} receives the cohort of the samples during the
#'   cross-validation (\code{NULL} for new samples).
#' @param fixed Named list of values of arguments of \code{fit()}.
#' @param tunable Named list of candidate values of arguments of \code{fit()}: every combination is evaluated, together
#'   with the hyperparameters of the models, and the selected values are in \code{res$Custom_output$Parameters}.
#'   Each fold builds its features once per combination, shared by all the models.
#' @param sample_data Named list of objects with one entry per sample, passed to the arguments of \code{fit()} of the
#'   same names, restricted to the samples it receives (for example the raw counts when the features are cell type
#'   proportions). Vectors are matched to the samples by name (or by position, in the order of the rows of the
#'   features, if they have no names); matrices and data frames by their row names or, if those are not the sample
#'   names, their column names (genes x samples). They are only given to \code{fit()}: \code{project()} must build
#'   the features of new samples from their features alone.
#'
#' @return A list with \code{build} (the fold construction function), \code{test} (the function building the
#'   features of new samples) and \code{tunable}, to give to \code{custom_features}.
#'
#' @details
#' The outcome is never given to \code{fit()} unless it has an argument \code{y}, and \code{project()} never receives
#' it. pipeML stops with an error if \code{fit()} or \code{project()} fails in a fold (with the fold and the
#' parameter values), if \code{project()} does not return the columns of \code{fitted$features}, or if a feature
#' is a copy of the outcome. The folds are built one after the other, or in parallel with the plan set with
#' \code{future::plan()}; random numbers are drawn from the session (call \code{set.seed()} before
#' \code{train_models()}), with the same results in parallel.
#'
#' @examples
#' # Principal components learned on the training samples of each fold
#' pca_folds <- fold_features(
#'   fit = function(x, n_pc = 3) {
#'     pca <- stats::prcomp(x, center = TRUE, scale. = TRUE)
#'     list(features = pca$x[, seq_len(n_pc), drop = FALSE], pca = pca)
#'   },
#'   project = function(fitted, x) {
#'     stats::predict(fitted$pca, x)[, colnames(fitted$features), drop = FALSE]
#'   },
#'   tunable = list(n_pc = c(2, 4)))
#'
#' \donttest{
#' data <- pipeML::data_example_classification
#' X <- data[, setdiff(colnames(data), "target")]
#' set.seed(123)
#' res <- train_models(X, target_var = data$target, task_type = "classification", positive_class = "1",
#'                     methods = c("LASSO", "KNN"), k_folds = 3, n_rep = 1,
#'                     custom_features = pca_folds)
#' res$Custom_output$Parameters
#' }
#'
#' @export
fold_features <- function(fit, project, fixed = list(), tunable = list(), sample_data = list()) {
  if (!is.function(fit)) stop("`fit` must be a function(x, ...).\n")
  if (!is.function(project)) stop("`project` must be a function(fitted, x).\n")
  for (arg in c("fixed", "tunable", "sample_data")) {
    value <- get(arg)
    if (is.null(value)) value <- list()
    if (!is.list(value) || (length(value) > 0 && (is.null(names(value)) || any(names(value) == "")))) {
      stop("`", arg, "` must be a named list.\n")
    }
    assign(arg, value)
  }
  fit_args <- names(formals(fit))
  given <- c(names(fixed), names(tunable), names(sample_data))
  if (any(duplicated(given))) stop("An argument is given twice in `fixed`, `tunable` and `sample_data`.\n")
  if (any(given %in% c("y", "cohort"))) stop("`y` and `cohort` are given by pipeML: don't set them.\n")
  unknown <- setdiff(given, fit_args)
  if (length(unknown) > 0 && !"..." %in% fit_args) {
    stop("Not arguments of `fit`: ", paste(unknown, collapse = ", "), ".\n")
  }
  if (length(tunable) > 0 && any(lengths(tunable) == 0)) stop("Every element of `tunable` needs at least one value.\n")
  wants_y <- "y" %in% fit_args
  fit_cohort <- "cohort" %in% fit_args
  project_cohort <- "cohort" %in% names(formals(project))

  # fit() on rows `idx` of x, with the parameter values `params` (list)
  run_fit <- function(x, idx, params, outcome, cohort, label) {
    args <- c(list(x[idx, , drop = FALSE]), fixed, params)
    samples <- rownames(x)
    for (nm in names(sample_data)) {
      args[[nm]] <- sample_subset(sample_data[[nm]], samples[idx], samples, nm)
    }
    if (wants_y) args$y <- outcome_value(outcome[idx, , drop = FALSE])
    if (fit_cohort) args$cohort <- if (!is.null(cohort)) cohort[idx]
    fitted <- tryCatch(do.call(fit, args), error = function(e) {
      stop("fit() failed", label, ": ", conditionMessage(e), call. = FALSE)
    })
    if (!is.list(fitted) || is.null(fitted$features)) {
      stop("fit() must return a list with an element `features`", label, ".\n", call. = FALSE)
    }
    features <- as.data.frame(fitted$features, check.names = FALSE)
    if (nrow(features) != length(idx)) {
      stop("fit()$features has ", nrow(features), " rows for ", length(idx), " samples", label, ".\n", call. = FALSE)
    }
    if (ncol(features) == 0) stop("fit() built no feature", label, ".\n", call. = FALSE)
    if (any(duplicated(colnames(features)))) stop("fit()$features has duplicated column names", label, ".\n", call. = FALSE)
    rownames(features) <- samples[idx]
    fitted$features <- features
    check_not_outcome(features, outcome[idx, , drop = FALSE], label)
    fitted
  }

  # project() on rows `idx` of x (cohort: NULL for new samples)
  run_project <- function(fitted, x, cohort = NULL, label = "") {
    args <- list(fitted, x)
    if (project_cohort) args$cohort <- cohort
    out <- tryCatch(do.call(project, args), error = function(e) {
      stop("project() failed", label, ": ", conditionMessage(e), call. = FALSE)
    })
    out <- as.data.frame(out, check.names = FALSE)
    missing <- setdiff(colnames(fitted$features), colnames(out))
    if (length(missing) > 0) {
      stop("project() did not return ", length(missing), " feature(s) built by fit()", label, ": ",
           paste(utils::head(missing, 3), collapse = ", "), ".\n", call. = FALSE)
    }
    if (nrow(out) != nrow(x)) {
      stop("project() returned ", nrow(out), " rows for ", nrow(x), " samples", label, ".\n", call. = FALSE)
    }
    out <- out[, colnames(fitted$features), drop = FALSE]
    rownames(out) <- rownames(x)
    out
  }

  # fit() and project() get the features with their own names (e.g. gene symbols such as HLA-A); the features they
  # build are given to the models with syntactic names, as pipeML's standard path does (same mapping for all samples:
  # project() returns the columns of fit())
  syntactic <- function(d) {
    colnames(d) <- make.names(colnames(d), unique = TRUE)
    d
  }

  build <- function(data, folds = NULL, bestune = NULL, cohort = NULL, ...) {
    outcome_cols <- if ("target" %in% colnames(data)) "target" else c("time", "event")
    if (!all(outcome_cols %in% colnames(data))) {
      stop("The data must have a 'target' column (classification) or 'time' and 'event' columns (survival).\n")
    }
    survival <- !identical(outcome_cols, "target")
    outcome <- data[, outcome_cols, drop = FALSE]
    x <- data[, setdiff(colnames(data), outcome_cols), drop = FALSE]
    if (is.null(rownames(x)) || any(duplicated(rownames(x)))) rownames(x) <- paste0("Sample", seq_len(nrow(x)))
    if (!is.null(cohort)) cohort <- as.character(cohort)
    all_rows <- seq_len(nrow(x))

    # Final model: fit() on all the training samples, with the selected parameter values
    if (!is.null(bestune)) {
      params <- list()
      if (length(tunable) > 0) {
        if (!all(names(tunable) %in% names(bestune))) stop("`bestune` does not have the tunable parameters.\n")
        params <- lapply(as.list(as.data.frame(bestune)[1, names(tunable), drop = FALSE]), unname)
      }
      fitted <- run_fit(x, all_rows, params, outcome, cohort, "")
      selected <- if (length(tunable) > 0) as.data.frame(params, check.names = FALSE) else bestune
      return(list(cbind(syntactic(fitted$features), outcome), fitted, selected))
    }

    # Folds: fit() on the training samples of each fold, project() on its validation samples, for each combination
    # of the tunable parameters
    if (is.null(folds)) stop("Give `folds` (training rows of each fold) or `bestune`.\n")
    fold_names <- if (is.null(names(folds))) paste0("Fold", seq_along(folds)) else names(folds)
    grid <- if (length(tunable) > 0) expand.grid(tunable, stringsAsFactors = FALSE) else data.frame(row.names = 1)
    seeds <- sample.int(1e8, length(folds))

    run_fold <- function(i) {
      withr::with_seed(seeds[i], {
        train_idx <- folds[[i]]
        test_idx <- setdiff(all_rows, train_idx)
        lapply(seq_len(nrow(grid)), function(g) {
          params <- if (length(tunable) > 0) lapply(as.list(grid[g, , drop = FALSE]), unname) else list()
          label <- paste0(" in fold ", fold_names[i],
                          if (length(params) > 0) paste0(" (", paste(names(params), params, sep = " = ", collapse = ", "), ")"))
          fitted <- run_fit(x, train_idx, params, outcome, cohort, label)
          test <- syntactic(run_project(fitted, x[test_idx, , drop = FALSE], if (!is.null(cohort)) cohort[test_idx], label))
          if (survival) test <- cbind(test, outcome[test_idx, , drop = FALSE])
          out <- list(train_data = cbind(syntactic(fitted$features), outcome[train_idx, , drop = FALSE]),
                      test_data = test,
                      obs_test = if (survival) outcome[test_idx, , drop = FALSE] else outcome$target[test_idx],
                      rowIndex = test_idx,
                      fold_name = fold_names[i])
          if (length(params) > 0) out$params <- grid[g, , drop = FALSE]
          out
        })
      })
    }

    # In parallel with the user's future plan (the files are saved here, not by the workers)
    parallel <- length(folds) > 1 && parallel_backend(NULL)
    if (parallel) {
      `%op%` <- foreach::`%dopar%`
      results <- foreach::foreach(i = seq_along(folds), .errorhandling = "stop") %op% run_fold(i)
    } else {
      results <- lapply(seq_along(folds), run_fold)
    }

    dir.create("Results", showWarnings = FALSE)
    for (i in seq_along(results)) {
      fold <- if (length(tunable) > 0) results[[i]] else results[[i]][[1]]
      saveRDS(fold, file.path("Results", paste0("fold_", fold_names[i], ".rds")))
    }
    invisible(NULL)
  }
  class(build) <- c("pipeml_fold_features", class(build))

  test <- function(custom_output, test_data) {
    syntactic(run_project(custom_output, as.data.frame(test_data, check.names = FALSE), NULL, " on the new samples"))
  }

  list(build = build, test = test, tunable = if (length(tunable) > 0) tunable)
}

#' Restrict an object with one entry per sample to some samples
#'
#' Internal helper of \code{fold_features()}.
#'
#' @param obj Vector, matrix or data frame.
#' @param samples Sample names to keep, in this order.
#' @param all_samples Names of all the samples (rows of the features), for unnamed vectors.
#' @param name Name of the object, for the error messages.
#'
#' @return \code{obj} restricted to \code{samples}.
#'
#' @keywords internal
sample_subset <- function(obj, samples, all_samples, name) {
  if (is.null(dim(obj))) {
    if (!is.null(names(obj))) {
      if (!all(samples %in% names(obj))) stop("`sample_data$", name, "`: its names are not the sample names.\n", call. = FALSE)
      return(obj[samples])
    }
    if (length(obj) != length(all_samples)) {
      stop("`sample_data$", name, "` has ", length(obj), " values for ", length(all_samples), " samples.\n", call. = FALSE)
    }
    return(obj[match(samples, all_samples)])
  }
  if (!is.null(rownames(obj)) && all(samples %in% rownames(obj))) return(obj[samples, , drop = FALSE])
  if (!is.null(colnames(obj)) && all(samples %in% colnames(obj))) return(obj[, samples, drop = FALSE])
  stop("`sample_data$", name, "`: its row names or column names must include the sample names (row names of the ",
       "features).\n", call. = FALSE)
}

#' Outcome given to fit()
#'
#' Internal helper of \code{fold_features()}: a factor (\code{"no"}, \code{"yes"}) for classification, a
#' \code{survival::Surv} object for survival.
#'
#' @param outcome Data frame with \code{target}, or \code{time} and \code{event}.
#'
#' @return The outcome.
#'
#' @keywords internal
outcome_value <- function(outcome) {
  if ("target" %in% names(outcome)) return(factor(outcome$target, levels = c("no", "yes")))
  survival::Surv(outcome$time, outcome$event)
}

#' Stop if a feature is a copy of the outcome
#'
#' Internal helper of \code{fold_features()}.
#'
#' @param features Data frame of the features built by fit().
#' @param outcome Data frame with \code{target}, or \code{time} and \code{event}, of the same samples.
#' @param label Fold and parameters, for the error message.
#'
#' @return \code{NULL}, invisibly.
#'
#' @keywords internal
check_not_outcome <- function(features, outcome, label) {
  values <- lapply(outcome, function(v) if (is.numeric(v)) v else as.numeric(v == "yes"))
  for (f in colnames(features)) {
    v <- features[[f]]
    if (!is.numeric(v)) next
    for (o in names(values)) {
      if (length(unique(values[[o]])) > 1 && isTRUE(all.equal(unname(v), unname(values[[o]]), check.attributes = FALSE))) {
        stop("The feature '", f, "' built by fit() is a copy of the outcome ('", o, "')", label,
             ": fit() must not use the outcome as a feature.\n", call. = FALSE)
      }
    }
  }
  invisible(NULL)
}
