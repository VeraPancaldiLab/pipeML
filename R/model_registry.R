# Classification models trained by pipeML: one table used by both cross-validation paths (standard and custom
# folds) of compute_k_fold_CV().

#' Classification models available in pipeML
#'
#' Internal table of the classification models: for each model (named as in \code{ML_Models} and in the plots), the
#' caret method, the key of its hyperparameter grid in \code{get_tune_grid()} and whether caret may train it in
#' parallel. The first 11 models are the ones pipeML has always trained, in the same order; the others were added
#' on 2026-12-07.
#'
#' @return A named list with one element per model: \code{method} (caret method), \code{grid} (key passed to
#'   \code{get_tune_grid()}) and \code{allow_parallel} (\code{FALSE} for models with their own internal threads).
#'
#' @keywords internal
ml_model_registry <- function() {
  list(
    BAG         = list(method = "treebag",     grid = "treebag",     allow_parallel = TRUE),
    RF          = list(method = "rf",          grid = "rf",          allow_parallel = TRUE),
    C50         = list(method = "C5.0",        grid = "C5.0",        allow_parallel = TRUE),
    GLMNET      = list(method = "glmnet",      grid = "glmnet",      allow_parallel = TRUE),
    KNN         = list(method = "knn",         grid = "knn",         allow_parallel = TRUE),
    CART        = list(method = "rpart",       grid = "rpart",       allow_parallel = TRUE),
    LASSO       = list(method = "glmnet",      grid = "lasso",       allow_parallel = TRUE),
    RIDGE       = list(method = "glmnet",      grid = "ridge",       allow_parallel = TRUE),
    SVM_radial  = list(method = "svmRadial",   grid = "svmRadial",   allow_parallel = TRUE),
    SVM_linear  = list(method = "svmLinear",   grid = "svmLinear",   allow_parallel = TRUE),
    # xgboost and ranger use their own threads: caret does not train them in parallel (CPU contention)
    XGboost     = list(method = "xgbTree",     grid = "xgbTree",     allow_parallel = FALSE),
    RANGER      = list(method = "ranger",      grid = "ranger",      allow_parallel = FALSE),
    PAM         = list(method = "pam",         grid = "pam",         allow_parallel = TRUE),
    SPLSDA      = list(method = "spls",        grid = "spls",        allow_parallel = TRUE),
    SDA         = list(method = "sda",         grid = "sda",         allow_parallel = TRUE),
    NAIVE_BAYES = list(method = "naive_bayes", grid = "naive_bayes", allow_parallel = TRUE)
  )
}

#' Select the classification models to train
#'
#' Internal helper of \code{compute_k_fold_CV()}: builds the list of models to train from the built-in models
#' (\code{ml_model_registry()}), the models added by the user and the grids given by the user, and checks that the
#' packages of each model are installed.
#'
#' @param methods Character vector of built-in model names (see \code{ml_model_registry()}), or \code{NULL} for all
#'   of them. With \code{NULL}, models whose packages are not installed are skipped with a warning; models named in
#'   \code{methods} stop with an error instead.
#' @param custom_models Named list of additional caret models. Each element is either a caret method name (e.g.
#'   \code{"pls"}) or a list with \code{method} (a caret method name or a caret model definition list) and,
#'   optionally, \code{grid} (data frame of hyperparameter combinations).
#' @param tune_grids Named list of data frames: hyperparameter grids replacing the default grid of the models with
#'   these names.
#'
#' @return A named list of models, each with \code{method}, \code{grid} (a key of \code{get_tune_grid()}, a data
#'   frame, or \code{NULL} for caret's default grid of the method) and \code{allow_parallel}.
#'
#' @keywords internal
select_ml_models <- function(methods = NULL, custom_models = NULL, tune_grids = NULL) {

  registry <- ml_model_registry()

  if (is.null(methods)) {
    models <- registry
    all_default <- TRUE
  } else {
    unknown <- setdiff(methods, names(registry))
    if (length(unknown) > 0) {
      stop("Unknown model(s) in `methods`: ", paste(unknown, collapse = ", "), ". Available models: ",
           paste(names(registry), collapse = ", "), ". Use `custom_models` to add other caret models.\n")
    }
    models <- registry[unique(methods)]
    all_default <- FALSE
  }

  if (!is.null(custom_models)) {
    if (!is.list(custom_models) || is.null(names(custom_models)) || any(names(custom_models) == "")) {
      stop("`custom_models` must be a named list (one name per model).\n")
    }
    clash <- intersect(names(custom_models), c(names(registry), "STACK"))
    if (length(clash) > 0) {
      stop("These `custom_models` names are already used by pipeML: ", paste(clash, collapse = ", "), ".\n")
    }
    for (name in names(custom_models)) {
      spec <- custom_models[[name]]
      if (is.character(spec)) spec <- list(method = spec)
      if (!is.list(spec) || is.null(spec$method)) {
        stop("`custom_models$", name, "` must be a caret method name or a list with `method` (and optionally `grid`).\n")
      }
      if (!is.null(spec$grid) && !is.data.frame(spec$grid)) {
        stop("`custom_models$", name, "$grid` must be a data frame of hyperparameter combinations.\n")
      }
      models[[name]] <- list(method = spec$method, grid = spec$grid,
                             allow_parallel = !identical(spec$allow_parallel, FALSE))
    }
  }

  if (!is.null(tune_grids)) {
    if (!is.list(tune_grids) || is.null(names(tune_grids))) stop("`tune_grids` must be a named list of data frames.\n")
    unknown <- setdiff(names(tune_grids), names(models))
    if (length(unknown) > 0) {
      stop("`tune_grids` names models that are not trained: ", paste(unknown, collapse = ", "), ".\n")
    }
    for (name in names(tune_grids)) {
      if (!is.data.frame(tune_grids[[name]]) || nrow(tune_grids[[name]]) == 0) {
        stop("`tune_grids$", name, "` must be a data frame with at least one row.\n")
      }
      models[[name]]$grid <- tune_grids[[name]]
    }
  }

  # Packages required by each model (from caret's model definition)
  missing_pkgs <- lapply(models, function(spec) {
    info <- if (is.list(spec$method)) spec$method else caret::getModelInfo(spec$method, regex = FALSE)[[1]]
    if (is.null(info)) stop("caret has no model called '", spec$method, "'.\n")
    pkgs <- info$library
    pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  })
  missing_pkgs <- Filter(length, missing_pkgs)
  if (length(missing_pkgs) > 0) {
    detail <- paste0(names(missing_pkgs), " (", vapply(missing_pkgs, paste, character(1), collapse = ", "), ")",
                     collapse = "; ")
    pkgs <- unique(unlist(missing_pkgs))
    # Models chosen by the user must run; models only included by default are skipped
    chosen <- if (all_default) names(custom_models) else names(models)
    if (any(names(missing_pkgs) %in% chosen)) {
      stop("Packages needed by these models are not installed: ", detail, ". Install them with ",
           "install.packages(c(", paste0("\"", pkgs, "\"", collapse = ", "), ")).\n")
    }
    warning("These models are skipped because their packages are not installed: ", detail, ". Install them with ",
            "install.packages(c(", paste0("\"", pkgs, "\"", collapse = ", "), ")), or choose the models with `methods`.",
            call. = FALSE)
    models <- models[setdiff(names(models), names(missing_pkgs))]
  }

  if (length(models) == 0) stop("No model to train.\n")
  models
}

#' Hyperparameter grid of one model
#'
#' Internal helper: the grid of a model selected by \code{select_ml_models()}, computed once from \code{data} (the
#' training features and \code{target}). The same grid is used in every fold, in both cross-validation paths.
#'
#' @param spec One element of the output of \code{select_ml_models()}.
#' @param data Data frame with the features and a \code{target} column, used by data-dependent grids.
#' @param search \code{"grid"}: the fixed grid of \code{get_tune_grid()} (custom models without a grid: caret's
#'   default grid, 3 values per hyperparameter). \code{"random"}: \code{tune_length} random combinations drawn by
#'   caret's random search over each hyperparameter's range (lasso and ridge keep \code{alpha} at 1 and 0; treebag
#'   has no hyperparameter). Grids given by the user are used as they are in both cases.
#' @param tune_length Integer. Number of random combinations with \code{search = "random"} (fewer if some are
#'   drawn twice).
#'
#' @return A data frame with one row per hyperparameter combination.
#'
#' @keywords internal
model_grid <- function(spec, data, search = "grid", tune_length = 10) {
  if (is.data.frame(spec$grid)) return(spec$grid)
  if (search == "grid" && is.character(spec$grid)) return(get_tune_grid(spec$grid, data))
  if (identical(spec$grid, "treebag")) return(data.frame(parameter = "none"))

  # caret's grid function of the method: default grid of a custom model without grid, or random search. Random
  # values come from the session's random numbers (seeded by compute_k_fold_CV()), drawn once for all folds
  info <- if (is.list(spec$method)) spec$method else if (identical(spec$method, "xgbTree")) xgbtree_model() else
    caret::getModelInfo(spec$method, regex = FALSE)[[1]]
  len <- if (search == "random") tune_length else 3
  grid <- NULL
  invisible(utils::capture.output(
    grid <- info$grid(x = data[setdiff(names(data), "target")], y = data$target, len = len, search = search)
  ))
  if (identical(spec$grid, "lasso")) grid$alpha <- 1
  if (identical(spec$grid, "ridge")) grid$alpha <- 0
  grid <- unique(grid)
  rownames(grid) <- NULL
  grid
}

#' Model names in their pipeML spelling
#'
#' Internal helper of \code{train_models()} and \code{select_model()}: names given in any case (\code{"lasso"},
#' \code{"Lasso"}) are replaced by the name of the model (\code{"LASSO"}). Unknown names are kept, so that the error
#' that follows lists the available models.
#'
#' @param x Character vector of names, or \code{NULL}.
#' @param available Names of the available models.
#' @return \code{x} with the names of \code{available}.
#' @keywords internal
canonical_model_names <- function(x, available) {
  if (is.null(x) || !is.character(x)) return(x)
  i <- match(tolower(x), tolower(available))
  ifelse(is.na(i), x, available[i])
}
