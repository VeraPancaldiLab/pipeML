#' Parallel backend of the cross-validation
#'
#' Internal helper: the parallel loops of pipeML (caret's resamples, survival folds) run with \pkg{foreach} on the
#' \pkg{future} framework (\pkg{doFuture}). With \code{ncores > 1}, \code{ncores} local workers are started for the
#' call (\code{future::multisession}). Otherwise the plan set by the user with \code{future::plan()} is used (for
#' example \code{future::multisession} or a cluster scheduler with \pkg{future.batchtools}), and the loops run
#' sequentially if no plan was set. The previous plan and \pkg{foreach} backend are restored when the calling
#' function exits, also on error (before 2026-12-08: \code{parallel::makeCluster()} with \pkg{doParallel}).
#'
#' @param ncores Number of local workers, or \code{NULL} (or 1) to use the plan set by the user.
#' @param envir Environment of the calling function: the settings are restored when it exits.
#'
#' @return \code{TRUE} if the loops run in parallel, \code{FALSE} otherwise.
#'
#' @keywords internal
parallel_backend <- function(ncores, envir = parent.frame()) {
  if (!is.null(ncores) && ncores > 1) {
    old_plan <- future::plan(future::multisession, workers = ncores)
    withr::defer(future::plan(old_plan), envir = envir)
  } else if (inherits(future::plan(), "sequential")) {
    return(FALSE)
  }
  old_dopar <- doFuture::registerDoFuture()
  withr::defer(foreach::setDoPar(fun = old_dopar$fun, data = old_dopar$data, info = old_dopar$info), envir = envir)
  # Each parallel iteration sets its own seed (caret's resample seeds, seed + fold_i in survival), so doFuture's
  # warning about random numbers does not apply. No size limit on the data sent to the workers, as with doParallel
  withr::local_options(doFuture.rng.onMisuse = "ignore", future.globals.maxSize = Inf, .local_envir = envir)
  TRUE
}

#' Train the models of the custom folds
#'
#' Internal helper of \code{compute_k_fold_CV()}: trains every task (one model on one fold, for one combination of the
#' tunable arguments of the fold function), on the workers of the backend started by \code{parallel_backend()} when
#' \code{parallel} is \code{TRUE}, one task per worker at a time (models with the largest grids first), otherwise one
#' after another. On the workers, xgboost and ranger use one thread each (their results do not depend on the number of
#' threads). Each fit sets its own seed (\code{fit_seed()}), so the results do not depend on the number of workers.
#'
#' @param tasks List of tasks: \code{data} (fold data), \code{fold} (position of the fold, for \code{fit_seed()}) and
#'   \code{name} (model).
#' @param ml_models,grids Models (\code{select_ml_models()}) and their grids.
#' @param covariates,seed As in \code{compute_custom_k_fold_CV()}.
#' @param parallel Logical, from \code{parallel_backend()}.
#'
#' @return A list with the output of \code{compute_custom_k_fold_CV()} for each task, in the order of \code{tasks}.
#'
#' @details \code{future.seed = NULL} leaves the generator of the workers untouched (Mersenne-Twister): each fit sets
#'   its own seed right before it. \code{future.seed = TRUE} would switch the workers to L'Ecuyer-CMRG, which
#'   \code{set.seed()} keeps, and change the result of every model that uses random numbers.
#'
#' @keywords internal
run_models <- function(tasks, ml_models, grids, covariates, seed, parallel) {
  fit_task <- task_fitter(ml_models, grids, covariates, seed, single_thread = parallel)
  if (!parallel) return(lapply(tasks, fit_task))
  first <- order(-vapply(tasks, function(t) nrow(grids[[t$name]]), numeric(1)))
  fits <- vector("list", length(tasks))
  fits[first] <- future.apply::future_lapply(tasks[first], fit_task, future.seed = NULL, future.chunk.size = 1)
  fits
}

#' Function training one task of run_models()
#'
#' Internal helper of \code{run_models()}: the returned function keeps only the models, grids, covariates and seed,
#' so each worker receives the data of its own task and not those of every fold.
#'
#' @inheritParams run_models
#' @param single_thread Logical: one thread for xgboost and ranger.
#'
#' @return A function of one task.
#'
#' @keywords internal
task_fitter <- function(ml_models, grids, covariates, seed, single_thread) {
  force(ml_models); force(grids); force(covariates); force(seed); force(single_thread)
  function(task) {
    ensure_caret() # caret attached on the workers too: its knn model calls knn3() without a namespace
    compute_custom_k_fold_CV(task$data, ml_models[[task$name]]$method, grids[[task$name]], covariates = covariates,
                             seed = seed, fold = task$fold, single_thread = single_thread)
  }
}

#' Ensure the censored package is loaded
#'
#' Internal helper that loads the \pkg{censored} namespace, which registers the
#' "censored regression" engines used by \pkg{parsnip}. Loading the namespace is
#' sufficient; the package does not need to be attached.
#'
#' @return \code{TRUE}, invisibly (called for its side effect: stops if censored is not installed).
#' @keywords internal
ensure_censored <- function() {
  if (!requireNamespace("censored", quietly = TRUE)) {
    stop("Package 'censored' is required for survival tasks. Install it with install.packages('censored').",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Ensure the caret package is attached
#'
#' Internal helper that attaches \pkg{caret} to the search path if it is not already attached.
#' caret's model code is evaluated from the global environment, and the \code{"knn"} model calls
#' \code{knn3()} without a namespace prefix. When caret is only loaded (e.g. \code{pipeML::} calls
#' without \code{library(caret)}), fitting a knn model with \code{trainControl(method = "none")} fails with
#' \code{could not find function "knn3"}.
#'
#' @return \code{TRUE}, invisibly (called for its side effect: attaches caret).
#' @keywords internal
ensure_caret <- function() {
  if (!"package:caret" %in% search()) {
    suppressPackageStartupMessages(attachNamespace("caret"))
  }
  invisible(TRUE)
}

#' caret model definition for xgbTree compatible with xgboost >= 3
#'
#' Internal helper returning a copy of caret's \code{"xgbTree"} model definition that works with every
#' xgboost version. Since xgboost 3, a booster is an ALTREP object to which caret cannot add fields
#' (\code{modelFit$xNames <- ...} fails with "ALTLIST classes must provide a Set_elt method"), passing
#' \code{objective} outside \code{params} is deprecated and \code{ntreelimit} was removed. Here the booster
#' is stored in \code{modelFit$booster}, the objective goes in \code{params} and sub-models are predicted with
#' \code{iterationrange}.
#'
#' @return A caret model definition (list) to pass as \code{method} to \code{caret::train()}.
#'
#' @keywords internal
xgbtree_model <- function() {
  model <- caret::getModelInfo("xgbTree", regex = FALSE)[["xgbTree"]]
  # caret >= 7.1 adds lambda and alpha (with defaults) and requires xgboost >= 3: keep the 7 parameters fitted below,
  # so that $finalModel$tuneValue matches $bestTune with every caret version; this fit works with every xgboost
  tuned <- c("nrounds", "max_depth", "eta", "gamma", "colsample_bytree", "min_child_weight", "subsample")
  model$parameters <- model$parameters[model$parameters$parameter %in% tuned, , drop = FALSE]
  model$defaults <- NULL
  model$check <- NULL
  caret_grid <- model$grid
  model$grid <- function(x, y, len = NULL, search = "grid") {
    grid <- caret_grid(x = x, y = y, len = len, search = search)
    grid[, intersect(tuned, names(grid)), drop = FALSE]
  }
  # caret 6.0.94's loop (one fit per combination, predictions for fewer rounds as submodels) and sort, without plyr
  model$loop <- function(grid) {
    keys <- c("eta", "max_depth", "gamma", "colsample_bytree", "min_child_weight", "subsample")
    id <- do.call(paste, c(grid[keys], sep = "\r"))
    loop <- grid[!duplicated(id), keys, drop = FALSE]
    loop$nrounds <- vapply(id[!duplicated(id)], function(k) max(grid$nrounds[id == k]), numeric(1))
    loop <- loop[do.call(order, unname(as.list(loop[keys]))), , drop = FALSE]
    rownames(loop) <- NULL
    loop_id <- do.call(paste, c(loop[keys], sep = "\r"))
    submodels <- lapply(seq_len(nrow(loop)), function(i) {
      trees <- grid$nrounds[id == loop_id[i]]
      data.frame(nrounds = trees[trees != loop$nrounds[i]])
    })
    list(loop = loop, submodels = submodels)
  }
  model$sort <- function(x) x[order(x$nrounds, x$max_depth, x$eta, x$gamma, x$colsample_bytree, x$min_child_weight), ]

  model$fit <- function(x, y, wts, param, lev, last, classProbs, ...) {
    x <- as.matrix(x)
    params <- list(eta = param$eta, max_depth = param$max_depth, gamma = param$gamma,
                   colsample_bytree = param$colsample_bytree, min_child_weight = param$min_child_weight,
                   subsample = param$subsample)
    if (is.factor(y)) {
      if (length(lev) == 2) {
        y <- ifelse(y == lev[1], 1, 0)
        params$objective <- "binary:logistic"
      } else {
        y <- as.numeric(y) - 1
        params$objective <- "multi:softprob"
        params$num_class <- length(lev)
      }
    } else {
      params$objective <- "reg:squarederror"
    }
    dtrain <- xgboost::xgb.DMatrix(x, label = y, missing = NA)
    if (!is.null(wts)) xgboost::setinfo(dtrain, "weight", wts)
    dots <- list(...)
    params$nthread <- dots$nthread # one thread on parallel workers (run_models())
    dots$nthread <- NULL
    list(booster = do.call(xgboost::xgb.train, c(list(params = params, data = dtrain, nrounds = param$nrounds), dots)))
  }

  # Raw predictions of the first n_trees rounds (all rounds when NULL)
  booster_predict <- function(modelFit, newdata, n_trees = NULL) {
    newdata <- xgboost::xgb.DMatrix(as.matrix(newdata), missing = NA)
    if (is.null(n_trees)) stats::predict(modelFit$booster, newdata)
    else stats::predict(modelFit$booster, newdata, iterationrange = c(1, n_trees + 1))
  }

  as_class <- function(modelFit, p) {
    if (modelFit$problemType != "Classification") return(p)
    lev <- modelFit$obsLevels
    if (length(lev) == 2) return(ifelse(p >= 0.5, lev[1], lev[2]))
    lev[apply(matrix(p, ncol = length(lev), byrow = TRUE), 1, which.max)]
  }

  as_prob <- function(modelFit, p) {
    lev <- modelFit$obsLevels
    p <- if (length(lev) == 2) cbind(p, 1 - p) else matrix(p, ncol = length(lev), byrow = TRUE)
    colnames(p) <- lev
    as.data.frame(p, stringsAsFactors = TRUE)
  }

  with_submodels <- function(modelFit, newdata, submodels, transform) {
    out <- transform(modelFit, booster_predict(modelFit, newdata))
    if (is.null(submodels)) return(out)
    c(list(out), lapply(submodels$nrounds, function(n) transform(modelFit, booster_predict(modelFit, newdata, n))))
  }

  model$predict <- function(modelFit, newdata, submodels = NULL) with_submodels(modelFit, newdata, submodels, as_class)
  model$prob <- function(modelFit, newdata, submodels = NULL) with_submodels(modelFit, newdata, submodels, as_prob)

  model$varImp <- function(object, numTrees = NULL, ...) {
    imp <- as.data.frame(xgboost::xgb.importance(feature_names = object$xNames, model = object$booster))
    overall <- stats::setNames(rep(0, length(object$xNames)), object$xNames)
    overall[as.character(imp$Feature)] <- imp$Gain
    data.frame(Overall = overall, row.names = names(overall))
  }

  model
}

#' caret's spls model, without the features that are constant in the training samples
#'
#' \code{spls::spls()} stops when a column has zero variance, which is common in omics data (genes not expressed in
#' any training sample of a fold). This definition fits caret's \code{"spls"} model on the non-constant columns of
#' its training samples and predicts with the same columns. Only this model is affected: pipeML does not filter
#' the features.
#'
#' @return A caret model definition (list), used by \code{caret_train()} in place of \code{method = "spls"}.
#'
#' @keywords internal
spls_model <- function() {
  model <- caret::getModelInfo("spls", regex = FALSE)[[1]]
  fit <- model$fit
  predict_class <- model$predict
  predict_prob <- model$prob
  model$fit <- function(x, y, wts, param, lev, last, classProbs, ...) {
    keep <- vapply(as.data.frame(x), function(v) length(unique(v)) > 1, logical(1))
    out <- fit(x[, keep, drop = FALSE], y, wts, param, lev, last, classProbs, ...)
    out$pipeml_columns <- colnames(x)[keep]
    out
  }
  model$predict <- function(modelFit, newdata, submodels = NULL) {
    predict_class(modelFit, newdata[, modelFit$pipeml_columns, drop = FALSE], submodels)
  }
  model$prob <- function(modelFit, newdata, submodels = NULL) {
    predict_prob(modelFit, newdata[, modelFit$pipeml_columns, drop = FALSE], submodels)
  }
  model
}

#' Train a caret model, with pipeML's xgbTree and spls definitions
#'
#' Internal wrapper around \code{caret::train()} that replaces \code{method = "xgbTree"} with
#' \code{xgbtree_model()} and \code{method = "spls"} with \code{spls_model()}, and keeps the caret name as the
#' \code{method} of the returned object.
#'
#' @param form Formula (\code{target ~ .}).
#' @param ... Arguments passed to \code{caret::train()}.
#' @param method Character. caret method name.
#' @param covariates Names of the clinical covariate columns of \code{data}. With \code{method = "glmnet"} (LASSO,
#'   RIDGE, GLMNET) they get a penalty factor of 0: they are not shrunk and are always kept, with all the dummy
#'   columns of a categorical covariate together.
#'
#' @return A caret \code{train} object.
#'
#' @keywords internal
caret_train <- function(form, ..., method, covariates = NULL) {
  # The fitted model keeps the formula's environment and reaches unevaluated arguments: without these two lines, each
  # model saved with it the whole frame of the calling function (fold models, fold function and its data; 3.9 GB per
  # held-out cohort in a 14-model LODO)
  environment(form) <- globalenv()
  force(covariates)
  if (identical(method, "glmnet") && length(covariates) > 0) {
    # Columns of glmnet's x: the columns of data without the outcome, in this order
    predictors <- setdiff(colnames(list(...)$data), "target")
    return(caret::train(form, ..., method = method, penalty.factor = as.numeric(!predictors %in% covariates)))
  }
  if (identical(method, "spls")) {
    fit <- caret::train(form, ..., method = spls_model())
    fit$method <- "spls"
    return(fit)
  }
  if (!identical(method, "xgbTree")) return(caret::train(form, ..., method = method))
  fit <- caret::train(form, ..., method = xgbtree_model())
  fit$method <- "xgbTree"
  fit
}

#' Check that the features are numeric
#'
#' Internal check of the training features (before 2026-12-09, \code{preprocess_features()} also removed near-constant
#' and highly correlated features; these filters were removed at the user's request, so the models receive every
#' feature given).
#'
#' @param data A data frame with the features only (no outcome column).
#'
#' @return \code{NULL}, invisibly; stops if a feature is not numeric.
#'
#' @keywords internal
check_numeric_features <- function(data) {
  non_numeric <- names(data)[!vapply(data, is.numeric, logical(1))]
  if (length(non_numeric) > 0) {
    stop("All features must be numeric. Non-numeric features: ", paste(utils::head(non_numeric, 10), collapse = ", "),
         if (length(non_numeric) > 10) paste0(" ... (", length(non_numeric), " in total)"))
  }
  invisible(NULL)
}

# Not used: the final classification model of the custom-fold path (with tunable arguments) is built in
# compute_k_fold_CV() with the bestTune selected by `metric`. This function built it a first time with the bestTune
# selected by Accuracy, and all its outputs were then replaced (see CLAUDE.md, Feature Preprocessing). Kept for reference.


#' Run a fold construction function in a temporary folder
#'
#' Internal helper of \code{compute_k_fold_CV()} and \code{compute_k_fold_CV_survival()} (since 2026-12-07; before,
#' the fold files were written to \code{Results/} in the user's working directory). The fold function is run with
#' the working directory set to a new temporary folder, so the files it saves as \code{Results/fold_<name>.rds}
#' (the contract of fold construction functions, unchanged) are written there and the user's working directory is
#' not touched.
#'
#' If no fold file is found there but new ones appear in \code{Results/} of the user's working directory (a fold
#' function whose parallel workers were started before the call keeps their working directory), those are moved to
#' the temporary folder, with a warning.
#'
#' @param fold_fun The fold construction function.
#' @param args List of its arguments.
#'
#' @return A list with \code{dir} (the temporary folder, to delete when done) and \code{files} (paths of the fold
#'   files).
#'
#' @keywords internal
run_fold_function <- function(fold_fun, args) {
  fold_dir <- tempfile("pipeML_folds_")
  dir.create(file.path(fold_dir, "Results"), recursive = TRUE)
  pattern <- "^fold_.*\\.rds$"
  start <- Sys.time()
  withr::with_dir(fold_dir, do.call(fold_fun, args))
  files <- list.files(file.path(fold_dir, "Results"), pattern = pattern, full.names = TRUE)

  if (length(files) == 0) {
    outside <- list.files("Results", pattern = pattern, full.names = TRUE)
    outside <- outside[file.mtime(outside) >= start - 1]
    if (length(outside) > 0) {
      warning("The fold construction function wrote its fold files to Results/ in the working directory (parallel ",
              "workers started before the call?): they are used and removed. Start the workers inside the function.",
              call. = FALSE)
      file.copy(outside, file.path(fold_dir, "Results"))
      file.remove(outside)
      files <- list.files(file.path(fold_dir, "Results"), pattern = pattern, full.names = TRUE)
    }
  }
  if (length(files) == 0) {
    stop("The fold construction function saved no fold file (Results/fold_<fold name>.rds).\n")
  }
  list(dir = fold_dir, files = files)
}

#' Path of a plot file, creating its folder
#'
#' Internal helper: pipeML writes files only when the user asks for them (\code{output_dir} or
#' \code{output_dir}), and creates \code{output_dir} only then (before 2026-12-07, \code{Results/} was created in the
#' working directory when the package was loaded).
#'
#' @param output_dir Folder of the file.
#' @param name File name.
#'
#' @return The path of the file.
#'
#' @keywords internal
output_file <- function(output_dir, name) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  file.path(output_dir, name)
}

#' Check that per-sample vectors match the rows of the features
#'
#' Internal helper: each vector given (outcome, time, event, cohort) must have one value per row of \code{data}. If a
#' vector has names and \code{data} has row names (not the automatic 1, 2, ... of a data frame), the names must be
#' the same samples in the same order: vectors are matched to the rows by position, so a vector in another order
#' would pair samples with the wrong values.
#'
#' @param data The features (data frame or matrix).
#' @param ... Named vectors to check (\code{NULL} ones are skipped), e.g. \code{target_var = target_var}.
#' @param data_name Name of \code{data} in the error messages.
#'
#' @return \code{NULL}, invisibly; stops with an error otherwise.
#' @keywords internal
check_sample_vectors <- function(data, ..., data_name = "the features") {
  vectors <- list(...)
  has_rownames <- if (is.data.frame(data)) .row_names_info(data) > 0 else !is.null(rownames(data))
  for (name in names(vectors)) {
    x <- vectors[[name]]
    if (is.null(x)) next
    if (length(x) != NROW(data)) {
      stop("`", name, "` must have one value per row of ", data_name, " (", NROW(data), " rows), not ", length(x),
           ".\n", call. = FALSE)
    }
    if (is.null(names(x)) || !has_rownames) next
    if (!setequal(names(x), rownames(data))) {
      stop("The names of `", name, "` are not the samples (row names) of ", data_name, ".\n", call. = FALSE)
    }
    if (!identical(names(x), rownames(data))) {
      stop("`", name, "` is not in the order of the rows of ", data_name, ": reorder it, e.g. `", name,
           "[rownames(", if (data_name == "the features") "features" else "test_data", ")]`.\n", call. = FALSE)
    }
  }
  invisible(NULL)
}
