#' Get default hyperparameter grids for supported survival models
#'
#' This function generates default hyperparameter grids for various survival models
#' compatible with the tidymodels framework. It uses the default parameter ranges
#' from the \pkg{dials} package and produces \code{levels} evenly spaced values
#' within those ranges for each tunable hyperparameter (on the log scale for \code{penalty}). Only arguments that
#' parsnip passes to the engine are tuned. \code{min_n} is capped so that a node of the training part of a fold
#' can still be split, and \code{mtry} at the number of features; values made equal by these caps are kept once.
#'
#' The function supports models such as Cox proportional hazards (regular and penalized),
#' parametric survival regression, decision trees, bagging and oblique random forests.
#' For models without tunable parameters (Cox proportional hazards and the AFT model),
#' the function returns \code{NULL}.
#'
#' @param model_name Character string specifying the model name.
#'   Supported options include:
#'   \itemize{
#'     \item \code{"cox_ph_survival"} - Classic Cox proportional hazards model
#'     \item \code{"proportional_hazards_glmnet"} - Penalized Cox (LASSO / Elastic Net)
#'     \item \code{"survreg_flexsurv"} - Parametric accelerated failure time (AFT)
#'     \item \code{"decision_tree_partykit"} - Single survival tree
#'     \item \code{"bag_tree_rpart"} - Bagged CART survival trees
#'     \item \code{"rand_forest_aorsf"} - Oblique random survival forest
#'   }
#' @param train_x Optional data frame or matrix of training predictors (features only).
#'   Its number of columns gives the range of \code{mtry} (number of features sampled at each split of the
#'   forest): without \code{train_x}, the forest grid have no \code{mtry} and the engine's default is used.
#'   Its number of rows, with \code{v}, caps \code{min_n} of the tree and the forest; without it, \code{min_n} is
#'   not capped.
#' @param levels Integer specifying how many values to generate per hyperparameter.
#'   Defaults to \code{5}. Must be at least 2.
#' @param v Integer. Number of folds for K-fold cross-validation (default = 5), used to cap \code{min_n}
#'   to the size of the training part of a fold.
#' @param n_samples Optional number of training samples used to cap \code{min_n}, instead of the number of rows of
#'   \code{train_x} (with custom features, \code{train_x} is the training part of a fold).
#'
#' @return A named list with one numeric vector of values per tuned argument (the grid is all their
#'   combinations), or \code{NULL} for models without tunable hyperparameters:
#'   \itemize{
#'     \item \code{"proportional_hazards_glmnet"}: \code{penalty}, \code{mixture}.
#'     \item \code{"decision_tree_partykit"}: \code{tree_depth}, \code{min_n}.
#'     \item \code{"bag_tree_rpart"}: \code{trees}, the number of bagged trees (25 to 100). It is passed to the
#'       engine as \code{nbagg} (\code{ipred::bagging()}) by \code{compute_ml_survival()}.
#'     \item \code{"rand_forest_aorsf"}: \code{trees}, \code{min_n}, \code{mtry}.
#'   }
#'
#' @details
#' The helper function \code{vs()} internally calls \code{dials::value_seq()}
#' to generate evenly spaced sequences of parameter values across their default ranges.
#' For data-dependent parameters (like \code{mtry}), \code{dials::finalize()}
#' is used to compute appropriate limits based on \code{train_x}.
#'
#' @keywords internal
get_default_hyperparams <- function(model_name, train_x = NULL, levels = 5, v = 5, n_samples = NULL) {
  stopifnot(levels >= 2)

  # --- helpers -----------------------------------------------------------
  vs <- function(param) dials::value_seq(param, n = levels)  # evenly spaced across default range
  p  <- if (!is.null(train_x)) ncol(train_x) else NA_integer_ #number of columns (features)
  n_total <- if (!is.null(n_samples)) n_samples else if (!is.null(train_x)) nrow(train_x) else NA_integer_ #number of rows (samples)
  max_leaf <- if (!is.na(n_total)) floor(floor(n_total * (v - 1)/v) / 2) - 1 else NA_integer_

  # --- model-specific parameter grids -----------------------------------
  if (model_name == "cox_ph_survival") {
    return(NULL)

  } else if (model_name == "proportional_hazards_glmnet") {
    return(list(
      penalty = vs(dials::penalty()),
      mixture = vs(dials::mixture())
    ))

  } else if (model_name == "survreg_flexsurv") {
    return(NULL)

  } else if (model_name == "decision_tree_partykit") {
    # No cost_complexity: parsnip passes only tree_depth (maxdepth) and min_n (minsplit) to partykit, so its
    # values gave identical trees
    vals <- list(
      tree_depth      = vs(dials::tree_depth()),
      min_n           = vs(dials::min_n())
    )
    # Capping at the fold maximum can make several values equal (small data): keep each value once,
    # otherwise identical configurations are trained several times and bestTune matches several of them
    if (!is.na(max_leaf)) vals$min_n <- unique(pmin(vals$min_n, max_leaf))
    return(vals)

  } else if (model_name == "bag_tree_rpart") {
    # Number of bagged trees, from 25 (ipred::bagging() default) to 100. compute_ml_survival() passes it to the
    # engine as nbagg: bag_tree() has no argument for it
    return(list(
      trees = vs(dials::trees(range = c(25L, 100L)))
    ))

  } else if (model_name == "rand_forest_aorsf") {
    min_n_vals <- as.numeric(vs(dials::min_n()))
    # Cap at fold maximum
    if (!is.na(max_leaf)) min_n_vals <- unique(pmin(min_n_vals, max_leaf)) # unique: capping can create duplicates

    vals <- list(
      trees = as.numeric(vs(dials::trees())),
      min_n = min_n_vals
    )

    # mtry sequence: its range depends on the number of features, so it needs train_x (without it, the engine's
    # default mtry is used)
    if (!is.na(p)) vals$mtry <- unique(pmin(as.numeric(vs(dials::finalize(dials::mtry(), train_x))), p))
    return(vals)

  } else {
    stop("Unsupported model name: ", model_name)
  }
}

#' Train and Evaluate a Survival Model (Internal)
#'
#' This internal function trains and evaluates a survival model using the **tidymodels**
#' framework. It supports Cox, penalized Cox, AFT, conditional inference tree, bagged trees and oblique random
#' survival forest models.
#'
#' The function standardizes predictions across different engines and evaluates model
#' performance using the Concordance Index (C-index). Risk scores are aligned such that
#' higher values indicate higher risk.
#'
#' @param df_train A data frame containing training data including survival time,
#'   event indicator, and predictors.
#' @param df_test Optional data frame for testing. Must contain the same columns as `df_train`.
#' @param outcome_col Character. Name of the survival time column.
#' @param event_col Character. Name of the event indicator column (1 = event occurred, 0 = censored).
#' @param model Character. The type of survival model to train. Options:
#'   \itemize{
#'     \item `"cox_ph_survival"` - Cox proportional hazards model
#'     \item `"proportional_hazards_glmnet"` - Penalized Cox (LASSO/Elastic Net)
#'     \item `"survreg_flexsurv"` - Parametric AFT model
#'     \item `"rand_forest_aorsf"` - Oblique random survival forest
#'     \item `"decision_tree_partykit"` - Single survival tree
#'     \item `"bag_tree_rpart"` - Bagged survival trees
#'   }
#' @param models_hyperparameters List with one element: the hyperparameter values to apply.
#'   Example: `list(list(trees = 500, min_n = 10))`. Use `list(NULL)` for the engine defaults.
#' @param return_model Logical. If `TRUE`, returns the fitted model along with predictions.
#'   Default is `FALSE`.
#' @param covariates Optional names of covariate columns, not penalized by the elastic-net Cox model
#'   (`penalty.factor = 0`, as LASSO, RIDGE and GLMNET in classification).
#'
#' @return If `df_test` is provided:
#'   - A tibble with columns `predictions` (predicted risk scores) and `c_index` (Concordance Index).
#'   - If `return_model = TRUE`, a list with elements:
#'     - `Model` - fitted tidymodels workflow
#'     - `Metrics` - tibble with `predictions` and `c_index`.
#' If `df_test` is `NULL`, the function returns only the fitted model object.
#' If the model cannot be fitted, an object of class `"pipeML_fit_error"` (a list with the model name and the
#' error message) is returned instead.
#'
#' @details
#' The function uses the **parsnip** interface to define and fit survival models.
#' Workflow:
#' \enumerate{
#'   \item Create model specification (`parsnip::model_spec`) based on `model` type.
#'   \item Apply optional hyperparameters via `parsnip::set_args()`.
#'   \item Construct survival formula: `survival::Surv(time, event) ~ .`.
#'   \item Fit model using `parsnip::fit()` on `df_train`.
#'   \item Evaluate performance using `predict_and_evaluate_survival()` (C-index).
#' }
#' @importFrom parsnip tune
#' @seealso [predict_and_evaluate_survival()]
#' @keywords internal
compute_ml_survival <- function(df_train, df_test = NULL,
                                outcome_col, event_col,
                                model, models_hyperparameters, return_model = FALSE, covariates = NULL){
  ensure_censored()

  # ---------------------------------------------------------------------------
  # Define the model specification based on the chosen model
  # ---------------------------------------------------------------------------
  # Each model is created using the {parsnip} unified syntax.
  # Mode is always set to "censored regression" for survival analysis.
  # The engine determines the computational backend:
  #   - "survival" -> Classical Cox or AFT
  #   - "glmnet"   -> Penalized regression (LASSO/Elastic Net)
  #   - "partykit" -> Tree-based survival (ctree)
  #   - "aorsf"    -> Oblique random survival forest
  #   - "rpart"    -> Bagged CART trees
  #
  if (model == "cox_ph_survival") {
    # Cox proportional hazards (no tunable parameters)
    model_spec <- parsnip::proportional_hazards(
      mode = "censored regression",
      engine = "survival"
    )

  } else if (model == "proportional_hazards_glmnet") {
    # Penalized Cox (elastic net): tune penalty (lambda) and mixture (alpha)
    model_spec <- parsnip::proportional_hazards(
      penalty = tune(),
      mixture = tune(),
      mode = "censored regression",
      engine = "glmnet"
    )

  } else if (model == "survreg_flexsurv") {
    # Parametric AFT model
    model_spec <- parsnip::survival_reg(
      mode = "censored regression",
      engine = "flexsurv"
    )

  } else if (model == "rand_forest_aorsf") {
    # Oblique random survival forest (efficient implementation)
    model_spec <- parsnip::rand_forest(
      trees = tune(),
      mode = "censored regression",
      engine = "aorsf"
    )

  } else if (model == "decision_tree_partykit") {
    # Single survival decision tree
    model_spec <- parsnip::decision_tree(
      mode = "censored regression",
      engine = "partykit"
    )

  } else if (model == "bag_tree_rpart") {
    # Bagged CART-based survival trees
    model_spec <- parsnip::bag_tree(
      mode = "censored regression",
      engine = "rpart"
    )

  } else {
    # Unsupported model name
    stop("Unsupported model: ", model)
  }


  # ---------------------------------------------------------------------------
  # Apply user-defined hyperparameters (if provided)
  # ---------------------------------------------------------------------------
  # Hyperparameters are applied dynamically using do.call() and set_args(),
  # allowing flexible argument passing from a parameter grid.
  #
  # Example:
  #   models_hyperparameters = list(list(trees = 500, min_n = 10))
  #
  # Models without hyperparameters (cox_ph_survival, survreg_flexsurv) have an empty bestTune:
  # set_args() fails when called with no arguments, so it is only called when there is something to set
  # Bagged trees: the number of bags is ipred::bagging()'s nbagg, an engine argument (bag_tree() has no argument
  # for it, and set_args(trees = ) is silently ignored)
  if (model == "bag_tree_rpart" && !is.null(models_hyperparameters) && !is.null(models_hyperparameters[[1]]$trees)) {
    n_bags <- as.integer(models_hyperparameters[[1]]$trees)
    model_spec <- parsnip::set_engine(model_spec, "rpart", nbagg = !!n_bags)
    models_hyperparameters[[1]]$trees <- NULL
  }

  # Covariates are not penalized by the elastic-net Cox model (glmnet's x has the predictors in the order of df_train)
  if (model == "proportional_hazards_glmnet" && length(covariates) > 0) {
    predictors <- setdiff(colnames(df_train), c(outcome_col, event_col))
    penalty_factor <- as.numeric(!predictors %in% covariates)
    model_spec <- parsnip::set_engine(model_spec, "glmnet", penalty.factor = !!penalty_factor)
  }

  if (!is.null(models_hyperparameters) && length(models_hyperparameters[[1]]) > 0) {
    model_spec <- do.call(
      parsnip::set_args,
      c(list(object = model_spec), models_hyperparameters[[1]])
    )
  }

  # ---------------------------------------------------------------------------
  # Define workflow and fit the model
  # ---------------------------------------------------------------------------
  # Combine the model and survival formula into a workflow.
  # Formula format: Surv(time, event) ~ predictors
  # Ensures compatibility with survival engines during fitting.
  #
  formula_model <- stats::as.formula(
    paste0("survival::Surv(", outcome_col, ", ", event_col, ") ~ .")
  )

  wf <- workflows::workflow() %>%
    workflows::add_model(model_spec) %>%
    workflows::add_formula(formula_model)

  # Fit model on training data. A failed fit returns its error message (class "pipeML_fit_error"), so that
  # callers can report it: cross-validation excludes the configurations involved, the final fit stops
  fitted <- tryCatch(
    parsnip::fit(wf, data = df_train),
    error = function(e) structure(list(model = model, error = conditionMessage(e)), class = "pipeML_fit_error")
  )

  if (inherits(fitted, "pipeML_fit_error")) {
    return(fitted)
  }

  # ---------------------------------------------------------------------------
  # Evaluate performance on test data (if given)
  # ---------------------------------------------------------------------------
  # Uses predict_and_evaluate_survival() to compute the Concordance Index (C-index),
  # which measures the model's ability to correctly rank survival outcomes.
  #
  if(!is.null(df_test)){ ## Return train model + predictions
    prediction = predict_and_evaluate_survival(fitted, df_test, outcome_col, event_col, ci = FALSE) # only the C-index is used
    preds = as.numeric(unlist(prediction$preds))
    metric_val = prediction$c_index
    if(return_model){
      res = list(Model = fitted, Metrics = tibble::tibble(predictions = preds, c_index = metric_val))
    }else{
      res = tibble::tibble(predictions = preds, c_index = metric_val)
    }
  }else{ ## Only return train model
    res = fitted
  }


  return(res)
}



#' Survival models available in pipeML
#'
#' Internal helper: the survival models trained by \code{train_models()}, in their training order, with the packages
#' their engine needs. \code{select_survival_models()} checks the names given in \code{methods} and the packages.
#'
#' @param methods Character vector of model names, or \code{NULL} for all of them.
#' @param tune_grids Named list of grids (data frames); their names must be models of \code{methods}.
#'
#' @return \code{survival_model_registry()}: a named list (model name -> packages). \code{select_survival_models()}:
#'   the names of the models to train. With \code{methods = NULL}, models whose packages are missing are skipped with a
#'   warning; a model named in \code{methods} whose packages are missing stops with an error.
#'
#' @keywords internal
survival_model_registry <- function() {
  list(cox_ph_survival = "survival",
       proportional_hazards_glmnet = "glmnet",
       survreg_flexsurv = "flexsurv",
       decision_tree_partykit = "partykit",
       bag_tree_rpart = c("rpart", "ipred"),
       rand_forest_aorsf = "aorsf")
}

#' @rdname survival_model_registry
#' @keywords internal
select_survival_models <- function(methods = NULL, tune_grids = NULL) {
  registry <- survival_model_registry()
  unknown <- setdiff(c(methods, names(tune_grids)), names(registry))
  if (length(unknown) > 0) {
    stop("Unknown survival model(s): ", paste(unknown, collapse = ", "), ". Available: ",
         paste(names(registry), collapse = ", "), ".\n")
  }
  if (!is.null(tune_grids) && (is.null(names(tune_grids)) || !all(vapply(tune_grids, is.data.frame, logical(1))))) {
    stop("`tune_grids` must be a named list of data frames.\n")
  }
  models <- if (is.null(methods)) names(registry) else names(registry)[names(registry) %in% methods]
  installed <- vapply(models, function(m) all(vapply(registry[[m]], requireNamespace, logical(1), quietly = TRUE)),
                      logical(1))
  if (!all(installed)) {
    missing <- paste0(models[!installed], " (", vapply(registry[models[!installed]], paste, character(1), collapse = ", "),
                      ")", collapse = "; ")
    if (!is.null(methods)) stop("Install the packages of these survival models: ", missing, ".\n")
    warning("Survival models skipped because their packages are not installed: ", missing, ".", call. = FALSE)
    models <- models[installed]
  }
  models
}

#' Hyperparameter grid of a survival model
#'
#' Internal helper of \code{compute_k_fold_CV_survival()}: the grid given in \code{tune_grids}, the default grid
#' (\code{get_default_hyperparams()}, all combinations) or, with \code{search = "random"}, \code{tune_length}
#' combinations drawn at random from a finer grid of the same ranges (20 values per hyperparameter).
#'
#' @param model Model name.
#' @param train_x Training features (sizes \code{mtry}).
#' @param v Number of folds (caps \code{min_n}).
#' @param n_samples Number of training samples (caps \code{min_n}).
#' @param search \code{"grid"} or \code{"random"}.
#' @param tune_length Number of random combinations.
#' @param tune_grids Named list of user grids.
#'
#' @return A data frame (one row per combination), or \code{NULL} for a model without hyperparameters.
#'
#' @keywords internal
survival_grid <- function(model, train_x, v, n_samples = nrow(train_x), search = "grid", tune_length = 10,
                          tune_grids = NULL) {
  if (!is.null(tune_grids[[model]])) return(as.data.frame(tune_grids[[model]]))
  values <- get_default_hyperparams(model, train_x = train_x, levels = if (search == "random") 20 else 5, v = v,
                                    n_samples = n_samples)
  if (is.null(values)) return(NULL)
  grid <- as.data.frame(tidyr::expand_grid(!!!values))
  if (search == "random") grid <- grid[sort(sample(nrow(grid), min(tune_length, nrow(grid)))), , drop = FALSE]
  rownames(grid) <- NULL
  grid
}

#' Evaluate every hyperparameter combination of a survival model on one fold
#'
#' Internal helper of \code{compute_k_fold_CV_survival()}: fits the model with each combination of \code{grid} on
#' \code{train} and computes the C-index on \code{test}.
#'
#' @param train,test Training and held-out data (features plus \code{time} and \code{event}).
#' @param row_index Row of each held-out sample in the training data of \code{train_models()}.
#' @param method Model name.
#' @param grid Hyperparameter grid (\code{survival_grid()}), or \code{NULL}.
#' @param resample Fold name.
#' @param params Optional one-row data frame with the values of the tunable arguments of the fold function.
#' @param covariates Covariate columns (not penalized by the elastic-net Cox model).
#'
#' @return A data frame with one row per held-out sample and combination (\code{predictions}: risk score,
#'   \code{model}, \code{Resample}, \code{rowIndex}, the hyperparameters, \code{c_index}), or one row with
#'   \code{fit_error} for a failed fit.
#'
#' @keywords internal
evaluate_survival_configs <- function(train, test, row_index, method, grid, resample, params = NULL,
                                      covariates = NULL) {
  if (is.null(grid)) grid <- data.frame(row.names = 1) # a single configuration, without hyperparameters
  if (is.null(params)) params <- data.frame(row.names = 1)
  purrr::map_dfr(seq_len(nrow(grid)), function(g) {
    hp <- grid[g, , drop = FALSE]
    trained <- compute_ml_survival(df_train = train, df_test = test, outcome_col = "time", event_col = "event",
                                   model = method, models_hyperparameters = if (ncol(hp) == 0) NULL else list(hp),
                                   covariates = covariates)
    # Failed fit: one row with the error message (reported and excluded by aggregate_results())
    # Hyperparameters and tunable arguments as constant columns (one value each)
    add_values <- function(out) {
      for (nm in c(names(hp), names(params))) out[[nm]] <- if (nm %in% names(hp)) hp[[nm]] else params[[nm]]
      out
    }
    if (inherits(trained, "pipeML_fit_error")) {
      return(add_values(tibble::tibble(model = method, Resample = resample, fit_error = trained$error)))
    }
    out <- add_values(tibble::tibble(predictions = trained$predictions, model = method, Resample = resample,
                                     rowIndex = row_index))
    out$c_index <- trained$c_index
    out
  })
}

#' Repeated K-fold Cross-Validation for Survival Models (Internal)
#'
#' Performs repeated k-fold (or leave-one-cohort-out) cross-validation with hyperparameter tuning of the survival
#' models, using the **tidymodels** ecosystem, then trains every model on all training samples with its tuned
#' hyperparameters and selects the one with the best cross-validation C-index.
#'
#' @param df_features Data frame of predictor variables (features). With `LODO = TRUE` or
#'   `inner_cv = "leave_one_cohort_out"`, it also contains the cohort column named by `batch_id`.
#' @param df_outcome Data frame of survival outcomes (time and event columns).
#' @param outcome_col,event_col Names of the time and event columns: must be `"time"` and `"event"`.
#' @param k_folds Integer. Number of folds for K-fold CV.
#' @param n_rep Integer. Number of repeated CV iterations.
#' @param ncores Integer. Number of CPU cores: the folds of each model run in parallel. `NULL` or 1: the plan set
#'   with `future::plan()` (sequential if none).
#' @param return Logical. Whether to save the plot of the cross-validation C-index in `output_dir`.
#' @param LODO Logical. If `TRUE`, the folds are stratified by cohort (`batch_id`) and event.
#' @param batch_id Character. Name of the column of `df_features` with the cohort. It is removed after the folds are
#'   built, so the cohort is not a predictor.
#' @param fold_construction_fun,fold_construction_args_fixed,fold_construction_args_tunable Optional fold
#'   construction function and its arguments (see the `custom_features` argument of [train_models()]). It receives
#'   `data` (the features plus the `time` and `event` columns), `folds` and `bestune`.
#' @param output_dir Character. Folder of the C-index plot saved with `return = TRUE`.
#' @param inner_cv `"kfold"` or `"leave_one_cohort_out"` (one fold per cohort of `batch_id`).
#' @param methods,tune_grids Models to train and grids replacing their default ones (see
#'   [select_survival_models()]).
#' @param stacking Logical. Add a stacked ensemble of the models (`"STACK"`, see [build_stacked_survival()]).
#' @param search,tune_length Grid or random search (see [survival_grid()]).
#' @param covariates Covariate columns, not penalized by the elastic-net Cox model.
#'
#' @return A named list containing:
#' \describe{
#'   \item{`Model`}{The selected model: a list with the same element names as a caret model of classification:
#'     the cross-validation results (`results`: one row per configuration; `pred`: out-of-fold predictions;
#'     `resample`: C-index of the selected configuration in each resample), the selected hyperparameters
#'     (`bestTune`), the workflow fitted on all training samples (`finalModel`) and its training data
#'     (`trainingData`: features plus `time` and `event`).}
#'   \item{`ML_Models`}{All survival models (same structure), each trained on all training samples. Models without
#'     any configuration fitted and evaluated in every fold, or whose final fit failed, are excluded.}
#'   \item{`CV_metrics`}{One row per model (`model`, `Mean_CINDEX`, `SD_CINDEX`: mean and SD of the C-index across
#'     resamples), best first.}
#'   \item{`Custom_output`}{Only with `fold_construction_fun`: the custom output of the selected model, plus the
#'     selected feature parameters in `Parameters`.}
#'   \item{`Custom_output_per_model`}{Only with tunable arguments: the custom output of each model.}
#' }
#'
#' @details
#' Each model is evaluated on every fold, the folds of a model running in parallel. The per-fold seeds are drawn
#' from the random number state of the session, so the results do not depend on `ncores`. A configuration with a
#' failed fit or an `NA` C-index in a fold is excluded ([aggregate_results()]). With `fold_construction_fun`, the
#' features of all training samples are built once per combination of the tunable arguments selected by the models.
#'
#' @seealso [compute_ml_survival()], [get_default_hyperparams()], [aggregate_results()]
#' @keywords internal
compute_k_fold_CV_survival <- function(df_features, df_outcome, outcome_col, event_col, k_folds, n_rep, ncores, return = FALSE,
                                       LODO = FALSE, batch_id = NULL, fold_construction_fun = NULL,
                                       fold_construction_args_fixed = NULL,
                                       fold_construction_args_tunable = NULL,
                                       output_dir = "Results", inner_cv = "kfold",
                                       methods = NULL, tune_grids = NULL, stacking = FALSE, search = "grid",
                                       tune_length = 10, covariates = NULL){
  ensure_censored()

  # Models to train, selected before the folds are drawn (loading their packages must not change the random numbers)
  model_list <- select_survival_models(methods, tune_grids)
  if (stacking && !requireNamespace("glmnet", quietly = TRUE)) {
    stop("`stacking = TRUE` needs the glmnet package: install.packages(\"glmnet\").\n")
  }

  # Base of the seeds of the folds and of the final training, drawn from the random number state of the session
  # (set.seed() is left to the user): results do not depend on ncores
  seed <- sample.int(1e8, 1)

  # Features and outcomes in one table
  df_all <- df_features %>%
    dplyr::bind_cols(df_outcome) ## df with time and event columns

  # ---------------------------------------------------------------------------
  # Cross-validation folds: one per cohort (leave-one-cohort-out), or repeated k-fold stratified by event (and by
  # cohort with LODO), named "Fold1.Rep1", ..., "FoldK.RepN" as in classification
  # ---------------------------------------------------------------------------
  if (inner_cv == "leave_one_cohort_out") {
    multifolds <- construct_leave_one_cohort_out_folds(df_all, batch_id, event_col)
  } else {
    if (isTRUE(LODO)) {
      if (is.null(batch_id) || !batch_id %in% names(df_all)) {
        stop("When LODO = TRUE, you must provide 'batch_id' as a column name in df_all.")
      }
      # Composite stratification variable: cohort x event
      df_all <- df_all %>%
        dplyr::mutate(strata = interaction(.data[[batch_id]], .data[[event_col]], drop = TRUE))
      folds <- rsample::vfold_cv(df_all, v = k_folds, repeats = n_rep, strata = "strata")
    } else {
      cat("Creating stratified v-fold CV (stratified by event rate only)\n")
      folds <- rsample::vfold_cv(df_all, v = k_folds, repeats = n_rep, strata = all_of(event_col))
    }
    # rsample only sets id2 when repeats > 1 (id = "RepeatR", id2 = "FoldK"); otherwise id = "FoldK"
    fold_num <- as.integer(gsub("\\D", "", if ("id2" %in% names(folds)) folds$id2 else folds$id))
    rep_num  <- if ("id2" %in% names(folds)) as.integer(gsub("\\D", "", folds$id)) else rep(1L, nrow(folds))
    multifolds <- purrr::map(seq_len(nrow(folds)), ~ folds$splits[[.x]]$in_id) %>%
      purrr::set_names(paste0("Fold", fold_num, ".Rep", rep_num))
  }

  # The cohort label (batch_id) and the "strata" helper are only used to build the folds: they are not predictors
  df_all <- df_all[, setdiff(colnames(df_all), c(batch_id, "strata")), drop = FALSE]
  df_features <- df_features[, setdiff(colnames(df_features), batch_id), drop = FALSE]

  # ---------------------------------------------------------------------------
  # Folds to evaluate: row indices (standard path), or the tables built by the fold construction function, one per
  # fold and combination of its tunable arguments (custom path)
  # ---------------------------------------------------------------------------
  if (is.null(fold_construction_fun)) {
    check_numeric_features(df_features)
    tasks <- lapply(names(multifolds), function(name) {
      list(name = name, train_idx = multifolds[[name]], test_idx = setdiff(seq_len(nrow(df_all)), multifolds[[name]]))
    })
    grid_data <- df_features
  } else {
    # The fold function runs in a temporary folder (see run_fold_function()). It receives the features with the
    # outcome ("time" and "event" columns) and must remove them before building features
    fold_run <- run_fold_function(fold_construction_fun, c(list(data = df_all, folds = multifolds),
                                                           fold_construction_args_fixed, fold_construction_args_tunable))
    on.exit(unlink(fold_run$dir, recursive = TRUE), add = TRUE)
    tasks <- list()
    for (f in fold_run$files) {
      result <- readRDS(f)
      # Fold name from the file name ("fold_<name>.rds"); with tunable arguments a file holds one fold per combination
      name <- sub("^fold_(.*)\\.rds$", "\\1", basename(f))
      for (r in if (!is.null(result$train_data)) list(result) else result) {
        tasks[[length(tasks) + 1]] <- list(name = name, train = r$train_data,
                                           test = r$test_data[, intersect(colnames(r$test_data), colnames(r$train_data)), drop = FALSE],
                                           test_idx = r$rowIndex, params = r$params)
      }
    }
    unlink(fold_run$dir, recursive = TRUE)
    # Fold table with the fewest features built by the custom function: it sizes the mtry grid of the forest, so the
    # grid is the same in all folds and valid in all of them
    grid_data <- NULL
    for (task in tasks) if (is.null(grid_data) || ncol(task$train) < ncol(grid_data)) grid_data <- task$train
    grid_data <- grid_data[, setdiff(colnames(grid_data), c(outcome_col, event_col)), drop = FALSE]
  }

  # Hyperparameter grids, drawn once (random search) so that they are the same in every fold
  model_grids <- lapply(stats::setNames(model_list, model_list), survival_grid, train_x = grid_data, v = k_folds,
                        n_samples = nrow(df_all), search = search, tune_length = tune_length, tune_grids = tune_grids)

  # ---------------------------------------------------------------------------
  # Cross-validation: the models one after the other, the folds of each model in parallel with
  # ncores > 1 or a future::plan() set by the user. The workers are released also on error
  # ---------------------------------------------------------------------------
  use_parallel <- parallel_backend(ncores)
  # Local copies of the internal functions used in the loop: future workers only see the exported functions of
  # pipeML, and send local variables (not the functions of a package) to the workers
  compute_ml_survival <- compute_ml_survival
  evaluate_survival_configs <- evaluate_survival_configs
  `%run_folds%` <- if (use_parallel) foreach::`%dopar%` else foreach::`%do%`

  results <- list()
  for (mi in seq_along(model_list)) {
    method <- model_list[mi]
    cat("Running", method, "\n")
    grid <- model_grids[[method]]
    results[[method]] <- foreach::foreach(task_i = seq_along(tasks), .packages = c("dplyr", "pipeML", "censored")) %run_folds% {
      withr::local_seed(seed + 1000L * mi + task_i)
      task <- tasks[[task_i]]
      # [[ ]], not $: task$train would partially match task$train_idx
      train <- if (is.null(task[["train"]])) df_all[task$train_idx, , drop = FALSE] else task[["train"]]
      test <- if (is.null(task[["test"]])) df_all[task$test_idx, , drop = FALSE] else task[["test"]]
      evaluate_survival_configs(train, test, task$test_idx, method, grid, task$name, task$params, covariates)
    }
  }

  # Results per fold and model, as aggregate_results() reads them
  all_loaded <- lapply(seq_along(tasks), function(t) lapply(model_list, function(m) results[[m]][[t]]))
  models <- lapply(aggregate_results(all_loaded, task = "survival"), survival_model_fields)
  names(models) <- model_list

  ## Sanity check (each configuration must be evaluated in all resamples)
  for (m in model_list) {
    if (is.null(models[[m]])) next # model excluded (no configuration could be fitted)
    hp_cols_all <- setdiff(colnames(models[[m]]$results), c("Mean_CINDEX", "SD_CINDEX"))
    x <- models[[m]][["pred"]] %>%
      dplyr::distinct(Resample, dplyr::across(all_of(hp_cols_all))) %>%
      dplyr::count(dplyr::across(all_of(hp_cols_all)), name = "n_resamples")
    if (any(x$n_resamples != length(unique(models[[m]][["pred"]]$Resample)))) {
      stop("Inconsistent number of resamples detected for parameter configuration\n", paste0(hp_cols_all, collapse = " "))
    }
  }

  # ---------------------------------------------------------------------------
  # Final models: every model trained on all training samples with its tuned hyperparameters (with custom features,
  # on the features built once on all training samples for each combination of the tunable arguments). Seeded, so
  # that the final models do not depend on ncores
  # ---------------------------------------------------------------------------
  withr::local_seed(seed)
  param_names <- names(fold_construction_args_tunable)
  final_features <- list()
  custom_outputs <- list()
  for (m in model_list) {
    if (is.null(models[[m]])) next
    best <- as.data.frame(models[[m]]$bestTune)
    hp <- best[setdiff(names(best), param_names)]
    training_set <- df_all
    if (!is.null(fold_construction_fun)) {
      params <- best[intersect(names(best), param_names)]
      key <- if (ncol(params) == 0) "fixed" else paste(names(params), unlist(params), sep = "=", collapse = ";")
      if (is.null(final_features[[key]])) {
        cat("\nBuilding the features of all training samples", if (key != "fixed") paste0("(", key, ")"), "\n")
        final_features[[key]] <- do.call(fold_construction_fun,
                                         c(list(data = df_all, bestune = best), fold_construction_args_fixed))
      }
      training_set <- final_features[[key]][[1]]
      custom_outputs[[m]] <- c(final_features[[key]][[2]], list(Parameters = final_features[[key]][[3]]))
      if (ncol(params) > 0) models[[m]]$Feature_parameters <- params
    }
    fitted <- compute_ml_survival(df_train = training_set, outcome_col = "time", event_col = "event", model = m,
                                  models_hyperparameters = if (ncol(hp) == 0) NULL else list(hp),
                                  covariates = covariates)
    if (inherits(fitted, "pipeML_fit_error")) {
      warning("Model ", m, " could not be fitted on all training samples and is excluded: ", fitted$error, call. = FALSE)
      models[m] <- list(NULL)
      next
    }
    models[[m]]$model <- m
    models[[m]]$bestTune <- tibble::as_tibble(hp) # model hyperparameters only, as in classification
    models[[m]]$finalModel <- fitted
    models[[m]]$trainingData <- training_set # features + time + event, for SHAP and the predictions
  }
  models <- Filter(Negate(is.null), models)
  if (length(models) == 0) stop("No survival model could be fitted and evaluated (see the messages and warnings above).")

  # Stacked ensemble of the models, trained on their out-of-fold predictions
  if (stacking) {
    stack <- build_stacked_survival(models, df_all[c("time", "event")],
                                    tunable = !is.null(fold_construction_args_tunable))
    if (!is.null(stack)) {
      models$STACK <- stack
      if (!is.null(fold_construction_fun)) custom_outputs$STACK <- custom_outputs[[names(models)[1]]]
    }
  }

  # Selected model: best cross-validation C-index
  metrics <- compute_cv_CINDEX(models, plot_results = return, output_dir = output_dir)
  top_model <- metrics[["Top_model"]]
  cat("Best ML model found: ", top_model, "\n")
  cat("Returning model trained\n")

  output <- list(Model = models[[top_model]], ML_Models = models, CV_metrics = as.data.frame(metrics$CINDEX_summary))
  if (!is.null(fold_construction_fun)) {
    output$Custom_output <- custom_outputs[[top_model]]
    if (!is.null(fold_construction_args_tunable)) output$Custom_output_per_model <- custom_outputs
  }
  output
}

#' Element names of a survival model
#'
#' Internal helper: renames the cross-validation results of a survival model (output of \code{aggregate_results()})
#' as in a caret model of classification: \code{pred} (out-of-fold predictions), \code{results} (one row per
#' configuration), \code{bestTune} and \code{resample} (C-index of the selected configuration in each resample,
#' one row per resample, columns \code{CINDEX} and \code{Resample}).
#'
#' @param x One element of the output of \code{aggregate_results(task = "survival")}, or \code{NULL}.
#'
#' @return A list, or \code{NULL}.
#'
#' @keywords internal
survival_model_fields <- function(x) {
  if (is.null(x)) return(NULL)
  r <- dplyr::distinct(as.data.frame(x$Resample_matrix), Resample, c_index)
  # Same column names as classification: risk (out-of-fold risk score), Mean_CINDEX and SD_CINDEX; the C-index of
  # each resample is in `resample`, the model name in `$model`
  pred <- dplyr::rename(x$Prediction_folds, risk = predictions)
  pred <- pred[setdiff(names(pred), c("c_index", "model"))]
  results <- dplyr::rename(x$Results_folds, Mean_CINDEX = c_index_mean, SD_CINDEX = c_index_sd)
  list(pred = pred, results = results, bestTune = x$bestTune,
       resample = data.frame(CINDEX = r$c_index, Resample = r$Resample))
}
