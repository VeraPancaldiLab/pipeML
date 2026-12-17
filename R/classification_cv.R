#' Perform repeated stratified k-fold cross-validation for model training and tuning
#'
#' Internal function that performs repeated stratified k-fold cross-validation
#' to train and tune hyperparameters across multiple machine learning models.
#' Hyperparameters are tuned and the best model is selected with the
#' user-specified metric (AUROC or AUPRC).
#'
#' @param train_data A data frame containing predictor variables and a column
#'   named \code{target} corresponding to the response variable.
#' @param k_folds Integer. Number of folds used for k-fold cross-validation.
#' @param n_rep Integer. Number of repetitions of the k-fold cross-validation.
#' @param metric Character. Performance metric used for hyperparameter tuning
#'   and model selection: \code{"AUROC"} (default), \code{"AUPRC"}, \code{"Brier"} or \code{"LogLoss"} (see
#'   \code{train_models()}).
#' @param LODO Logical. If \code{TRUE}, the folds are stratified by cohort and by \code{target}
#'   (for Leave-One-Dataset-Out analyses). \code{train_data} must then contain a column named
#'   \code{dataset} with the cohort of each sample; it is removed before training.
#' @param ncores Integer. Number of cores used for parallel computation.
#'   If \code{NULL} (default), the plan set with \code{future::plan()} is used (sequential if none). Not used when
#'   \code{fold_construction_fun} is provided (the models are trained sequentially).
#' @param return Logical. Whether to save the cross-validation performance plots
#'   in the \code{Results/} directory.
#' @param fold_construction_fun Function used to construct cross-validation folds.
#'   The function must accept a \code{bestune} argument, which is used internally
#'   to inject optimized parameters after hyperparameter tuning. If
#'   \code{bestune = NULL}, the function explores a parameter grid across folds
#'   (parallelized with \code{foreach}). If \code{bestune} is provided, the
#'   optimized parameters are applied to rebuild features on the full training data.
#' @param fold_construction_args_fixed List of arguments passed to
#'   \code{fold_construction_fun} that remain fixed during both cross-validation
#'   and final training.
#' @param fold_construction_args_tunable List of arguments passed to
#'   \code{fold_construction_fun} that define hyperparameters to be tuned during
#'   cross-validation. Each element should contain candidate values.
#' @param inner_cv Character. \code{"kfold"} (default): folds from \code{k_folds} and \code{n_rep} (stratified by
#'   cohort with \code{LODO = TRUE}). \code{"leave_one_cohort_out"}: one fold per cohort of the \code{dataset}
#'   column, trained on the other cohorts and validated on that cohort; \code{k_folds}, \code{n_rep} and
#'   \code{LODO} are not used.
#' @param methods,custom_models,tune_grids Models to train and their grids (see \code{select_ml_models()}):
#'   built-in model names (\code{NULL}: all), additional caret models, and grids replacing the default ones.
#' @param output_dir Character. Folder of the plots saved with \code{return = TRUE}.
#' @param search,tune_length Grid (\code{"grid"}) or random (\code{"random"}, \code{tune_length} combinations per
#'   model) search of the hyperparameters (see \code{model_grid()}).
#' @param covariates Names of the covariate columns (coded by \code{encode_covariates()}), not penalized by the
#'   glmnet models (\code{caret_train()}).
#' @param stacking Logical. If \code{TRUE}, a stacked ensemble of the models is added (\code{"STACK"}, see
#'   \code{build_stacked_model()}).
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{Model}: the selected machine learning model, trained on all training samples
#'   \item \code{ML_Models}: all trained machine learning models (models that predict the same value for all
#'     training samples are excluded)
#'   \item \code{CV_metrics}: mean and SD across the cross-validation folds of every metric of each model, sorted by
#'     \code{metric}
#'   \item \code{Custom_output}: output of \code{fold_construction_fun} for the selected model (only with a custom function)
#'   \item \code{Custom_output_per_model}: with tunable arguments of \code{fold_construction_fun}, its output for each model
#' }
#'
#' @keywords internal
#' @importFrom caret train trainControl
compute_k_fold_CV = function(train_data, k_folds, n_rep, metric = "AUROC", LODO = FALSE,
                             ncores = NULL, return = FALSE, fold_construction_fun = NULL,
                             fold_construction_args_fixed = NULL,
                             fold_construction_args_tunable = NULL,
                             inner_cv = "kfold",
                             methods = NULL, custom_models = NULL, tune_grids = NULL, stacking = FALSE,
                             output_dir = "Results", search = "grid", tune_length = 10,
                             covariates = NULL){

  ensure_caret() # the "knn" model needs caret attached (see ensure_caret())

  # Models to train (see ml_model_registry()): caret method, hyperparameter grid and parallel setting of each.
  # Selected before the folds are drawn, since loading their packages must not change the random numbers of the run
  ml_models <- select_ml_models(methods, custom_models, tune_grids)
  if (stacking && !requireNamespace("glmnet", quietly = TRUE)) {
    stop("`stacking = TRUE` needs the glmnet package: install.packages(\"glmnet\").\n")
  }

  if(!(length(metric) == 1 && metric %in% classification_metrics)){
    stop("The metric assigned is not supported. Choose one of: ", paste(classification_metrics, collapse = ", "), ".")
  }

  ######### Machine Learning models

  ######### Stratify K fold cross-validation
  if(inner_cv == "leave_one_cohort_out"){
    multifolds = construct_leave_one_cohort_out_folds(train_data, 'dataset', 'target')
    train_data = train_data %>% dplyr::select(-dataset)
  }else if(LODO == TRUE){
    multifolds = construct_stratified_cohort_folds(train_data, 'dataset', 'target', k_folds = k_folds, n_rep = n_rep)
    train_data = train_data %>% dplyr::select(-dataset) #After creating multifolds we remove this variable to be able to train
  }else{
    multifolds = caret::createMultiFolds(train_data[,'target'], k = k_folds, times = n_rep) #repeated folds
  }

  # Base of the seeds of every fit, drawn from the random number state of the session (set.seed() is left to the
  # user). Each fit has its own seed (fold x hyperparameter setting in the CV, one for the final fits), the same with
  # and without a fold construction function: the random models do not depend on the random numbers used by the
  # fold function or by the other models
  seed <- sample.int(1e8, 1)

  if(is.null(fold_construction_fun)){ #No custom function provided, using normal CV

    custom_outputs = NULL

    check_numeric_features(train_data[setdiff(names(train_data), "target")])

    ### Implement parallelization: ncores local workers, or the user's future::plan() (released also on error)
    threads = parallel_backend(ncores)

    trainControl <- caret::trainControl(index = multifolds, method="repeatedcv", number=k_folds, repeats=n_rep, verboseIter = FALSE, allowParallel = threads, classProbs = TRUE, savePredictions=TRUE)

    #### Models with their own internal parallelization (xgboost, ranger: allow_parallel = FALSE in ml_model_registry())
    # are trained with allowParallel = F. The xgboost algorithm has its own internal parallelization, controlled by the
    # nthread parameter - it uses this to speed up tree construction within a single model.
    #The caret package, on the other hand, can parallelize between models - for example, it can train different cross-validation folds or hyperparameter combinations at the same time if a parallel backend is registered
    #https://stackoverflow.com/questions/39528392/parallel-processing-with-xgboost-and-caret
    #If both are ON it can slower performance (lead to over-parallelization and CPU contention)
    trainControl_sequential <- caret::trainControl(index = multifolds, method="repeatedcv", number=k_folds, repeats=n_rep, verboseIter = FALSE, allowParallel = FALSE, classProbs = TRUE, savePredictions=TRUE)

    ##################################################### ML models
    # Same grids as the custom-fold path (get_tune_grid()), computed on the training samples
    grids <- lapply(ml_models, model_grid, data = train_data, search = search, tune_length = tune_length)

    models <- lapply(names(ml_models), function(name) {
      fit <- NULL
      invisible(utils::capture.output({
        ctrl <- if (ml_models[[name]]$allow_parallel) trainControl else trainControl_sequential
        ctrl$seeds <- caret_seeds(seed, length(multifolds), nrow(grids[[name]]))
        fit <- caret_train(target~., data = train_data, method = ml_models[[name]]$method, metric = "Accuracy",
                           trControl = ctrl,
                           tuneGrid = grids[[name]], covariates = covariates)
      }, type = "output"))
      fit
    })
    names(models) <- names(ml_models)


  }else{

    # Custom fold construction (is running in parallel), in a temporary folder (see run_fold_function()): its
    # Results/fold_*.rds files are written there, not in the working directory
    fold_run <- run_fold_function(fold_construction_fun, c(list(data = train_data, folds = multifolds), fold_construction_args_fixed, fold_construction_args_tunable))
    on.exit(unlink(fold_run$dir, recursive = TRUE), add = TRUE)

    ### Extract the file names of the folds
    result_files <- fold_run$files
    fold_data = vector("list", length(result_files))

    # Fold with the fewest features built by the custom function: the rf grid is sized from it, so the grid is the
    # same in all folds and valid in all of them
    grid_data <- NULL
    for (f in result_files) {
      result <- readRDS(f)
      if (is.null(fold_construction_args_tunable)) result <- list(result)
      for (r in result) {
        if (is.null(grid_data) || ncol(r[["train_data"]]) < ncol(grid_data)) grid_data <- r[["train_data"]]
      }
    }

    # Grid of each model, the same in all folds
    grids <- lapply(ml_models, model_grid, data = grid_data, search = search, tune_length = tune_length)


    # Initialize master list to store everything in memory
    models_all_folds <- vector("list", length(result_files))

    # Iterate across folds and inside each subfold corresponding to each param combination (if exist)
    for (fold_i in seq_along(result_files)) { ### number of folds (k_fold x n_rep)
      cat("\nRunning ML models with fold", fold_i, "\n")

      result = readRDS(result_files[[fold_i]]) ## per resample

      # Each fold contains multiple parameter sets (list of lists) --> fold_construction_args_tunable != NULL
      if (!is.null(fold_construction_args_tunable)) {

        models_all_params <- vector("list", length(result))

        for (parameter_i in seq_along(result)) {

          train_data_i <- result[[parameter_i]][["train_data"]]
          test_data_i  <- result[[parameter_i]][["test_data"]]

          # Replace in original train/test datasets
          result[[parameter_i]][["train_data"]] <- train_data_i
          result[[parameter_i]][["test_data"]]  <- test_data_i[, setdiff(colnames(train_data_i), "target"), drop = FALSE]

          # Run all ML methods for this parameter configuration
          models <- lapply(
             names(ml_models),
             function(name) {
               do.call(compute_custom_k_fold_CV,
                         list(processed_folds = result[[parameter_i]],
                              ml_method = ml_models[[name]]$method,
                              tuneGrid = grids[[name]],
                              covariates = covariates,
                              seed = seed, fold = fold_index(result[[parameter_i]], multifolds, fold_i)))
            }
        )

        models_all_params[[parameter_i]] <- models
      }

      # Store all parameter results for this fold
      models_all_folds[[fold_i]] <- models_all_params

      }else { # Custom function does not have hyperparams to tune --> fold_construction_args_tunable != NULL
        train_data_i <- result[["train_data"]]
        test_data_i <- result[["test_data"]]

        # Replace
        result[["train_data"]] = train_data_i
        result[["test_data"]] = test_data_i[, setdiff(colnames(train_data_i), "target"), drop = FALSE]

        models = lapply(
          names(ml_models),
          function(name){
            # Custom CV validation and hyperparameter tuning
            do.call(compute_custom_k_fold_CV,
                    list(processed_folds = result,
                         ml_method = ml_models[[name]]$method,
                         tuneGrid = grids[[name]],
                         covariates = covariates,
                         seed = seed, fold = fold_index(result, multifolds, fold_i)))
          }
        )

        models_all_folds[[fold_i]] <- models
      }

    }

    unlink(fold_run$dir, recursive = TRUE) ## Delete the files after using them
    agg <- aggregate_results(models_all_folds, task = 'classification')

    ## Sanity check (each param conf has to be evaluated in all resamples)
    for(i in 1:length(agg)){
      hp_cols_all = names(agg[[i]][["bestTune"]]) ### Hyperparameter names
      x = agg[[i]][["Prediction_folds"]] %>%
        dplyr::distinct(Resample, dplyr::across(all_of(hp_cols_all))) %>%
        dplyr::count(dplyr::across(all_of(hp_cols_all)), name = "n_resamples") %>%
        dplyr::arrange(desc(n_resamples))

      # Expected number of resamples (folds x repeats)
      expected_resamples <- length(unique(agg[[i]][["Prediction_folds"]]$Resample))

      # Sanity check
      if (any(x$n_resamples != expected_resamples)) {
        stop("Inconsistent number of resamples detected for parameter configuration\n",
                    paste0(hp_cols_all, collapse = " "))
      }
    }

    # With and without tunable arguments: the final training set is built once below, with the
    # bestTune selected by `metric`
    models = agg
    names(models) <- names(ml_models)

  }

  ####### Optimized based on metric (AUROC, AUPRC, Brier or LogLoss)
  if(metric %in% classification_metrics){

    if(is.null(fold_construction_fun)){

      # Hyperparameters of each model: the columns of its grid (treebag has none: its grid is `parameter` = "none",
      # the column caret fills in its predictions)
      hyperparams <- lapply(grids, names)

      # Iterate over models
      models <- lapply(names(models), function(name) {
        model <- models[[name]]
        names(model)[names(model) == "pred"] <- "Prediction_folds"
        names(model)[names(model) == "results"] <- "Results_folds"
        names(model)[names(model) == "resample"] <- "Resample_matrix"

        res <- cv_metrics_or_null(model, metric, hyperparams[[name]], name) # NULL: model excluded
        if (is.null(res)) return(NULL)

        # Remove transition objects (might change after with better code)
        model$Prediction_folds = NULL
        model$Results_folds = NULL
        model$Resample_matrix = NULL

        # Replace model fields (we need the original names cause at one point when we run default functions from caret it uses these names)
        model$pred <- res$Prediction_folds
        model$resample <- res$Resample_matrix
        model$results <- res$Results_folds
        model$bestTune = res$bestTune

        # Train model with bestTune selected by `metric` (caret trained it with the one tuned on Accuracy)
        temp = model
        model <- caret_train(
          target ~ .,
          data = train_data,
          method = ml_models[[name]]$method,
          trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = FALSE, seeds = list(fit_seed(seed, 0, 0))),
          tuneGrid = temp$bestTune,
          covariates = covariates
        )

        # Return caret-like object
        model$results = temp$results
        model$pred = temp$pred
        model$resample = temp$resample
        model$bestTune = temp$bestTune

        return(model)
      })

      names(models) <- names(ml_models) # lapply() over names(models) above strips names, restore them
      models <- Filter(Negate(is.null), models) # models without any valid setting
      if (length(models) == 0) stop("No model could compute class probabilities in every fold.")
      custom_outputs = NULL

    }else{ #### There is custom fold function

      if(!is.null(fold_construction_args_tunable)){
        # Columns of each model's grid plus the tunable arguments (treebag: the tunable arguments only)
        hyperparams <- lapply(grids, function(g) c(if (!identical(names(g), "parameter")) names(g),
                                                   names(fold_construction_args_tunable)))

        # Features on all training samples, built once per combination of feature parameters (models that selected
        # the same combination share them)
        training_all_params <- list()

        # Iterate over models and update everything
        updated_results <- lapply(names(models), function(name){
          res <- cv_metrics_or_null(models[[name]], metric, hyperparams[[name]], name) # NULL: model excluded
          if (is.null(res)) return(NULL)

          # Re-calculate training set based on new optimized hyperparams (if not built yet for these feature parameters)
          params <- paste(unlist(res$bestTune[names(fold_construction_args_tunable)]), collapse = "_")
          if(is.null(training_all_params[[params]])){
            training_all_params[[params]] <<- do.call(
              fold_construction_fun,
              c(list(data = train_data, bestune = res$bestTune), fold_construction_args_fixed)
            )
          }
          training_all <- training_all_params[[params]]

          training_set <- training_all[[1]]

          # Retrieve custom_output
          custom_output <- training_all[[2]]

          model <- models[[name]]
          model$Prediction_folds <- res$Prediction_folds
          model$Resample_matrix <- res$Resample_matrix
          model$Results_folds <- res$Results_folds

          if("none" %in% model$bestTune){
            model$bestTune <- tibble::tibble(parameter = "none")
          }else{
            model$bestTune <- res$bestTune %>% select(-colnames(training_all[[3]]))
          }
          model$Feature_parameters <- training_all[[3]] # selected feature parameters (used by compute_leaderboard())

          list(
            Model = model,
            training_set = training_set,
            custom_output = c(training_all[[2]], list("Parameters" = training_all[[3]]))
          )
        })

        names(updated_results) <- names(models)
        updated_results <- Filter(Negate(is.null), updated_results) # models without any valid setting
        if (length(updated_results) == 0) stop("No model could compute class probabilities in every fold.")

        # Split into three lists
        models <- lapply(updated_results, `[[`, "Model")
        training_sets <- lapply(updated_results, `[[`, "training_set")
        custom_outputs <- lapply(updated_results, `[[`, "custom_output")

      }else{
        # Hyperparameters of each model: the columns of its grid (treebag: `parameter` = "none")
        hyperparams <- lapply(grids, names)

        # Features on all training samples, the same for all models: built once (with the first model)
        training_all <- NULL

        # Iterate over models and update everything
        updated_results <- lapply(names(models), function(name){
          res <- cv_metrics_or_null(models[[name]], metric, hyperparams[[name]], name) # NULL: model excluded
          if (is.null(res)) return(NULL)

          ###### Re-calculate training set
          # Here res$bestTune only has the ML hyperparameters of the model (no feature parameters to tune): it is passed
          # as bestune only to tell the custom function to build the features on all training samples (bestune != NULL),
          # its values are not used to build them
          if(is.null(training_all)){
            training_all <<- do.call(
              fold_construction_fun,
              c(list(data = train_data, bestune = res$bestTune), fold_construction_args_fixed)
            )
          }

          training_set <- training_all[[1]]

          model <- models[[name]]
          model$Prediction_folds <- res$Prediction_folds
          model$Resample_matrix <- res$Resample_matrix
          model$Results_folds <- res$Results_folds
          model$bestTune <- res$bestTune # bestTune selected by `metric` (the one from aggregate_results() is tuned on Accuracy)

          list(
            Model = model,
            training_set = training_set,
            custom_output = training_all[[2]]
          )
        })

        names(updated_results) <- names(models)
        updated_results <- Filter(Negate(is.null), updated_results) # models without any valid setting
        if (length(updated_results) == 0) stop("No model could compute class probabilities in every fold.")

        # Split into three lists
        models <- lapply(updated_results, `[[`, "Model")
        training_sets <- lapply(updated_results, `[[`, "training_set")
        custom_outputs <- lapply(updated_results, `[[`, "custom_output")
      }
    }
  }

  ############################################# These predictions on the full training data are used to discard models that predict a single constant value (see the filtering step below)

  if(is.null(fold_construction_fun)){

    ###Prediction with best tuned hyper-parameters (Missing to add platt scaling to calibrated probabilities (when tested it didnt converge, need to be checked)) See https://www.cs.cornell.edu/~alexn/papers/calibration.icml05.crc.rev3.pdf
    final_data <- lapply(models, function(model) train_data) # all models are trained on the same samples and features

  }else{ # Training data is calculated from custom functions

    final_data <- training_sets

    for (name in names(models)) {
      cat("\nRunning", name, "....................\n")

      # Train model with bestTune from CV
      temp = models[[name]]
      # mtry was chosen on the fold feature sets: the features rebuilt on all training samples can be fewer (ranger
      # then stops), so it is capped at their number for the final fit ($bestTune keeps the value selected in CV)
      final_tune <- temp$bestTune
      if ("mtry" %in% names(final_tune)) {
        final_tune$mtry <- pmin(final_tune$mtry, sum(colnames(training_sets[[name]]) != "target"))
      }
      fit <- caret_train(
        target ~ .,
        data = training_sets[[name]],
        method = ml_models[[name]]$method,
        trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = ml_models[[name]]$allow_parallel,
                                 seeds = list(fit_seed(seed, 0, 0))), # same seed as the final fit without a fold function
        tuneGrid = final_tune,
        covariates = covariates
      )

      # Return caret-like object
      fit$results = temp$Results_folds
      fit$pred = temp$Prediction_folds
      fit$resample = temp$Resample_matrix
      fit$bestTune = temp$bestTune
      fit$Feature_parameters = temp$Feature_parameters

      models[[name]] <- fit
    }
  }

  # Predictions in trained models (already ordered)
  model_predictions <- lapply(names(models), function(name) {
    stats::predict(models[[name]], newdata = final_data[[name]], type = "prob")$yes
  })
  names(model_predictions) <- names(models)

  ############################################################## Save models

  #Remove models with same predictions across samples (not able to make distinction)
  ensembleResults <- models[vapply(model_predictions, function(p) dplyr::n_distinct(p) > 1, logical(1))]

  if (length(ensembleResults) == 0) {
    stop("No model can be selected: every model predicts the same value for all training samples. ",
         "The features may not be informative for the outcome.\n")
  }

  ############################################################## Stacked ensemble (optional)
  if (stacking) {
    stack <- build_stacked_model(ensembleResults, target = train_data$target,
                                 final_data = final_data[[names(ensembleResults)[1]]], metric = metric,
                                 tunable = !is.null(fold_construction_args_tunable))
    if (!is.null(stack)) {
      ensembleResults$STACK <- stack
      # Same features as its base models (no tunable arguments): their custom output
      if (!is.null(custom_outputs)) custom_outputs$STACK <- custom_outputs[[names(ensembleResults)[1]]]
    }
  }

  #Clean memory
  rm(models, model_predictions)
  gc()

  #Top model with best accuracy or AUC
  metrics = compute_cv_AUC(ensembleResults, AUC_type = metric, return = return,
                          output_dir = output_dir)

  top_model = metrics[["Top_model"]]

  model = ensembleResults[[top_model]]

  cat("Best ML model found: ", top_model, "\n")

  cat("Returning model trained\n")

  output = list("Model" = model, "ML_Models" = ensembleResults, "CV_metrics" = metrics[["CV_metrics"]])

  if(!is.null(custom_outputs) && !is.null(custom_outputs[[top_model]])){ # custom output of the selected model (other models may have been excluded)
    output[[length(output)+1]] = custom_outputs[[top_model]]
    names(output)[length(output)] = "Custom_output"
    # With tunable arguments each model may have its own feature parameters: custom outputs of all the models, for
    # select_model() (with fixed arguments they are all the same object as Custom_output)
    if (!is.null(fold_construction_args_tunable)) output$Custom_output_per_model <- custom_outputs[intersect(names(ensembleResults), names(custom_outputs))]
  }

  return(output)

}

#' Train one machine learning model on one custom cross-validation fold
#'
#' Internal function used with **custom fold construction functions** (see package
#' vignette for details). For one fold built by the custom function and one machine
#' learning model, it trains the model with each hyperparameter combination of the
#' grid on the training part of the fold and predicts the test part.
#'
#' @param processed_folds A list with the data of one fold, as saved by the custom
#'   fold construction function: \code{train_data} (features and \code{target}),
#'   \code{test_data} (features), \code{rowIndex} (row indices of the test samples),
#'   \code{fold_name}, \code{obs_test} (observed labels of the test samples, in the
#'   same order as the rows of \code{test_data}) and, when the function has tunable
#'   arguments, \code{params} (the parameter combination used to build the features).
#' @param ml_method Character string specifying the machine learning model to use,
#'   as supported by the \code{caret} package (e.g., \code{"rf"}, \code{"svmRadial"},
#'   \code{"glmnet"}).
#' @param tuneGrid A data frame specifying the grid of hyperparameters to evaluate
#'   (one row per combination), as returned by \code{get_tune_grid()}.
#' @param covariates Names of the clinical covariate columns, not penalized by glmnet (\code{caret_train()}).
#' @param seed Base seed of the run (\code{fit_seed()}); \code{NULL}: no seed is set.
#' @param fold Position of the fold among the folds, for \code{fit_seed()}.
#'
#' @return A list with two elements:
#' \enumerate{
#'   \item Data frame of predictions on the test part of the fold, with one row per
#'     test sample and hyperparameter combination: \code{rowIndex}, \code{Resample}
#'     (fold name), \code{obs} and \code{pred} (observed and predicted labels), the
#'     hyperparameter values, the class probabilities (\code{no}, \code{yes}) and the
#'     columns of \code{params} (if any).
#'   \item Character vector with the names of the hyperparameters in \code{tuneGrid}.
#' }
#'
#' @details The function performs the following steps for each row of \code{tuneGrid}:
#' \enumerate{
#'   \item Train the model on the training part of the fold with that hyperparameter
#'     combination (a single fit, without resampling).
#'   \item Predict the class and the class probabilities of the test part of the fold.
#'   \item Store the predictions together with the hyperparameter values.
#' }
#' The predictions of all folds are combined by \code{aggregate_results()}, and the
#' hyperparameters are selected afterwards (\code{calculate_cv_metrics()}).
#'
#' @keywords internal
compute_custom_k_fold_CV <- function(processed_folds, ml_method, tuneGrid, covariates = NULL, seed = NULL, fold = 1) {

  train_data = processed_folds[["train_data"]]
  test_data = processed_folds[["test_data"]]

  all_preds = list()
  setting <- caret_setting_index(ml_method, tuneGrid) # seed of each grid row: that of its fit in caret's resamples

  for (grid_row in seq(nrow(tuneGrid))) {
    # Extract hyperparameters
    hp <- tuneGrid[grid_row, , drop = FALSE]

    # Train model and predict. A fit that fails in this fold (e.g. spls with the sparsest eta: "infinite or missing
    # values in 'x'") gives NA predictions, so this hyperparameter combination is excluded in calculate_cv_metrics()
    # instead of stopping the run (as caret does for the resamples it runs itself).
    fitted <- tryCatch({
      model <- suppressWarnings({caret_train(
        target ~ .,
        data = train_data,
        method = ml_method,
        # Seed of this fold and setting, set by caret right before the fit, as its resample seeds in the path without
        # a fold construction function (caret_seeds())
        trControl = caret::trainControl(method = "none", classProbs = TRUE, allowParallel = !identical(ml_method, "xgbTree"),
                                        seeds = if (is.null(seed)) NA else list(fit_seed(seed, fold, setting[grid_row]))),
        tuneGrid = hp,
        metric = "Accuracy",
        covariates = covariates
      )})
      test_data <- test_data[, colnames(test_data) %in% model$coefnames, drop = FALSE]
      list(probs = stats::predict(model, newdata = test_data, type = "prob"),
           preds = stats::predict(model, newdata = test_data))
    }, error = function(e) {
      warning(ml_method, " could not be fitted in ", processed_folds$fold_name, " (",
              paste(names(hp), hp[1, ], sep = " = ", collapse = ", "), "): ", conditionMessage(e),
              "; this hyperparameter combination is excluded.", call. = FALSE)
      list(probs = NULL, preds = NULL)
    })
    probs <- fitted$probs
    preds <- fitted$preds

    # Guard: when kernlab cannot fit the class probabilities of an SVM ("line search fails"), caret returns an NA
    # matrix with nrow(test_data) * n_classes rows (and the predicted classes may be NA too). Give them one row per
    # test sample, so this hyperparameter combination is excluded in calculate_cv_metrics() instead of stopping the run.
    # Inactive when the predictions have the expected size.
    if (NROW(probs) != nrow(test_data)) {
      if (!is.null(probs)) # NULL: the fit failed, already reported above
        warning(ml_method, ": class probabilities could not be computed in ", processed_folds$fold_name,
                " (", paste(names(hp), hp[1, ], sep = " = ", collapse = ", "), "); this hyperparameter combination is excluded.",
                call. = FALSE)
      probs <- data.frame(matrix(NA_real_, nrow(test_data), length(levels(processed_folds$obs_test)),
                                 dimnames = list(NULL, levels(processed_folds$obs_test))))
    }
    if (length(preds) != nrow(test_data)) {
      preds <- factor(rep(NA_character_, nrow(test_data)), levels = levels(processed_folds$obs_test))
    }

    # Prepare results
    rownames(hp) <- NULL
    hp <- tibble::as_tibble(hp)

    pred_df <- dplyr::tibble(
      rowIndex = processed_folds$rowIndex,
      Resample = processed_folds$fold_name,
      obs = processed_folds$obs_test,
      pred = preds
    ) %>%
      dplyr::bind_cols(hp, probs)

    if (!is.null(processed_folds$params)) {
      pred_df <- dplyr::bind_cols(pred_df, processed_folds$params)
    }

    all_preds[[grid_row]] = pred_df
  }

  ## Combine predictions
  pred_df_all <- do.call(rbind, all_preds)

  return(list(pred_df_all, names(tuneGrid)))
}


#' Calculate Cross-Validated Metrics for Machine Learning Models
#'
#' This function computes cross-validated performance metrics for a trained machine learning model,
#' including AUROC, AUPRC, Accuracy, and other threshold-based metrics derived from out-of-fold predictions.
#' It also handles hyperparameter tuning by selecting the optimal parameter set based on a specified metric.
#'
#' @param ml_model A trained machine learning model object containing `Prediction_folds` (out-of-fold predictions),
#'   `Results_folds` and `Resample_matrix`.
#' @param metric Character string specifying the metric to optimize when selecting hyperparameters: `"AUROC"`, `"AUPRC"`,
#'   `"Brier"` or `"LogLoss"` (Brier and LogLoss are minimized).
#' @param hyperparameters Character vector of hyperparameter column names of `Prediction_folds` to evaluate. For a model
#'   without hyperparameters (treebag), `"parameter"` is used: the column that holds `"none"`.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{Prediction_folds}}{Data frame of out-of-fold predictions with computed metrics for each resample and hyperparameter combination,
#'     sorted by resample, hyperparameters and decreasing predicted probability.}
#'   \item{\code{Resample_matrix}}{Data frame of per-resample performance metrics (AUROC, AUPRC, Accuracy, and those of
#'     Brier and LogLoss) for the tuned model.}
#'   \item{\code{Results_folds}}{Mean across resamples (one value per resample, each weighted equally) of the AUROC,
#'     AUPRC, Accuracy, Brier score and log-loss of each hyperparameter combination.}
#'   \item{\code{bestTune}}{Optimal hyperparameter configuration based on the selected metric (`parameter = "none"` for a model without hyperparameters).}
#' }
#'
#' @details
#' The function performs the following steps:
#' 1. Calculates AUROC and AUPRC for each resample in `Prediction_folds` using `calculate_auc_roc_resample()` and `calculate_auc_prc_resample()`.
#' 2. Computes threshold-based metrics (Accuracy, Sensitivity, Specificity, Precision, F1-score, MCC) for each resample using `get_sensitivity_specificity()`.
#' 3. Aggregates the metrics across resamples per hyperparameter combination, selects the best combination by
#'    `metric`, and keeps the metrics of each resample for that combination.
#' 4. Updates `Resample_matrix` and returns all relevant components.
#'
#' This workflow ensures robust cross-validation evaluation and hyperparameter tuning in a reproducible way.
#'
#' @keywords internal
calculate_cv_metrics = function(ml_model, metric, hyperparameters){

  ## Resample and hyperparameters (every caller gives them: "parameter" for models without hyperparameters)
  group_vars = c("Resample", hyperparameters)

  # -------------------------------------------------------------------------

  ############# Prediction_folds

  # Stores all OUT-OF-FOLD predictions generated during CV.
  # For each resample (FoldX.RepY), the model is trained on the training folds and predictions are produced for the held-out fold.
  # Therefore, every row corresponds to the prediction for one sample when that sample was part of the test fold.
  # Columns:
  # - pred: predicted class label
  # - obs: true class label
  # - no / yes: predicted probabilities for each class
  # - rowIndex: index of the sample in the dataset
  # - parameter: hyperparameter configuration used
  # - Resample: identifier of the CV split (fold and repetition)
  # - AUROC / AUPRC: performance metrics computed using all predictions
  # within that resample.
  # NOTE: AUROC and AUPRC are constant within each Resample because they are calculated once per fold using all samples in that fold.

  # Hyperparameter combinations without class probabilities in some fold (see compute_custom_k_fold_CV()) are
  # excluded before computing the metrics. Inactive when all probabilities are available.
  if (anyNA(ml_model$Prediction_folds$yes)) {
    failed = ml_model$Prediction_folds %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(hyperparameters))) %>%
      dplyr::summarise(failed = anyNA(yes), .groups = "drop")
    if (all(failed$failed)) stop(structure(class = c("pipeml_no_valid_setting", "error", "condition"),
      list(message = "No hyperparameter combination could compute class probabilities in every fold.", call = NULL)))
    ml_model$Prediction_folds = ml_model$Prediction_folds %>%
      dplyr::semi_join(failed[!failed$failed, hyperparameters, drop = FALSE], by = hyperparameters)
    warning(sum(failed$failed), " hyperparameter combination(s) excluded: class probabilities missing in at least one fold.", call. = FALSE)
  }

  # Brier score and log-loss of each resample (and hyperparameter combination). The metrics of calculate_scores() at a
  # decision threshold are not computed in cross-validation (see classification_metrics)
  scores = ml_model$Prediction_folds %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
    dplyr::summarise(calculate_scores(obs, yes)[c("Brier", "LogLoss")], .groups = "drop")
  score_names = setdiff(names(scores), group_vars)

  ml_model$Prediction_folds = ml_model$Prediction_folds %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>% ## Group by resample and parameters
    dplyr::mutate(AUROC = calculate_auc_roc_resample(obs, yes), # Calculate AUC-ROC if metric is "AUROC"
                  AUPRC = calculate_auc_prc_resample(obs, yes) # Calculate AUC-PRC if metric is "AUPRC"
    ) %>%
    dplyr::ungroup() %>%
    dplyr::arrange(dplyr::across(dplyr::all_of(group_vars)), dplyr::desc(yes)) %>% # same row order as `metrics` below
    data.frame()

  # -------------------------------------------------------------------------

  ############# Prediction metrics

  # Compute classification metrics for each resample (fold x repeat)
  # Using the out-of-fold predictions stored in `Prediction_folds`, we compute threshold-based classification metrics such as:
  # Accuracy, Sensitivity (Recall), Specificity, Precision, F1-score and MCC.
  # Steps:
  #  1. Group predictions by the resampling identifiers (`group_vars`), which typically include the CV split (Resample) and the model parameter set.
  #  2. For each group (i.e., each fold/repeat), compute the confusion-matrix derived metrics using `get_sensitivity_specificity()`.
  #  3. Combine the resulting metrics back into a single data frame.

  metrics <- ml_model$Prediction_folds %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
    dplyr::group_split() %>%
    purrr::map(~ get_sensitivity_specificity(.x, .x$obs, "test")) %>%
    dplyr::bind_rows() %>%
    dplyr::select(-model)

  ml_model$Prediction_folds = ml_model$Prediction_folds %>%
    dplyr::select(-yes) %>% #remove yes probabilities from resamples (only keep those ordered for calculated the metrics)
    dplyr::bind_cols(metrics) %>%
    dplyr::select(-pred, -obs, -no) %>%
    dplyr::select(Resample, yes, dplyr::everything())

  # -------------------------------------------------------------------------

  ############# Results_folds

    # If the model includes hyperparameters, we first evaluate the performance of each hyperparameter combination using the out-of-fold predictions stored in `Prediction_folds`.
    # Step 1 - Evaluate hyperparameter combinations
    #    Predictions are grouped by the hyperparameter values (not by Resample).
    #    This allows aggregating performance across all CV resamples for each hyperparameter configuration.
    #    One value per resample, then the mean across resamples (each resample weighted equally).
    # Step 2 - Select the best hyperparameter configuration
    #   The optimal parameter set is selected based on the chosen optimization metric (`metric`, typically AUROC or AUPRC).
    #   The row with the highest value is identified and stored in `ml_model$bestTune`.
    # Step 3 - Filter predictions for the best configuration
    #   The full prediction table is filtered to keep only the rows corresponding to the selected hyperparameter combination.
    #   This ensures that subsequent evaluation is performed only on predictions generated by the tuned model.
    # Step 4 - Compute performance per resample
    #   After selecting the best hyperparameters, performance metrics are recalculated per resample (Fold x Repeat).
    #   This produces a table where each row represents the performance of the tuned model on a specific cross-validation split.

    # Result:

    # - `ml_model$Results_folds` contains the average across all resamples per hyperparameter configuration.
    # - `ml_model$bestTune` contains the optimal hyperparameter configuration.
    # - `df_avg` contains AUROC, AUPRC, and Accuracy for each resample using the tuned model

    ## Average across all resamples and per hyperparameter configuration
    # One value per resample (AUROC and AUPRC are constant within a resample), then the mean across resamples
    ml_model$Results_folds <- ml_model$Prediction_folds %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
      dplyr::summarise(
        AUROC = median(AUROC, na.rm = TRUE),
        AUPRC = median(AUPRC, na.rm = TRUE),
        Accuracy = median(Accuracy, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(hyperparameters))) %>%
      dplyr::summarise(
        AUROC = mean(AUROC, na.rm = TRUE),
        AUPRC = mean(AUPRC, na.rm = TRUE),
        Accuracy = mean(Accuracy, na.rm = TRUE),
        .groups = "drop"
      )

    # Same summary across resamples for the other metrics
    ml_model$Results_folds <- ml_model$Results_folds %>%
      dplyr::left_join(scores %>%
                         dplyr::group_by(dplyr::across(dplyr::all_of(hyperparameters))) %>%
                         dplyr::summarise(dplyr::across(dplyr::all_of(score_names), ~ mean(.x, na.rm = TRUE)),
                                          .groups = "drop"),
                       by = hyperparameters)

    ##### Hyperparameter tuning
    direction = if (metric %in% c("Brier", "LogLoss")) -1 else 1 # Brier and LogLoss: the lower, the better
    tune = which.max(direction * data.frame(ml_model$Results_folds)[,metric]) # Tuning parameter (select combination with top metric)

    ml_model$bestTune = ml_model$Results_folds %>%
      dplyr::slice(tune) %>%  # Extract the top row
      dplyr::select(dplyr::all_of(hyperparameters)) %>%
      dplyr::mutate(dplyr::across(where(is.numeric), as.numeric))%>%
      as.data.frame()

    filter_conditions <- ml_model$bestTune[1, , drop = FALSE] #Take tuned parameters

    ##### Filter predictions to only those with tuned hyperparams
    df_filtered <- ml_model$Prediction_folds # All predictions with all hyperparams combinations
    for (col in names(filter_conditions)) {
      df_filtered <- df_filtered[df_filtered[[col]] == filter_conditions[[col]], ] # Filter by keeping only rows where the column matches the corresponding value in filter_conditions (Continue refining until all conditions are applied)
    }

    ##### Average across resamples with tuned hyperparams
    df_avg = df_filtered %>%
      dplyr::group_by(Resample) %>%
      dplyr::summarise(
        AUROC = median(AUROC, na.rm = TRUE),
        AUPRC = median(AUPRC, na.rm = TRUE),
        Accuracy = median(Accuracy, na.rm = TRUE)
      ) %>%
      dplyr::ungroup() %>%
      dplyr::left_join(dplyr::semi_join(scores, filter_conditions, by = hyperparameters) %>%
                         dplyr::select(-dplyr::all_of(hyperparameters)), by = "Resample") # other metrics of each resample

  # -------------------------------------------------------------------------

  ############# Resample_matrix

  # This step integrates the per-resample metrics from `df_avg` into the model's `Resample_matrix`.
  # Result:
  # - `ml_model$Resample_matrix` now contains resample-level performance metrics for the tuned model

  ml_model$Resample_matrix = ml_model$Resample_matrix %>%
    dplyr::select(-Accuracy, -Kappa) %>%
    dplyr::arrange(match(Resample, df_avg$Resample)) %>%
    dplyr::select(-Resample) %>%
    dplyr::bind_cols(df_avg)  %>%
    dplyr::relocate(dplyr::any_of("Resample"), .after = dplyr::last_col()) # as caret's $resample: metrics, then Resample


  # Returned tables, with the same column names as CV_metrics and as the survival models: results = mean and SD
  # across resamples of every metric per hyperparameter combination (Mean_AUROC, SD_AUROC, ...); pred = the
  # out-of-fold predictions only (the per-row columns used to build the curves are dropped)
  per_resample <- ml_model$Prediction_folds %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
    dplyr::summarise(AUROC = median(AUROC, na.rm = TRUE), AUPRC = median(AUPRC, na.rm = TRUE), .groups = "drop") %>%
    dplyr::left_join(scores, by = group_vars)
  results <- per_resample %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(hyperparameters))) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(intersect(classification_metrics, names(per_resample))),
                                   list(Mean = ~ mean(.x, na.rm = TRUE), SD = ~ stats::sd(.x, na.rm = TRUE)),
                                   .names = "{.fn}_{.col}"), .groups = "drop") %>%
    dplyr::select(dplyr::all_of(hyperparameters), dplyr::starts_with("Mean_"), dplyr::starts_with("SD_")) %>%
    as.data.frame()
  prediction_folds <- ml_model$Prediction_folds %>%
    dplyr::select(-dplyr::any_of(c("AUROC", "AUPRC", "Sensitivity", "Specificity", "fpr", "Accuracy", "Precision",
                                   "Recall", "F1", "MCC")))

  return(list(
    Prediction_folds = prediction_folds,            # Out-of-fold predictions per resample and hyperparameter combination (Resample, yes, rowIndex, hyperparameters).
    Resample_matrix = ml_model$Resample_matrix,     # Contains per-resample performance metrics (AUROC, AUPRC, Accuracy) for the tuned model.
    Results_folds = results,                        # Mean and SD across resamples of every metric per hyperparameter combination.
    bestTune = ml_model$bestTune                    # The optimal hyperparameter configuration selected based on the chosen metric.
  ))

}

#' Get Hyperparameter Grid for a Classification Method
#'
#' Internal helper that returns the hyperparameter grid evaluated for each classification method. Both
#' cross-validation paths of \code{compute_k_fold_CV()} use it (since 2026-12-07; before, the standard path used
#' caret's default grids): the standard path passes it to \code{caret::train()}, the custom-fold path to
#' \code{compute_custom_k_fold_CV()}, which trains every row in every fold. The grids are deliberately small so
#' that the full grid can be evaluated in every fold.
#'
#' @param method Character. One of \code{"glmnet"}, \code{"lasso"}, \code{"ridge"},
#'   \code{"rf"}, \code{"svmRadial"}, \code{"treebag"}, \code{"C5.0"}, \code{"knn"},
#'   \code{"rpart"}, \code{"svmLinear"}, \code{"xgbTree"}, \code{"ranger"}, \code{"pam"}, \code{"spls"},
#'   \code{"sda"} or \code{"naive_bayes"} (the \code{grid} keys of \code{ml_model_registry()}).
#' @param train_data Data frame with the training features and the \code{target} column (the only non-feature
#'   column). Only used by \code{"rf"} and \code{"ranger"}, to scale \code{mtry} to the number of features
#'   (\code{ncol - 1}), by \code{"svmRadial"}, to estimate \code{sigma}, by \code{"spls"}, to cap \code{K} at the
#'   number of features, and by \code{"pam"}, to set the shrinkage thresholds. The standard path passes the training
#'   samples after preprocessing; the custom-fold path passes the fold training data with the fewest features after
#'   preprocessing, the same in all folds, so that the grid is the same in all folds.
#'
#' @return A data frame with one row per hyperparameter combination, suitable as
#'   the \code{tuneGrid} argument of \code{caret::train()}:
#' \describe{
#'   \item{glmnet}{\code{alpha} of 0.25, 0.5 or 0.75 (elastic net between ridge and lasso, which are trained
#'     separately), times 20 \code{lambda} values from 0.001 to 1, evenly spaced on the log scale (60 rows).
#'     Before 2026-12-07 \code{alpha} was 0 or 1, the same models as ridge and lasso.}
#'   \item{lasso}{\code{alpha = 1}, with the same 20 \code{lambda} values.}
#'   \item{ridge}{\code{alpha = 0}, with the same 20 \code{lambda} values.}
#'   \item{rf}{Up to 3 \code{mtry} values spanning 20-90 percent of the number of features (with 1 or 2
#'     features, the values include 0, which randomForest resets to 1).}
#'   \item{svmRadial}{Up to 3 \code{sigma} values estimated from the features (the 90, 50 and 10 percent
#'     quantiles of \eqn{1/\|x - x'\|^2} over all pairs of samples, on scaled features, as
#'     \code{kernlab::sigest()} does on a random subset), times \code{C} of 0.5, 1 or 2.}
#'   \item{treebag}{A single placeholder row (\code{parameter = "none"}); no tunable parameters.}
#'   \item{C5.0}{\code{trials} of 1, 5 or 10, times \code{winnow} TRUE or FALSE, with \code{model = "tree"}.}
#'   \item{knn}{\code{k} of 3, 5, 7, 9 or 11 (odd values avoid ties).}
#'   \item{rpart}{10 \code{cp} values from 0.001 to 0.1.}
#'   \item{svmLinear}{\code{C} of 0.25, 0.5, 1, 2 or 4.}
#'   \item{xgbTree}{\code{nrounds} of 100, 300 or 500, times \code{max_depth} of 3, 6 or 9, times
#'     \code{eta} of 0.01, 0.1 or 0.3, with \code{gamma = 0}, \code{colsample_bytree = 0.8},
#'     \code{min_child_weight = 1} and \code{subsample = 0.8} fixed (27 rows).}
#'   \item{ranger}{The \code{mtry} values of \code{rf}, times \code{splitrule} \code{"gini"} or
#'     \code{"extratrees"}, times \code{min.node.size} of 1 or 10.}
#'   \item{pam}{5 shrinkage \code{threshold} values evenly spaced over the thresholds of
#'     \code{pamr::pamr.train()} on \code{train_data}, without the smallest and the largest (at the largest no
#'     feature is kept), as caret's default grid does.}
#'   \item{spls}{\code{K} (number of components) of 1, 2 or 3 (at most the number of features), times
#'     \code{eta} (sparsity) of 0.1, 0.5 or 0.9, with \code{kappa = 0.5}.}
#'   \item{sda}{\code{diagonal} FALSE (LDA) or TRUE (diagonal LDA), times \code{lambda} (shrinkage of the
#'     correlations) of 0.1, 0.5 or 0.9.}
#'   \item{naive_bayes}{\code{usekernel} FALSE or TRUE, with \code{laplace = 0} and \code{adjust = 1}.}
#' }
#'
#' @details The grids are deterministic (no random numbers are used): the same \code{train_data} always gives
#'   the same grid. An error is raised for unsupported methods.
#'
#' @seealso \code{\link{compute_custom_k_fold_CV}}, \code{\link{get_default_hyperparams}}
#'   for the survival-model equivalent.
#' @keywords internal
get_tune_grid = function(method, train_data){
  # TODO: revisit how many values are evaluated per hyperparameter

  if(method == "glmnet"){
    # alpha 0 and 1 are ridge and lasso, trained as separate models: here only mixtures of the two
    return(expand.grid(alpha = c(0.25, 0.5, 0.75), lambda = 10^seq(-3, 0, length = 20)))
  }
  if(method == "lasso"){
    return(expand.grid(alpha = 1, lambda = 10^seq(-3, 0, length = 20)))
  }
  if(method == "ridge"){
    return(expand.grid(alpha = 0, lambda = 10^seq(-3, 0, length = 20)))
  }
  if(method == "rf"){
    n_features <- ncol(train_data) - 1
    return(data.frame(mtry = unique(round(seq(n_features * 0.2, n_features * 0.9, length.out = 3)))))
  }
  if(method == "svmRadial"){
    # sigma from the features, as kernlab::sigest() (used by caret's default grid) but over all pairs of samples,
    # so the grid is the same in every fold: the 90%, 50% and 10% quantiles of 1 / |x - x'|^2 on the scaled
    # features. Fixed values do not suit every number of features (the right sigma shrinks as features are added)
    x <- as.matrix(train_data[setdiff(names(train_data), "target")])
    x <- scale(x[, apply(x, 2, stats::sd) > 0, drop = FALSE])
    d <- as.vector(stats::dist(x))^2
    sigma <- unique(signif(1 / stats::quantile(d[d > 0], c(0.9, 0.5, 0.1), names = FALSE), 3))
    return(expand.grid(
      sigma = sigma,
      C     = c(0.5, 1, 2)
    ))
  }
  if(method == "treebag"){
    return(data.frame(parameter = "none"))
  }
  if(method == "C5.0"){
    return(expand.grid(
      trials = c(1, 5, 10),
      model  = "tree",
      winnow = c(TRUE, FALSE)
    ))
  }
  if(method == "knn"){
    # Odd ks to avoid ties; small-to-moderate neighborhood sizes
    return(expand.grid(k = c(3, 5, 7, 9, 11)))
  }
  if(method == "rpart"){
    # Coarse cp sweep across low/med/high regularization
    return(expand.grid(cp = seq(0.001, 0.1, length = 10)))
  }
  if(method == "svmLinear"){
    return(expand.grid(C = c(0.25, 0.5, 1, 2, 4)))
  }
  if(method == "xgbTree"){
    return(expand.grid(
      nrounds          = c(100, 300, 500),
      max_depth        = c(3, 6, 9),
      eta              = c(0.01, 0.1, 0.3),
      gamma            = 0,            # fixed default
      colsample_bytree = 0.8,          # fixed default
      min_child_weight = 1,            # fixed default
      subsample        = 0.8           # fixed default
    ))
  }

  if(method == "ranger"){
    n_features <- ncol(train_data) - 1
    return(expand.grid(
      mtry          = unique(round(seq(n_features * 0.2, n_features * 0.9, length.out = 3))),
      splitrule     = c("gini", "extratrees"),
      min.node.size = c(1, 10),
      stringsAsFactors = FALSE
    ))
  }
  if(method == "pam"){
    # Thresholds of pamr on the training samples, without the smallest and the largest, as caret's default grid
    x <- t(as.matrix(train_data[setdiff(names(train_data), "target")]))
    invisible(utils::capture.output(fit <- pamr::pamr.train(list(x = x, y = train_data$target))))
    th <- fit$threshold[-c(1, length(fit$threshold))]
    return(data.frame(threshold = unique(signif(seq(min(th), max(th), length.out = 5), 3))))
  }
  if(method == "spls"){
    n_features <- ncol(train_data) - 1
    return(expand.grid(K = unique(pmin(1:3, n_features)), eta = c(0.1, 0.5, 0.9), kappa = 0.5))
  }
  if(method == "sda"){
    return(expand.grid(diagonal = c(FALSE, TRUE), lambda = c(0.1, 0.5, 0.9)))
  }
  if(method == "naive_bayes"){
    return(expand.grid(laplace = 0, usekernel = c(FALSE, TRUE), adjust = 1))
  }

  stop(paste("No grid defined for method:", method))
}


#' Seeds of the model fits
#'
#' \code{fit_seed()}: seed of the fit of one hyperparameter setting in one fold (\code{fold} = position of the fold in
#' the folds, \code{setting} = row of the grid), or of the final fits (\code{fold = 0, setting = 0}), from the base
#' seed of the run. \code{caret_seeds()}: the same seeds as caret's \code{trainControl(seeds = )} (one vector per
#' resample, then the final fit), so that a model gets the same seed with and without a fold construction function.
#' \code{fold_index()}: position of a fold built by a fold construction function among the folds (by its name, or
#' its order when it has none). \code{caret_setting_index()}: for each row of a grid, the fit of caret's resamples
#' that gives its predictions (models with submodels, e.g. xgbTree with fewer \code{nrounds} or glmnet with other
#' \code{lambda}, are fitted once per combination of their other hyperparameters), whose seed it takes.
#'
#' @keywords internal
fit_seed <- function(seed, fold, setting) as.integer(seed + 10000 * fold + setting)

#' @rdname fit_seed
#' @keywords internal
caret_seeds <- function(seed, n_folds, n_settings) {
  c(lapply(seq_len(n_folds), function(b) fit_seed(seed, b, seq_len(n_settings))), list(fit_seed(seed, 0, 0)))
}

#' @rdname fit_seed
#' @keywords internal
fold_index <- function(fold, folds, default) {
  b <- match(fold$fold_name, names(folds))
  if (length(b) == 1 && !is.na(b)) b else default
}

#' @rdname fit_seed
#' @keywords internal
caret_setting_index <- function(method, grid) {
  model <- if (identical(method, "xgbTree")) xgbtree_model() else if (identical(method, "spls")) spls_model() else
    caret::getModelInfo(method, regex = FALSE)[[1]]
  if (!is.function(model$loop) || nrow(grid) < 2) return(seq_len(nrow(grid)))
  info <- model$loop(grid)
  keys <- setdiff(names(info$loop), unique(unlist(lapply(info$submodels, names))))
  if (length(keys) == 0) return(rep(1L, nrow(grid)))
  id <- function(d) do.call(paste, c(unname(as.list(d[keys])), sep = "\r"))
  match(id(grid), id(info$loop))
}

#' CV metrics of a model, or NULL when none of its hyperparameter combinations has class probabilities in every fold
#'
#' Such a model (e.g. an SVM whose probabilities cannot be fitted in small folds)
#' is excluded with a warning instead of stopping the run; any other error still stops it.
#'
#' @keywords internal
cv_metrics_or_null <- function(model, metric, hyperparameters, name) {
  tryCatch(calculate_cv_metrics(model, metric, hyperparameters), pipeml_no_valid_setting = function(e) {
    warning(name, " is excluded: no hyperparameter combination could compute class probabilities in every fold.",
            call. = FALSE)
    NULL
  })
}
