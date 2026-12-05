
utils::globalVariables(c(
  "obs", "yes", "AUROC", "AUPRC", "Precision", "F1", "MCC", "Kappa", "AccuracySD",
  "KappaSD", "features", "Overall", "importance", "weighted_importance", "Category",
  "Trait", "dataset", "Models", "binomial", "Actual", "Prediction", ".outcome",
  "Median_AUROC", "Median_AUPRC", "SD_AUROC", "SD_AUPRC", "Mean_AUROC", "Mean_AUPRC", "Mean_Accuracy", "SD_Accuracy",
  "resample", "rowIndex", "Samples", "color.roc", "color.prc", "Folder", "AUC_roc",
  "AUC_prc", "Cohort", "medianAUROC", "medianAUPRC", "fpr", ".",
  "Value", "feature", "shap_value", "mean_shap", "direction", "seed",
  "tp", "fp", "fn", "is_yes", "calibrated_yes", "model", "pred", "no", "Resample", "Sensitivity",
  "Specificity", "Accuracy", "value", "job",
  "metrics",
  "Accuracy_resample",
  "Kappa_resample",
  "MAD_AUROC",
  "MAD_AUPRC",
  "MAD_Accuracy",
  "c_index",
  "c_index_median",
  "Median_CINDEX",
  "MAD_CINDEX",
  "time",
  "event",
  ".config_id",
  ".pred",
  "n_resamples",
  "parameter_i", "mean_importance", "sd_importance",
  "color_label", "sens_lower", "sens_upper",
  "color_label_prc", "prec_lower", "prec_upper",
  "color_label_roc", "auc_lower", "auc_upper", "auprc_lower",
  "auprc_upper"
))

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
#'   and model selection: \code{"AUROC"} (default) or \code{"AUPRC"}.
#' @param file_name Character. File name used when saving output plots in the
#'   \code{Results/} directory.
#' @param LODO Logical. If \code{TRUE}, the folds are stratified by cohort and by \code{target}
#'   (for Leave-One-Dataset-Out analyses). \code{train_data} must then contain a column named
#'   \code{dataset} with the cohort of each sample; it is removed before training.
#' @param ncores Integer. Number of cores used for parallel computation.
#'   If \code{NULL} (default), the computation is sequential. Not used when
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
#' @param seed Integer. Random seed set before the folds are drawn, so fold assignment and model
#'   fitting are reproducible. \code{NULL} leaves the random number generator untouched.
#' @param preprocess Logical. If \code{TRUE} (default), near-zero variance and highly correlated features are
#'   removed with \code{preprocess_features()}: once on all training samples before the cross-validation, or,
#'   with \code{fold_construction_fun}, on the training part of each fold and on the final training set.
#' @param inner_cv Character. \code{"kfold"} (default): folds from \code{k_folds} and \code{n_rep} (stratified by
#'   cohort with \code{LODO = TRUE}). \code{"leave_one_cohort_out"}: one fold per cohort of the \code{dataset}
#'   column, trained on the other cohorts and validated on that cohort; \code{k_folds}, \code{n_rep} and
#'   \code{LODO} are not used.
#' @param cv_summary Character. How the metric of each hyperparameter combination and of each model is summarized
#'   across the cross-validation folds to select them: \code{"median"} (default) or \code{"mean"} (mean of the
#'   per-fold values, each fold weighted equally whatever its size).
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{Model}: the selected machine learning model, trained on all training samples
#'   \item \code{ML_Models}: all trained machine learning models (models that predict the same value for all
#'     training samples are excluded)
#'   \item \code{AUROC_median}, \code{AUPRC_median}: median and MAD (with \code{cv_summary = "mean"}: mean and SD)
#'     of the cross-validation AUROC and AUPRC of each model
#'   \item \code{Custom_output}: output of \code{fold_construction_fun} for the selected model (only with a custom function)
#' }
#'
#' @keywords internal
#' @importFrom caret train trainControl
compute_k_fold_CV = function(train_data, k_folds, n_rep, metric = "AUROC", file_name = NULL, LODO = FALSE,
                             ncores = NULL, return = FALSE, fold_construction_fun = NULL,
                             fold_construction_args_fixed = NULL,
                             fold_construction_args_tunable = NULL,
                             seed = 123, preprocess = TRUE, inner_cv = "kfold", cv_summary = "median"){

  ensure_caret() # the "knn" model needs caret attached (see ensure_caret())
  if (!is.null(seed)) set.seed(seed)

  ml_methods_names <- c("treebag", "rf", "C5.0",
                        "glmnet", "knn", "rpart", "lasso", "ridge",
                        "svmRadial", "svmLinear", "xgbTree")

  if(!(length(metric) == 1 && metric %in% c("AUROC", "AUPRC"))){
    stop("The metric assigned is not supported. Choose either \"AUROC\" or \"AUPRC\".")
  }

  ######### Machine Learning models

  ######### Stratify K fold cross-validation
  if(inner_cv == "leave_one_cohort_out"){
    multifolds = construct_leave_one_cohort_out_folds(train_data, 'dataset', 'target')
    train_data = train_data %>% dplyr::select(-dataset)
  }else if(LODO == T){
    multifolds = construct_stratified_cohort_folds(train_data, 'dataset', 'target', k_folds = k_folds, n_rep = n_rep)
    train_data = train_data %>% dplyr::select(-dataset) #After creating multifolds we remove this variable to be able to train
  }else{
    multifolds = caret::createMultiFolds(train_data[,'target'], k = k_folds, times = n_rep) #repeated folds
  }

  ### Implement parallelization
  if(is.null(ncores) == TRUE){
    threads = FALSE
  }else{
    threads = TRUE
  }

  if(is.null(fold_construction_fun)){ #No custom function provided, using normal CV

    custom_outputs = NULL

    # Preprocessing features (remove collinear variables and no-variance) on all training samples, before the CV
    if (preprocess) train_data <- cbind(preprocess_features(train_data[setdiff(names(train_data), "target")]), target = train_data$target)

    if(is.null(ncores) == F){
      cl <- parallel::makeCluster(ncores)
      doParallel::registerDoParallel(cl)
      on.exit({try(parallel::stopCluster(cl), silent = TRUE); unregister_dopar()}) # the cluster is released also on error
    }

    trainControl <- caret::trainControl(index = multifolds, method="repeatedcv", number=k_folds, repeats=n_rep, verboseIter = F, allowParallel = threads, classProbs = TRUE, savePredictions=T)

    ##################################################### ML models

    ################## Bagged CART
    fit.treebag <- caret::train(target~., data = train_data, method = "treebag", metric = "Accuracy",trControl = trainControl)

    ################## RF
    fit.rf <- caret::train(target~., data = train_data, method = "rf", metric = "Accuracy",trControl = trainControl)

    ################## C5.0
    fit.c50 <- caret::train(target~., data = train_data, method = "C5.0", metric = "Accuracy",trControl = trainControl)

    ################## GLMNET - Regularized Logistic Regression (Elastic net)
    fit.glmnet <- caret::train(target~., data = train_data, method="glmnet", metric="Accuracy",trControl=trainControl)

    ################## KNN - k-Nearest Neighbors
    fit.knn <- caret::train(target~., data = train_data, method="knn", metric="Accuracy",trControl=trainControl)

    ################## CART - Classification and Regression Trees (CART),
    fit.cart <- caret::train(target~., data = train_data, method="rpart", metric="Accuracy",trControl=trainControl)

    ################## Regularized Lasso
    fit.lasso <- caret::train(target~., data = train_data, method="glmnet", metric="Accuracy",trControl=trainControl, tuneGrid = expand.grid(alpha = 1, lambda = 10^seq(-3, 0, length = 20)))

    ################## Ridge regression
    fit.ridge <- caret::train(target~., data = train_data, method="glmnet", metric="Accuracy",trControl=trainControl, tuneGrid = expand.grid(alpha = 0, lambda = 10^seq(-3, 0, length = 20)))

    ################## Support Vector Machine with Radial Kernel
    fit.svm_radial <- caret::train(target ~ ., data = train_data, method = "svmRadial", metric = "Accuracy", trControl = trainControl)

    ################## Support Vector Machine with Linear Kernel
    fit.svm_linear <- caret::train(target ~ ., data = train_data, method = "svmLinear", metric = "Accuracy", trControl = trainControl)

    ################## XGboost
    # param_grid <- expand.grid(
    #   nrounds = seq(from = 200, to = nrounds, by = 50),
    #   eta = c(0.025, 0.05, 0.1, 0.3),
    #   max_depth = c(2, 3, 4, 5, 6),
    #   gamma = 0,
    #   colsample_bytree = 1,
    #   min_child_weight = 1,
    #   subsample = 1
    # )

    #### Set allowParallel = F
    #Disable parallelization in xgbTree cause the xgboost algorithm has its own internal parallelization, controlled by the nthread parameter - it uses this to speed up tree construction within a single model.
    #The caret package, on the other hand, can parallelize between models - for example, it can train different cross-validation folds or hyperparameter combinations at the same time if a parallel backend is registered
    #https://stackoverflow.com/questions/39528392/parallel-processing-with-xgboost-and-caret
    #If both are ON it can slower performance (lead to over-parallelization and CPU contention)
    trainControl <- caret::trainControl(index = multifolds, method="repeatedcv", number=k_folds, repeats=n_rep, verboseIter = F, allowParallel = F, classProbs = TRUE, savePredictions=T)

    invisible(utils::capture.output({fit.xgbTree <- caret_train(target~., data=train_data, method="xgbTree", metric = "Accuracy", trControl=trainControl)}, type = "output"))

    if(is.null(ncores) == F){
      parallel::stopCluster(cl)  # stop the cluster after parallel execution
      unregister_dopar() #Stop Dopar from running in the background
    }

    # Store models in a named list
    models <- list(
      BAG = fit.treebag,
      RF = fit.rf,
      C50 = fit.c50,
      GLMNET = fit.glmnet,
      KNN = fit.knn,
      CART = fit.cart,
      LASSO = fit.lasso,
      RIDGE = fit.ridge,
      SVM_radial = fit.svm_radial,
      SVM_linear = fit.svm_linear,
      XGboost = fit.xgbTree
    )

  }else{

    # Fold files left in Results/ by an interrupted run would be read below as extra resamples: remove them first
    invisible(file.remove(list.files("Results", pattern = "^fold_.*\\.rds$", full.names = TRUE)))

    # Custom fold construction (is running in parallel)
    do.call(fold_construction_fun, c(list(data = train_data, folds = multifolds), fold_construction_args_fixed, fold_construction_args_tunable))

    ### Extract the file names of the folds
    result_files <- list.files("Results", pattern = "^fold_.*\\.rds$", full.names = TRUE)
    fold_data = vector("list", length(result_files))

    # Fold with the fewest features built by the custom function (after preprocessing, as the models are trained on
    # the preprocessed features): the rf grid is sized from it, so the grid is the same in all folds and valid in
    # all of them
    grid_data <- NULL
    for (f in result_files) {
      result <- readRDS(f)
      if (is.null(fold_construction_args_tunable)) result <- list(result)
      for (r in result) {
        if (preprocess) r[["train_data"]] <- cbind(preprocess_features(r[["train_data"]][setdiff(names(r[["train_data"]]), "target")]),
                                                   target = r[["train_data"]]$target)
        if (is.null(grid_data) || ncol(r[["train_data"]]) < ncol(grid_data)) grid_data <- r[["train_data"]]
      }
    }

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

          # Preprocessing features (remove collinear variables and no-variance)
          if (preprocess) train_data_i <- cbind(preprocess_features(train_data_i[setdiff(names(train_data_i), "target")]), target = train_data_i$target)

          # Replace in original train/test datasets
          result[[parameter_i]][["train_data"]] <- train_data_i
          result[[parameter_i]][["test_data"]]  <- test_data_i[, setdiff(colnames(train_data_i), "target"), drop = FALSE]

          # Run all ML methods for this parameter configuration
          models <- lapply(
             ml_methods_names,
             function(method) {
               tune_grid <- get_tune_grid(method, grid_data)

               model_name <- if (method %in% c("lasso", "ridge")) "glmnet" else method

               do.call(compute_custom_k_fold_CV,
                         list(processed_folds = result[[parameter_i]],
                              ml_method = model_name,
                              tuneGrid = tune_grid))
            }
        )

        models_all_params[[parameter_i]] <- models
      }

      # Store all parameter results for this fold
      models_all_folds[[fold_i]] <- models_all_params

      }else { # Custom function does not have hyperparams to tune --> fold_construction_args_tunable != NULL
        train_data_i <- result[["train_data"]]
        test_data_i <- result[["test_data"]]

        # Preprocessing
        if (preprocess) train_data_i <- cbind(preprocess_features(train_data_i[setdiff(names(train_data_i), "target")]), target = train_data_i$target)

        # Replace
        result[["train_data"]] = train_data_i
        result[["test_data"]] = test_data_i[, setdiff(colnames(train_data_i), "target"), drop = FALSE]

        models = lapply(
          ml_methods_names,
          function(method){

            tune_grid <- get_tune_grid(method, grid_data)

            model_name <- if (method %in% c("lasso", "ridge")) "glmnet" else method

            # Custom CV validation and hyperparameter tuning
            do.call(compute_custom_k_fold_CV,
                    list(processed_folds = result,
                         ml_method = model_name,
                         tuneGrid = tune_grid))


          }
        )

        models_all_folds[[fold_i]] <- models
      }
    }

    file.remove(result_files) ## Delete the files after using them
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

    model_names <- c(
      BAG = "treebag",
      RF = "rf",
      C50 = "C5.0",
      GLMNET = "glmnet",
      KNN = "knn",
      CART = "rpart",
      LASSO = "lasso",
      RIDGE = "ridge",
      SVM_radial = "svmRadial",
      SVM_linear = "svmLinear",
      XGboost = "xgbTree"
    )

    # With and without tunable arguments: the final training set is built (and preprocessed) once below, with the
    # bestTune selected by `metric`
    models = agg
    names(models) <- names(model_names)

  }

  ####### Optimized based on metric (AUROC or AUPRC)
  if(metric == "AUROC" || metric == "AUPRC"){

    if(is.null(fold_construction_fun)){

      hyperparams <- list(
        BAG = "parameter", # no hyperparameters: the predictions have a `parameter` column with "none"
        RF = "mtry",
        C50 = c("trials", "model", "winnow"),
        GLMNET = c("alpha", "lambda"),
        KNN = "k",
        CART = "cp",
        LASSO = c("alpha", "lambda"),
        RIDGE = c("alpha", "lambda"),
        SVM_radial = c("sigma", "C"),
        SVM_linear = "C",
        XGboost = c("nrounds", "max_depth", "eta", "gamma", "colsample_bytree", "min_child_weight", "subsample")
      )

      # Iterate over models
      models <- lapply(names(models), function(name) {
        model <- models[[name]]
        names(model)[names(model) == "pred"] <- "Prediction_folds"
        names(model)[names(model) == "results"] <- "Results_folds"
        names(model)[names(model) == "resample"] <- "Resample_matrix"

        res <- calculate_cv_metrics(model, metric, hyperparams[[name]], summary = cv_summary)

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
          method = temp$method,
          trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = FALSE),
          tuneGrid = temp$bestTune
        )

        # Return caret-like object
        model$results = temp$results
        model$pred = temp$pred
        model$resample = temp$resample
        model$bestTune = temp$bestTune

        return(model)
      })

      names(models) <- names(hyperparams) # lapply() over names(models) above strips names, restore them
      custom_outputs = NULL

    }else{ #### There is custom fold function

      if(!is.null(fold_construction_args_tunable)){
        hyperparams <- list(
          BAG = names(fold_construction_args_tunable),
          RF = c("mtry",names(fold_construction_args_tunable)),
          C50 = c("trials", "model", "winnow", names(fold_construction_args_tunable)),
          GLMNET = c("alpha", "lambda", names(fold_construction_args_tunable)),
          KNN = c("k", names(fold_construction_args_tunable)),
          CART = c("cp",names(fold_construction_args_tunable)),
          LASSO = c("alpha", "lambda", names(fold_construction_args_tunable)),
          RIDGE = c("alpha", "lambda", names(fold_construction_args_tunable)),
          SVM_radial = c("sigma", "C", names(fold_construction_args_tunable)),
          SVM_linear = c("C", names(fold_construction_args_tunable)),
          XGboost = c("nrounds", "max_depth", "eta", "gamma", "colsample_bytree", "min_child_weight", "subsample", names(fold_construction_args_tunable))
        )

        # Iterate over models and update everything
        updated_results <- lapply(names(models), function(name){
          res <- calculate_cv_metrics(models[[name]], metric, hyperparams[[name]], summary = cv_summary) #Re-tuned hyperparams based on a different metric than 'Accuracy'

          # Re-calculate training set based on new optimized hyperparams
          training_all <- do.call(
            fold_construction_fun,
            c(list(data = train_data, bestune = res$bestTune), fold_construction_args_fixed)
          )

          # Preprocess features
          training_set <- training_all[[1]]
          if (preprocess) training_set <- cbind(preprocess_features(training_set[setdiff(names(training_set), "target")]), target = training_set$target)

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

          list(
            Model = model,
            training_set = training_set,
            custom_output = c(training_all[[2]], list("Parameters" = training_all[[3]]))
          )
        })

        names(updated_results) <- names(models)

        # Split into three lists
        models <- lapply(updated_results, `[[`, "Model")
        training_sets <- lapply(updated_results, `[[`, "training_set")
        custom_outputs <- lapply(updated_results, `[[`, "custom_output")

      }else{
        hyperparams <- list(
          BAG = "parameter", # no hyperparameters: the predictions have a `parameter` column with "none"
          RF = "mtry",
          C50 = c("trials", "model", "winnow"),
          GLMNET = c("alpha", "lambda"),
          KNN = "k",
          CART = "cp",
          LASSO = c("alpha", "lambda"),
          RIDGE = c("alpha", "lambda"),
          SVM_radial = c("sigma", "C"),
          SVM_linear = "C",
          XGboost = c("nrounds", "max_depth", "eta", "gamma", "colsample_bytree", "min_child_weight", "subsample")
        )

        # Iterate over models and update everything
        updated_results <- lapply(names(models), function(name){
          res <- calculate_cv_metrics(models[[name]], metric, hyperparams[[name]], summary = cv_summary) #Re-tuned hyperparams based on a different metric than 'Accuracy' (e.g. AUROC)

          ###### Re-calculate training set
          # Here res$bestTune only has the ML hyperparameters of the model (no feature parameters to tune): it is passed
          # as bestune only to tell the custom function to build the features on all training samples (bestune != NULL),
          # its values are not used to build them
          training_all <- do.call(
            fold_construction_fun,
            c(list(data = train_data, bestune = res$bestTune), fold_construction_args_fixed)
          )

          # Preprocess features
          training_set <- training_all[[1]]
          if (preprocess) training_set <- cbind(preprocess_features(training_set[setdiff(names(training_set), "target")]), target = training_set$target)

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

        # Split into three lists
        models <- lapply(updated_results, `[[`, "Model")
        training_sets <- lapply(updated_results, `[[`, "training_set")
        custom_outputs <- lapply(updated_results, `[[`, "custom_output")
      }
    }
  }

  ############### Collect ML models
  fit.treebag <- models$BAG
  fit.rf <- models$RF
  fit.c50 <- models$C50
  fit.glmnet <- models$GLMNET
  fit.knn <- models$KNN
  fit.cart <- models$CART
  fit.lasso <- models$LASSO
  fit.ridge <- models$RIDGE
  fit.svm_radial <- models$SVM_radial
  fit.svm_linear <- models$SVM_linear
  fit.xgbTree <- models$XGboost

  ############################################# These predictions on the full training data are used to discard models that predict a single constant value (see the filtering step below)

  if(is.null(fold_construction_fun)){

    ###Prediction with best tuned hyper-parameters (Missing to add platt scaling to calibrated probabilities (when tested it didnt converge, need to be checked)) See https://www.cs.cornell.edu/~alexn/papers/calibration.icml05.crc.rev3.pdf

    ###Bagged CART

    predictions.bag <- data.frame(stats::predict(fit.treebag, newdata = train_data, type = "prob")) %>% #Predictions using tuned model
      dplyr::select(yes) %>%
      dplyr::rename(BAG = yes)

    ###Random Forest

    predictions.rf = data.frame(stats::predict(fit.rf, newdata = train_data, type = "prob")) %>%
      dplyr::select(yes) %>%
      dplyr::rename(RF = yes) #Predictions of model (already ordered)

    ###C5.0

    predictions.c50 = data.frame(stats::predict(fit.c50$finalModel, newdata = train_data, type = "prob")) %>%
      dplyr::select(yes) %>%
      dplyr::rename(C50 = yes)  #Predictions of model (already ordered)

    ### GLMNET

    predictions.glmnet = stats::predict(fit.glmnet, newdata = train_data, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(GLMNET = yes)  #Predictions of model (already ordered)

    ### KNN

    predictions.knn = stats::predict(fit.knn, newdata = train_data, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(KNN = yes) #Predictions of model (already ordered)

    ## CART

    predictions.cart = stats::predict(fit.cart, newdata = train_data, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(CART = yes)  #Predictions of model (already ordered)

    ## Regularized Lasso

    predictions.lasso = stats::predict(fit.lasso, newdata = train_data, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(LASSO = yes)  #Predictions of model (already ordered)

    ## Ridge regression

    predictions.ridge = stats::predict(fit.ridge, newdata = train_data, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(RIDGE = yes)  #Predictions of model (already ordered)

    ## SVM radial

    predictions.svm_radial = stats::predict(fit.svm_radial, newdata = train_data, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(SVM_radial = yes)  #Predictions of model (already ordered)

    ## SVM linear

    predictions.svm_linear = stats::predict(fit.svm_linear, newdata = train_data, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(SVM_linear = yes)  #Predictions of model (already ordered)

    ## XGboost

    predictions.xgboost = stats::predict(fit.xgbTree, newdata = train_data, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(XGboost = yes)  #Predictions of model (already ordered)

  }else{ # Training data is calculated from custom functions

    ######## Bagged CART
    cat("\nRunning BAG....................\n")

    # Train model with bestTune from CV
    temp = fit.treebag
    fit.treebag <- caret::train(
      target ~ .,
      data = training_sets$BAG,
      method = "treebag",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.treebag$results = temp$Results_folds
    fit.treebag$pred = temp$Prediction_folds
    fit.treebag$resample = temp$Resample_matrix
    fit.treebag$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.bag = stats::predict(fit.treebag, newdata = training_sets$BAG, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(BAG = yes) #Predictions of model (already ordered)

    ######## RF
    cat("\nRunning RF....................\n")

    # Train model with bestTune from CV
    temp = fit.rf
    fit.rf <- caret::train(
      target ~ .,
      data = training_sets$RF,
      method = "rf",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.rf$results = temp$Results_folds
    fit.rf$pred = temp$Prediction_folds
    fit.rf$resample = temp$Resample_matrix
    fit.rf$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.rf = stats::predict(fit.rf, newdata = training_sets$RF, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(RF = yes) #Predictions of model (already ordered)

    ######## C5.0
    cat("\nRunning C50....................\n")

    # Train model with bestTune from CV
    temp = fit.c50
    fit.c50 <- caret::train(
      target ~ .,
      data = training_sets$C50,
      method = "C5.0",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.c50$results = temp$Results_folds
    fit.c50$pred = temp$Prediction_folds
    fit.c50$resample = temp$Resample_matrix
    fit.c50$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.c50 = stats::predict(fit.c50, newdata = training_sets$C50, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(C50 = yes) #Predictions of model (already ordered)

    ### GLMNET

    cat("\nRunning GLMNET....................\n")
    # Train model with bestTune from CV
    temp = fit.glmnet
    fit.glmnet <- caret::train(
      target ~ .,
      data = training_sets$GLMNET,
      method = "glmnet",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.glmnet$results = temp$Results_folds
    fit.glmnet$pred = temp$Prediction_folds
    fit.glmnet$resample = temp$Resample_matrix
    fit.glmnet$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.glmnet = stats::predict(fit.glmnet, newdata = training_sets$GLMNET, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(GLMNET = yes) #Predictions of model (already ordered)

    ### KNN

    cat("\nRunning KNN....................\n")
    # Train model with bestTune from CV
    temp = fit.knn
    fit.knn <- caret::train(
      target ~ .,
      data = training_sets$KNN,
      method = "knn",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.knn$results = temp$Results_folds
    fit.knn$pred = temp$Prediction_folds
    fit.knn$resample = temp$Resample_matrix
    fit.knn$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.knn = stats::predict(fit.knn, newdata = training_sets$KNN, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(KNN = yes) #Predictions of model (already ordered)

    ### CART

    cat("\nRunning CART....................\n")
    # Train model with bestTune from CV
    temp = fit.cart
    fit.cart <- caret::train(
      target ~ .,
      data = training_sets$CART,
      method = "rpart",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.cart$results = temp$Results_folds
    fit.cart$pred = temp$Prediction_folds
    fit.cart$resample = temp$Resample_matrix
    fit.cart$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.cart = stats::predict(fit.cart, newdata = training_sets$CART, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(CART = yes) #Predictions of model (already ordered)

    ## Regularized Lasso

    cat("\nRunning Lasso....................\n")
    # Train model with bestTune from CV
    temp = fit.lasso
    fit.lasso <- caret::train(
      target ~ .,
      data = training_sets$LASSO,
      method = "glmnet",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.lasso$results = temp$Results_folds
    fit.lasso$pred = temp$Prediction_folds
    fit.lasso$resample = temp$Resample_matrix
    fit.lasso$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.lasso = stats::predict(fit.lasso, newdata = training_sets$LASSO, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(LASSO = yes) #Predictions of model (already ordered)

    ## Ridge regression

    cat("\nRunning Ridge....................\n")
    # Train model with bestTune from CV
    temp = fit.ridge
    fit.ridge <- caret::train(
      target ~ .,
      data = training_sets$RIDGE,
      method = "glmnet",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.ridge$results = temp$Results_folds
    fit.ridge$pred = temp$Prediction_folds
    fit.ridge$resample = temp$Resample_matrix
    fit.ridge$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.ridge = stats::predict(fit.ridge, newdata = training_sets$RIDGE, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(RIDGE = yes) #Predictions of model (already ordered)

    ## SVM radial

    cat("\nRunning SVM radial....................\n")
    # Train model with bestTune from CV
    temp = fit.svm_radial
    fit.svm_radial <- caret::train(
      target ~ .,
      data = training_sets$SVM_radial,
      method = "svmRadial",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.svm_radial$results = temp$Results_folds
    fit.svm_radial$pred = temp$Prediction_folds
    fit.svm_radial$resample = temp$Resample_matrix
    fit.svm_radial$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.svm_radial = stats::predict(fit.svm_radial, newdata = training_sets$SVM_radial, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(SVM_radial = yes) #Predictions of model (already ordered)

    ### SVM linear

    cat("\nRunning SVM linear....................\n")
    # Train model with bestTune from CV
    temp = fit.svm_linear
    fit.svm_linear <- caret::train(
      target ~ .,
      data = training_sets$SVM_linear,
      method = "svmLinear",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = TRUE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.svm_linear$results = temp$Results_folds
    fit.svm_linear$pred = temp$Prediction_folds
    fit.svm_linear$resample = temp$Resample_matrix
    fit.svm_linear$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.svm_linear = stats::predict(fit.svm_linear, newdata = training_sets$SVM_linear, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(SVM_linear = yes) #Predictions of model (already ordered)

    ## XGboost

    cat("\nRunning XGboost....................\n")
    # Train model with bestTune from CV
    temp = fit.xgbTree
    fit.xgbTree <- caret_train(
      target ~ .,
      data = training_sets$XGboost,
      method = "xgbTree",
      trControl = trainControl(method = "none", classProbs = TRUE, allowParallel = FALSE),
      tuneGrid = temp$bestTune
    )

    # Return caret-like object
    fit.xgbTree$results = temp$Results_folds
    fit.xgbTree$pred = temp$Prediction_folds
    fit.xgbTree$resample = temp$Resample_matrix
    fit.xgbTree$bestTune = temp$bestTune

    # Predictions in trained model
    predictions.xgboost = stats::predict(fit.xgbTree, newdata = training_sets$XGboost, type = "prob") %>%
      data.frame() %>%
      dplyr::select(yes) %>%
      dplyr::rename(XGboost = yes) #Predictions of model (already ordered)

  }
  ############################################################## Save models

  ensembleResults <- list(BAG = fit.treebag,
                          RF = fit.rf,
                          C50 = fit.c50,
                          GLMNET = fit.glmnet,
                          KNN = fit.knn,
                          CART = fit.cart,
                          LASSO = fit.lasso,
                          RIDGE = fit.ridge,
                          SVM_radial = fit.svm_radial,
                          SVM_linear = fit.svm_linear,
                          XGboost = fit.xgbTree)

  ml_methods = list(BAG = "treebag",
                    RF = "rf",
                    C50 = "C5.0",
                    GLMNET = "glmnet",
                    KNN = "knn",
                    CART = "rpart",
                    LASSO = "glmnet",
                    RIDGE = "glmnet",
                    SVM_radial = "svmRadial",
                    SVM_linear = "svmLinear",
                    XGboost = "xgbTree")

  model_predictions = list(BAG = predictions.bag,
                           RF = predictions.rf,
                           C50 = predictions.c50,
                           GLMNET = predictions.glmnet,
                           KNN = predictions.knn,
                           CART = predictions.cart,
                           LASSO = predictions.lasso,
                           RIDGE = predictions.ridge,
                           SVM_radial = predictions.svm_radial,
                           SVM_linear = predictions.svm_linear,
                           XGboost = predictions.xgboost)

  #Remove models with same predictions across samples (not able to make distinction)
  model_predictions <- lapply(model_predictions, function(df) {
    df = df %>%
      dplyr::select(dplyr::where(~ dplyr::n_distinct(.) > 1))

    if(ncol(df) == 0){
      df = NULL
    }

    return(df)
  })

  model_predictions = Filter(Negate(is.null), model_predictions) #Discard not useful predictions
  ensembleResults = ensembleResults[names(model_predictions)] #Discard not useful models based on predictions

  if (length(ensembleResults) == 0) {
    stop("No model can be selected: every model predicts the same value for all training samples. ",
         "The features may not be informative for the outcome.\n")
  }

  #Clean memory
  rm(fit.treebag, fit.rf, fit.c50, fit.knn, fit.cart, fit.glmnet, fit.lasso, fit.ridge, fit.svm_radial, fit.svm_linear)
  gc()

  #Top model with best accuracy or AUC
  metrics = compute_cv_AUC(ensembleResults, file_name = file_name, AUC_type = metric, return = return, summary = cv_summary)

  top_model = metrics[["Top_model"]]
  AUROC_median = metrics[["AUROC"]]
  AUPRC_median = metrics[["AUPRC"]]

  model = ensembleResults[[top_model]]

  cat("Best ML model found: ", top_model, "\n")

  cat("Returning model trained\n")

  output = list("Model" = model, "ML_Models" = ensembleResults, "AUROC_median" = AUROC_median, "AUPRC_median" = AUPRC_median)

  if(!is.null(custom_outputs) && !is.null(custom_outputs[[top_model]])){ # custom output of the selected model (other models may have been excluded)
    output[[length(output)+1]] = custom_outputs[[top_model]]
    names(output)[length(output)] = "Custom_output"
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
compute_custom_k_fold_CV <- function(processed_folds, ml_method, tuneGrid) {

  train_data = processed_folds[["train_data"]]
  test_data = processed_folds[["test_data"]]

  all_preds = list()

  for (grid_row in seq(nrow(tuneGrid))) {
    # Extract hyperparameters
    hp <- tuneGrid[grid_row, , drop = FALSE]

    # Train model
    model <- suppressWarnings({caret_train(
      target ~ .,
      data = train_data,
      method = ml_method,
      trControl = caret::trainControl(method = "none", classProbs = TRUE, allowParallel = (ml_method != "xgbTree")),
      tuneGrid = hp,
      metric = "Accuracy"
    )})

    # Predict
    test_data <- test_data[, colnames(test_data) %in% model$coefnames, drop = FALSE]
    probs <- stats::predict(model, newdata = test_data, type = "prob")
    preds <- stats::predict(model, newdata = test_data)

    # Guard: when kernlab cannot fit the class probabilities of an SVM ("line search fails"), caret returns an NA
    # matrix with nrow(test_data) * n_classes rows (and the predicted classes may be NA too). Give them one row per
    # test sample, so this hyperparameter combination is excluded in calculate_cv_metrics() instead of stopping the run.
    # Inactive when the predictions have the expected size.
    if (NROW(probs) != nrow(test_data)) {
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


#' Train machine learning or survival models with custom cross-validation
#'
#' This function trains several machine learning models using repeated k-fold cross-validation,
#' with hyperparameter tuning, and supports both classification and survival tasks.
#' It allows flexible cross-validation schemes, including:
#' \itemize{
#'   \item Standard stratified k-fold cross-validation
#'   \item Leave-One-Dataset-Out (LODO) stratified folds by cohort
#'   \item User-defined custom fold construction via a \code{fold_construction_fun}
#' }
#'
#' The function supports both classification and survival analysis pipelines via
#' \code{task_type = "classification"} or \code{task_type = "survival"}.
#'
#' @param features_train A data frame with samples in rows and features in columns.
#' @param task_type Character. Prediction task type: \code{"classification"} or \code{"survival"}.
#' @param target_var Vector. Target variable for classification tasks: one value per sample, in the same order
#'   as the rows of \code{features_train}, without missing values.
#' @param trait.positive Value in \code{target_var} representing the positive class. All other values form the
#'   negative class.
#' @param time_var Numeric vector. Survival/follow-up time of each sample, in the same order as the rows of
#'   \code{features_train} (required for survival tasks).
#' @param event_var Vector. Event indicator of each sample (1 = event occurred, 0 = censored), in the same order
#'   as the rows of \code{features_train} (required for survival tasks).
#' @param metric Character. Performance metric for model selection and tuning (classification):
#'   \itemize{
#'     \item \code{"AUROC"} - area under the ROC curve (used when \code{NULL})
#'     \item \code{"AUPRC"} - area under the precision-recall curve
#'   }
#'   Survival models are always selected by the concordance index (C-index); \code{metric} is ignored.
#' @param k_folds Integer. Number of folds for cross-validation. Default: 10.
#' @param n_rep Integer. Number of repetitions for repeated CV. Default: 5.
#' @param LODO Logical. If \code{TRUE}, the cross-validation folds are stratified by cohort and outcome, for
#'   Leave-One-Dataset-Out analyses (train on some cohorts, test on a left-out one). The cohort is not used as
#'   a predictor.
#' @param batch_var Vector. Cohort/batch of each sample, in the same order as the rows of \code{features_train}.
#'   Required if \code{LODO = TRUE}. For classification, each cohort needs at least \code{k_folds} samples.
#' @param file_name Character. File name prefix used to save performance plots in \code{"Results/"}.
#' @param ncores Integer. Number of CPU cores for parallelization (cross-validation folds are processed in parallel).
#'   Default: \code{NULL} (sequential). For classification with \code{fold_construction_fun}, the models are
#'   trained sequentially and \code{ncores} is not used.
#' @param return Logical. Whether to save the cross-validation performance plots in \code{"Results/"}.
#'   Default: \code{FALSE}.
#' @param fold_construction_fun Function. Optional user-defined function for fold construction. It is called with
#'   \code{data} (the training features plus the outcome: a \code{target} column coded \code{"no"}/\code{"yes"} for
#'   classification, \code{time} and \code{event} columns for survival), \code{folds} and \code{bestune}. It must
#'   remove the outcome columns before building features. Must accept a \code{bestune} argument:
#'   \itemize{
#'     \item \code{bestune = NULL} - build the features of every fold (for every combination of the tunable
#'       arguments, if any) and save them. The function can run its own parallel workers for this.
#'     \item \code{bestune provided} - rebuild features on the full dataset using optimized parameters, and
#'       return a list with the features plus the outcome columns, any custom output, and \code{bestune}
#'       (with tunable arguments: a data frame with the selected values of these arguments).
#'   }
#'   The function should save each fold as \code{"Results/fold_<fold name>.rds"}, a list with:
#'   \itemize{
#'     \item \code{train_data} - training features plus the outcome columns
#'     \item \code{test_data} - test features (plus \code{time} and \code{event} for survival)
#'     \item \code{obs_test} - observed outcomes of the test samples, in the order of the rows of
#'       \code{test_data} (classification)
#'     \item \code{rowIndex} - row indices of the test samples in \code{data}
#'     \item \code{fold_name} - name of the fold
#'     \item \code{params} - data frame with the values of the tunable arguments used (only with tunable
#'       arguments)
#'   }
#'   With tunable arguments, the file of a fold contains a list with one such element per combination.
#' @param fold_construction_args_fixed List of arguments passed to \code{fold_construction_fun} that remain fixed across CV and final training.
#' @param fold_construction_args_tunable List of arguments passed to \code{fold_construction_fun} for hyperparameter tuning.
#' @param seed Integer. Random seed for reproducible cross-validation: it fixes the fold assignment and
#'   the randomness in model fitting (e.g. random forest, bagging, boosting), including when running in
#'   parallel with \code{ncores}. Default: \code{123}. Use \code{NULL} to leave the random number generator
#'   untouched. Randomness inside a user-supplied \code{fold_construction_fun} that runs its own parallel
#'   workers is not covered: seed those workers inside that function.
#' @param preprocess Logical. If \code{TRUE} (default), near-constant and highly correlated (|r| > 0.9)
#'   features are removed before training (see Details). The features must then be numeric. Use \code{FALSE}
#'   to train on the features as given.
#' @param inner_cv Character. Cross-validation used to tune the hyperparameters and select the model
#'   (classification):
#'   \itemize{
#'     \item \code{"kfold"} (default): repeated k-fold cross-validation (\code{k_folds}, \code{n_rep}), stratified
#'       by cohort with \code{LODO = TRUE}.
#'     \item \code{"leave_one_cohort_out"}: one fold per cohort of \code{batch_var}, trained on the other cohorts
#'       and validated on that cohort. \code{batch_var} is required (at least 2 cohorts, each with samples of both
#'       classes); \code{k_folds}, \code{n_rep} and \code{LODO} are not used.
#'   }
#' @param cv_summary Character. Summary of the cross-validation metric across folds used to select the
#'   hyperparameters and the model (classification): \code{"median"} (default) or \code{"mean"} (each fold
#'   weighted equally, whatever its size).
#'
#' @details
#' Classification trains and tunes 11 algorithms with \pkg{caret} (\code{treebag}, \code{rf}, \code{C5.0},
#' \code{glmnet}, lasso, ridge, \code{knn}, \code{rpart}, \code{svmRadial}, \code{svmLinear}, \code{xgbTree}).
#' Survival trains and tunes 6 models with \pkg{parsnip} and \pkg{censored} (Cox PH, elastic-net Cox,
#' parametric AFT, conditional inference tree, bagged CART, oblique random survival forest). The best model is
#' selected by the cross-validation \code{metric} (classification) or C-index (survival), and trained on all
#' training samples with its tuned hyperparameters.
#'
#' With \code{preprocess = TRUE}, near-constant features and, for each pair of features with an absolute
#' correlation above 0.9, one of the two are removed. The outcome is not used. Without
#' \code{fold_construction_fun}, this is done once on all training samples before the cross-validation, so the
#' folds and the final model use the same features. The test samples are not involved:
#' \code{compute_prediction()} keeps the features of the final model.
#'
#' When \code{fold_construction_fun} is provided, the features of each fold are built by that function, and
#' the preprocessing is done inside each fold: on the features built on the training part, keeping the same
#' features in the held-out part. The final model is trained on the features the function
#' builds on all training samples, preprocessed in the same way. See \code{vignette("a5_custom_folds", package = "pipeML")}.
#'
#' @return A named list:
#' \describe{
#'   \item{Model}{The selected model, trained on all training samples. Classification: a caret \code{train}
#'     object (tuned hyperparameters in \code{$bestTune}, performance per resample in \code{$resample}).
#'     Survival: a list with the fitted workflow (\code{$Model_object}), the tuned hyperparameters
#'     (\code{$bestTune}), the C-index per resample (\code{$Resample_matrix}, with the name of the model in its
#'     column \code{model}) and the training data (\code{$trainingData}).}
#'   \item{ML_Models}{All trained models. Classification: models that predict the same value for all training
#'     samples are excluded.}
#'   \item{AUROC_median, AUPRC_median}{Classification: median and MAD of the cross-validation AUROC and AUPRC
#'     of each model.}
#'   \item{C_index_median}{Survival: median cross-validation C-index of the selected model.}
#'   \item{Custom_output}{Only with \code{fold_construction_fun}: the custom output returned by that function
#'     on all training samples and, with tunable arguments, the selected feature parameters in \code{$Parameters}.}
#' }
#'
#' @examples
#' \dontrun{
#' # --- Classification ---
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' res <- compute_features.training.ML(features_train = X,
#'                                     target_var = data_example_classification$target,
#'                                     task_type = "classification",
#'                                     trait.positive = "1",
#'                                     metric = "AUROC",
#'                                     k_folds = 5,
#'                                     n_rep = 2,
#'                                     ncores = 2)
#' res$Model
#' res$AUROC_median
#'
#' # --- Survival ---
#' data(data_example_survival)
#' X <- data_example_survival[, setdiff(colnames(data_example_survival), c("time", "status"))]
#' res_survival <- compute_features.training.ML(features_train = X,
#'                                              task_type = "survival",
#'                                              time_var = data_example_survival$time,
#'                                              event_var = data_example_survival$status,
#'                                              k_folds = 5,
#'                                              n_rep = 2,
#'                                              ncores = 2)
#' unique(res_survival$Model$Resample_matrix$model) # selected model
#' res_survival$C_index_median
#' }
#'
#' @export
compute_features.training.ML = function(features_train, task_type = c("classification", "survival"), target_var = NULL, trait.positive = NULL,
                                        time_var = NULL, event_var = NULL, metric = NULL, k_folds = 10, n_rep = 5, LODO = FALSE,
                                        batch_var = NULL, file_name = NULL, ncores = NULL, return = FALSE,
                                        fold_construction_fun = NULL, fold_construction_args_fixed = NULL, fold_construction_args_tunable = NULL,
                                        seed = 123, preprocess = TRUE, inner_cv = c("kfold", "leave_one_cohort_out"),
                                        cv_summary = c("median", "mean")){

  inner_cv <- match.arg(inner_cv)
  cv_summary <- match.arg(cv_summary)

  # ---------------------------------------------------------------------------
  # Validate task_type and required arguments
  # ---------------------------------------------------------------------------

  if (length(task_type) != 1) {
    stop("`task_type` must be provided: either 'classification' or 'survival'.\n")
  }

  if (task_type == "classification") {
    if (is.null(target_var) || is.null(trait.positive)) {
      stop("For classification, both `target_var` and `trait.positive` must be provided.\n")
    }
    if (anyNA(target_var)) {
      stop("`target_var` contains missing values (NA). Remove those samples from `features_train` and `target_var`.\n")
    }
    if (!trait.positive %in% target_var || all(target_var == trait.positive)) {
      stop("`target_var` must contain samples with and without `trait.positive` ('", trait.positive, "'). Values found: ",
           paste(unique(target_var), collapse = ", "), ".\n")
    }
    if (is.null(metric)) metric <- "AUROC"
  } else if (task_type == "survival") {
    if (is.null(time_var) || is.null(event_var)) {
      stop("For survival, both `time_var` and `event_var` must be provided.\n")
    }
    # as.numeric() on a factor returns the position of the levels (1/2), not the 0/1 values
    if (is.factor(event_var)) event_var <- suppressWarnings(as.numeric(as.character(event_var)))
    if (!all(event_var %in% c(0, 1))) {
      stop("`event_var` must be coded 1 = event, 0 = censored, without missing values.\n")
    }

    if (!is.null(metric)) {
      warning("`metric` was set, but the task is survival. The metric argument will be ignored.\n")
    }

  } else {
    stop("Invalid task_type. Must be either 'classification' or 'survival'.\n")
  }

  if (isTRUE(LODO) && is.null(batch_var)) {
    stop("When `LODO = TRUE`, `batch_var` (the cohort of each sample) must be provided.\n")
  }

  if (inner_cv == "leave_one_cohort_out" && is.null(batch_var)) {
    stop("When `inner_cv = \"leave_one_cohort_out\"`, `batch_var` (the cohort of each sample) must be provided.\n")
  }

  if (task_type == "survival" && (inner_cv != "kfold" || cv_summary != "median")) {
    stop("`inner_cv = \"leave_one_cohort_out\"` and `cv_summary = \"mean\"` are only available for classification.\n")
  }


  # ---------------------------------------------------------------------------
  # === CASE 1: CLASSIFICATION TASK ==========================================
  # ---------------------------------------------------------------------------

  if (task_type == "classification") {

    #Set training set for classification
    train_data = features_train %>%
      data.frame() %>%
      dplyr::mutate(Trait = target_var,
                    target = as.factor(ifelse(Trait == trait.positive, 'yes', 'no'))) %>%
      dplyr::select(-Trait)

    train_data$target <- factor(train_data$target, levels = c("no", "yes"))  # Order, just in case to ensure positive class is not well defined

    if(LODO == T || inner_cv == "leave_one_cohort_out"){
      train_data = train_data %>%
        dplyr::mutate(dataset = batch_var)
    }

    #Cross-validation training
    training = compute_k_fold_CV(train_data, k_folds = k_folds, n_rep = n_rep, metric = metric,
                                 file_name = file_name, LODO = LODO, ncores = ncores, return= return,
                                 fold_construction_fun = fold_construction_fun, fold_construction_args_fixed = fold_construction_args_fixed,
                                 fold_construction_args_tunable = fold_construction_args_tunable,
                                 seed = seed, preprocess = preprocess, inner_cv = inner_cv, cv_summary = cv_summary)

  }

  # ---------------------------------------------------------------------------
  # === CASE 2: SURVIVAL ANALYSIS TASK =======================================
  # ---------------------------------------------------------------------------
  else if (task_type == "survival"){

    #Prepare training data
    train_data <- features_train %>%
      data.frame() %>%
      dplyr::mutate(
        time  = time_var, ## standarize names
        event = as.numeric(event_var) ## standarize names
      )

    if (LODO == TRUE) {
      train_data = train_data %>%
        dplyr::mutate(dataset = batch_var)
    }

    #Split into features + outcomes
    df_outcome  <- train_data %>% dplyr::select(time, event)
    df_features <- train_data %>% dplyr::select(-time, -event)

    #Run survival cross-validation and tuning
    training = compute_k_fold_CV_survival(
      df_features = df_features,
      df_outcome  = df_outcome,
      outcome_col = "time",
      event_col   = "event",
      k_folds = k_folds,
      n_rep = n_rep,
      ncores = ncores,
      LODO = LODO,
      batch_id = if (isTRUE(LODO)) "dataset" else NULL, # cohort column added above
      file_name   = file_name,
      return = return,
      fold_construction_fun = fold_construction_fun,
      fold_construction_args_fixed = fold_construction_args_fixed,
      fold_construction_args_tunable = fold_construction_args_tunable,
      seed = seed, preprocess = preprocess
    )

  }

  return(training)

}

#' Train and evaluate machine learning models for classification or survival analysis
#'
#' This function trains and evaluates machine learning models using cross-validation on training data
#' and then evaluates performance on independent test data. It supports both **classification** and
#' **survival analysis** tasks, including hyperparameter tuning and cohort-based
#' (Leave-One-Dataset-Out, LODO) validation. For survival models, it computes the **C-index**
#' and, with \code{return = TRUE}, generates Kaplan-Meier plots stratified by predicted risk.
#'
#' @param features_train A data frame or matrix of predictor variables used for training
#'   (rows = samples, columns = features).
#' @param features_test A data frame or matrix of predictor variables used for testing.
#' @param coldata A data frame containing outcome information. Its row names must include
#'   those of \code{features_train} and \code{features_test}: the outcome of each sample is taken by row name.
#' @param task_type Character. Type of task: \code{"classification"} or \code{"survival"}.
#' @param trait Character. Column name in \code{coldata} used as the target variable
#'   (required for classification tasks).
#' @param trait.positive Value in \code{trait} that represents the positive class (classification only).
#'   Ensures all performance metrics and interpretability analyses consistently treat the correct class as positive.
#' @param time_var Character. Column name in \code{coldata} containing survival/follow-up time (required for survival tasks).
#' @param event_var Character. Column name in \code{coldata} indicating event occurrence
#'   (1 = event occurred, 0 = censored; required for survival tasks).
#' @param metric Character. Performance metric used for model tuning and selection:
#'   \itemize{
#'     \item Classification: \code{"AUROC"} (default) or \code{"AUPRC"}.
#'     \item Survival: evaluated using concordance index (C-index).
#'   }
#' @param k_folds Integer. Number of folds for cross-validation. Default: 10.
#' @param n_rep Integer. Number of repetitions for cross-validation. Default: 5.
#' @param LODO Logical. If \code{TRUE}, the cross-validation folds are stratified by cohort and outcome (see
#'   \code{compute_features.training.ML()}).
#' @param batch_id Character. Column name in \code{coldata} with the cohort/batch of each sample (required if
#'   \code{LODO = TRUE}). The cross-validation folds are then stratified by cohort and outcome.
#' @param file_name Character. Base name used to save plots/results under \code{Results/}. For survival tasks,
#'   Kaplan-Meier plots are saved as \code{"Results/Survival_KM_<file_name>.pdf"}.
#' @param ncores Integer. Number of CPU cores for parallelization (cross-validation folds are processed in parallel).
#'   Default: \code{NULL} (sequential). For classification with \code{fold_construction_fun}, the models are
#'   trained sequentially and \code{ncores} is not used.
#' @param fold_construction_fun Function. Optional custom function to construct cross-validation folds.
#'   Must accept a \code{bestune} argument internally to inject optimized hyperparameters. Used for both
#'   classification and survival. \code{features_test} is used as given: it must contain the features built by
#'   this function (e.g. the test samples projected onto the structure learned on the training samples).
#' @param fold_construction_args_fixed List. Fixed arguments passed to \code{fold_construction_fun} for both CV and final training.
#' @param fold_construction_args_tunable List. Arguments passed to \code{fold_construction_fun} defining hyperparameters to explore during CV.
#' @param return Logical. Whether to save the plots in \code{Results/}. Default: \code{FALSE}.
#' @param seed Integer. Random seed for reproducible cross-validation (fold assignment and model fitting,
#'   including parallel runs). Default: \code{123}. Use \code{NULL} to leave the random number generator
#'   untouched. See \code{compute_features.training.ML()} for details.
#' @param preprocess Logical. If \code{TRUE} (default), near-constant and highly correlated (|r| > 0.9)
#'   features are removed from the training features before training. Use \code{FALSE} to train on the features
#'   as given. See \code{compute_features.training.ML()} for details.
#'
#' @details
#' For **classification tasks**, the function performs repeated k-fold cross-validation
#' with hyperparameter tuning, followed by evaluation on the test set. ROC and PR curves are generated.
#'
#' For **survival tasks**, it performs model selection using the C-index, refits the best model
#' on the full training data and evaluates the C-index on the test set. With \code{return = TRUE}, Kaplan-Meier
#' curves of the test samples split at the median predicted risk are saved, with the C-index and log-rank test
#' p-value.
#'
#' @return A named list:
#' \describe{
#'   \item{Model}{The output of \code{compute_features.training.ML()} on the training set (the selected model
#'     is \code{$Model$Model}).}
#'   \item{AUC}{Classification: AUROC and AUPRC on the test set, with bootstrap confidence intervals (see
#'     \code{compute_prediction()}).}
#'   \item{Metrics}{Classification: threshold-based performance metrics on the test set.}
#'   \item{Prediction}{Predicted class probabilities (classification) or risk scores (survival) of the test samples.}
#'   \item{Curve_bands}{Classification: pointwise 95% bootstrap bands around the ROC and precision-recall curves.}
#'   \item{C_index}{Survival: C-index on the test set.}
#' }
#'
#' @examples
#' \dontrun{
#' # --- Classification ---
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' set.seed(123)
#' train_idx <- caret::createDataPartition(data_example_classification$target, p = 0.7, list = FALSE)
#' res <- compute_features.ML(features_train = X[train_idx, ],
#'                            features_test = X[-train_idx, ],
#'                            coldata = data_example_classification,
#'                            task_type = "classification",
#'                            trait = "target",
#'                            trait.positive = "1",
#'                            k_folds = 5,
#'                            n_rep = 2,
#'                            ncores = 2)
#' res$AUC
#'
#' # --- Survival ---
#' data(data_example_survival)
#' X <- data_example_survival[, setdiff(colnames(data_example_survival), c("time", "status"))]
#' set.seed(123)
#' train_idx <- caret::createDataPartition(data_example_survival$status, p = 0.7, list = FALSE)
#' res_survival <- compute_features.ML(features_train = X[train_idx, ],
#'                                     features_test = X[-train_idx, ],
#'                                     coldata = data_example_survival,
#'                                     task_type = "survival",
#'                                     time_var = "time",
#'                                     event_var = "status",
#'                                     k_folds = 5,
#'                                     n_rep = 2,
#'                                     ncores = 2)
#' res_survival$C_index
#' }
#'
#' @export
compute_features.ML <- function(features_train, features_test, coldata,
                                task_type = c("classification", "survival"),
                                trait = NULL, trait.positive = NULL,
                                time_var = NULL, event_var = NULL,
                                metric = "AUROC",
                                k_folds = 10, n_rep = 5, LODO = FALSE,
                                batch_id = NULL, file_name = NULL, ncores = NULL,
                                return = FALSE,
                                fold_construction_fun = NULL,
                                fold_construction_args_fixed = NULL,
                                fold_construction_args_tunable = NULL,
                                seed = 123, preprocess = TRUE){

  # ---------------------------------------------------------------------------
  # Validate task_type and required arguments
  # ---------------------------------------------------------------------------

  if (length(task_type) != 1 || !task_type %in% c("classification", "survival")) {
    stop("`task_type` must be provided: either 'classification' or 'survival'.\n")
  }

  if (task_type == "classification" && (is.null(trait) || is.null(trait.positive))) {
    stop("For classification, both `trait` and `trait.positive` must be provided.\n")
  }

  if (task_type == "survival" && (is.null(time_var) || is.null(event_var))) {
    stop("For survival, both `time_var` and `event_var` must be provided.\n")
  }

  if (isTRUE(LODO) && is.null(batch_id)) {
    stop("When `LODO = TRUE`, `batch_id` (column of `coldata` with the cohort of each sample) must be provided.\n")
  }

  missing_ids <- setdiff(c(rownames(features_train), rownames(features_test)), rownames(coldata))
  if (length(missing_ids) > 0) {
    stop("These samples are missing from rownames(coldata): ",
         paste(utils::head(missing_ids, 10), collapse = ", "),
         if (length(missing_ids) > 10) paste0(" ... (", length(missing_ids), " in total)"))
  }

  # ---------------------------------------------------------------------------
  # === CASE 1: CLASSIFICATION TASK ==========================================
  # ---------------------------------------------------------------------------
  if (task_type == "classification") {

    # Index by rowname so labels follow the row order of the feature matrices
    traitData_train = coldata[rownames(features_train), , drop = FALSE]
    traitData_test = coldata[rownames(features_test), , drop = FALSE]

    if (anyNA(traitData_train[,trait])) {
      stop("`trait` contains missing values (NA) in the training samples. Remove those samples from `features_train`.\n")
    }
    if (!trait.positive %in% traitData_train[,trait] || all(traitData_train[,trait] == trait.positive)) {
      stop("`trait` must contain training samples with and without `trait.positive` ('", trait.positive, "'). Values found: ",
           paste(unique(traitData_train[,trait]), collapse = ", "), ".\n")
    }

    ####################################################Training

    #Set training set
    train_data = features_train %>%
      data.frame() %>%
      dplyr::mutate(Trait = traitData_train[,trait],
                    target = as.factor(ifelse(Trait == trait.positive, 'yes', 'no'))) %>%
      dplyr::select(-Trait)

    train_data$target <- factor(train_data$target, levels = c("no", "yes"))  # Order, just in case to ensure positive class is not well defined

    if(LODO == T){
      train_data = train_data %>%
        dplyr::mutate(dataset = traitData_train[,batch_id])
    }

    #Cross-validation training
    training = compute_k_fold_CV(train_data, k_folds = k_folds, n_rep = n_rep, metric = metric,
                                 file_name = file_name, LODO = LODO, ncores = ncores, return= return,
                                 fold_construction_fun = fold_construction_fun, fold_construction_args_fixed = fold_construction_args_fixed,
                                 fold_construction_args_tunable = fold_construction_args_tunable,
                                 seed = seed, preprocess = preprocess)

    ####################################################Predicting
    ####################### Testing set

    prediction = compute_prediction(training$Model, features_test, traitData_test[,trait], trait.positive, file.name = file_name, return = return)

    auc_roc_score = prediction[["AUC"]][["AUROC"]]
    auc_prc_score = prediction[["AUC"]][["AUPRC"]]

    metrics = prediction[["Metrics"]]
    predictions = prediction[["Predictions"]]

    return(list(Model = training, Metrics = metrics, AUC = list(AUROC = auc_roc_score, AUPRC = auc_prc_score), Prediction = predictions,
                Curve_bands = prediction[["Curve_bands"]]))

  }

  # ---------------------------------------------------------------------------
  # === CASE 2: SURVIVAL ANALYSIS TASK =======================================
  # ---------------------------------------------------------------------------
  if (task_type == "survival") {

    # as.numeric() on a factor returns the position of the levels (1/2), not the 0/1 values
    if (is.factor(coldata[[event_var]])) coldata[[event_var]] <- suppressWarnings(as.numeric(as.character(coldata[[event_var]])))
    if (!all(coldata[c(rownames(features_train), rownames(features_test)), event_var] %in% c(0, 1))) {
      stop("`event_var` must be coded 1 = event, 0 = censored, without missing values.\n")
    }

    # ---------------------------- Data prep ----------------------------------
    # data.frame() makes the feature names syntactically valid, as compute_prediction() does with the test features
    train_data <- features_train %>%
      data.frame() %>%
      dplyr::mutate(
        time = coldata[rownames(features_train), time_var],
        event = coldata[rownames(features_train), event_var]
      )

    test_data <- features_test %>%
      data.frame() %>%
      dplyr::mutate(
        time = coldata[rownames(features_test), time_var],
        event = coldata[rownames(features_test), event_var]
      )

    if (LODO) {
      train_data = train_data %>%
        dplyr::mutate(dataset = coldata[rownames(features_train), batch_id])
    }

    df_outcome  <- train_data %>% dplyr::select(time, event)
    df_features <- train_data %>% dplyr::select(-time, -event)

    # ---------------------------- Cross-validation ---------------------------
    training <- compute_k_fold_CV_survival(
      df_features = df_features,
      df_outcome  = df_outcome,
      outcome_col = "time",
      event_col   = "event",
      k_folds = k_folds,
      n_rep = n_rep,
      ncores = ncores,
      LODO = LODO,
      batch_id = if (isTRUE(LODO)) "dataset" else NULL, # cohort column added above
      return= return,
      file_name   = file_name,
      fold_construction_fun = fold_construction_fun,
      fold_construction_args_fixed = fold_construction_args_fixed,
      fold_construction_args_tunable = fold_construction_args_tunable,
      seed = seed, preprocess = preprocess
    )

    # ---------------------------- Refit best model ---------------------------

    ### Prediction

    outcome_test  <- test_data %>% dplyr::select(time, event)
    df_test <- test_data %>% dplyr::select(-time, -event)

    pred <- compute_prediction(model = training$Model,
                               test_data = df_test,
                               task_type = task_type,
                               time_var = outcome_test$time,
                               event_var = outcome_test$event,
                               file.name = file_name,
                               return = return)

    # compute_prediction() returns the C-index as c_index and the risk scores as preds
    return(list(Model = training, C_index = pred$c_index, Prediction = pred$preds))

  }

}

#' @title Internal: Compute Cross-Validated AUROC and AUPRC for ML Models
#'
#' @description
#' Internal function to summarize cross-validated AUROC and AUPRC values from a list of trained machine learning models.
#' Computes median and MAD for each model and optionally generates barplots.
#'
#' @param models Named list of trained ML models. Each model must contain a \code{$resample} data frame with \code{AUROC} and \code{AUPRC} columns
#'   (and, to save the plots, \code{$trainingData} with the outcome in \code{.outcome}).
#' @param file_name Optional character string. Prefix for saving AUROC/AUPRC plots in the \code{Results/} directory.
#' @param AUC_type Character. Either \code{"AUROC"} or \code{"AUPRC"}, used to select the top-performing model.
#' @param return Logical. If \code{TRUE}, saves barplots of AUROC and AUPRC values in the \code{Results/} directory
#'   (\code{AUROC_CV_methods_<file_name>.pdf} and \code{AUPRC_CV_methods_<file_name>.pdf}): models sorted from best to worst,
#'   selected model highlighted, error bars of one MAD and a dashed line for a random classifier
#'   ([plot_cv_metric()], also used for the survival C-index).
#' @param summary Character. \code{"median"} (default): median and MAD across resamples. \code{"mean"}: mean and
#'   SD across resamples (columns \code{Mean_*} and \code{SD_*}), each resample weighted equally.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{AUROC}}{Data frame with the median (\code{Median_AUROC}) and MAD (\code{MAD_AUROC}) of AUROC for each model
#'     (with \code{summary = "mean"}: \code{Mean_AUROC} and \code{SD_AUROC}), sorted from best to worst.}
#'   \item{\code{AUPRC}}{Same for AUPRC.}
#'   \item{\code{Top_model}}{Character string: the model with the highest median (or mean) value for the selected metric (\code{AUC_type}).}
#' }
#'
#' @keywords internal
compute_cv_AUC = function(models, file_name = NULL, AUC_type = "AUROC", return = TRUE, summary = "median"){

  if(!(AUC_type %in% c("AUROC", "AUPRC"))){
    stop("AUC type provided don't correspond neither to ROC or PRC")
  }

  #Bind AUROC values from each model
  auroc = list()
  for (i in 1:length(models)){
    auroc[[i]] = models[[i]]$resample %>% #we use the resample matrix and not directly the results matrix as some have hyperparameters so we will need to define best on the tuned parameter (=more code) - resample matrix is made based on the best tuning
      dplyr::mutate(model = names(models)[i])
    names(auroc)[i] = names(models)[i]
  }
  auroc_data = do.call(rbind, unname(auroc))

  #Bind AUPRC values from each model
  auprc = list()
  for (i in 1:length(models)){
    auprc[[i]] = models[[i]]$resample %>% #we use the resample matrix and not directly the results matrix as some have hyperparameters so we will need to define best on the tuned parameter (=more code) - resample matrix is made based on the best tuning
      dplyr::mutate(model = names(models)[i])
    names(auprc)[i] = names(models)[i]
  }
  auprc_data = do.call(rbind, auprc)

  ### Calculate AUROC and AUPRC across resamples for each model
  if (summary == "mean") {
    res_auroc <- auroc_data %>%
      dplyr::group_by(model) %>%
      dplyr::summarise(
        Mean_AUROC = mean(.data$AUROC),
        SD_AUROC = stats::sd(.data$AUROC)
      ) %>%
      dplyr::arrange(desc(Mean_AUROC))

    res_auprc <- auprc_data %>%
      dplyr::group_by(model) %>%
      dplyr::summarise(
        Mean_AUPRC = mean(.data$AUPRC),
        SD_AUPRC = stats::sd(.data$AUPRC)
      ) %>%
      dplyr::arrange(desc(Mean_AUPRC))
  } else {
    res_auroc <- auroc_data %>%
      dplyr::group_by(model) %>%
      dplyr::summarise(
        Median_AUROC = median(.data$AUROC),
        MAD_AUROC = stats::mad(.data$AUROC)
      ) %>%
      dplyr::arrange(desc(Median_AUROC))

    res_auprc <- auprc_data %>%
      dplyr::group_by(model) %>%
      dplyr::summarise(
        Median_AUPRC = median(.data$AUPRC),
        MAD_AUPRC = stats::mad(.data$AUPRC)
      ) %>%
      dplyr::arrange(desc(Median_AUPRC))
  }
  stat <- if (summary == "mean") c("Mean", "SD") else c("Median", "MAD")


  if(return){
    selected_model <- if (AUC_type == "AUROC") res_auroc$model[1] else res_auprc$model[1]
    n_resamples <- nrow(models[[1]]$resample)

    grDevices::pdf(paste0("Results/AUROC_CV_methods_", file_name, ".pdf"), width = 10)
    plot(plot_cv_metric(res_auroc, "AUROC", chance = 0.5, selected_model = selected_model, selected_by = AUC_type,
                        n_resamples = n_resamples, stat = stat[1], spread = stat[2]))
    grDevices::dev.off()

    # A random classifier has an AUPRC equal to the proportion of positive samples
    grDevices::pdf(paste0("Results/AUPRC_CV_methods_", file_name, ".pdf"), width = 10)
    plot(plot_cv_metric(res_auprc, "AUPRC", chance = mean(models[[1]]$trainingData$.outcome == "yes"),
                        selected_model = selected_model, selected_by = AUC_type, n_resamples = n_resamples,
                        stat = stat[1], spread = stat[2]))
    grDevices::dev.off()

  }

  #Retrieve top model based on AUROC or AUPRC
  if(AUC_type == "AUROC"){
    top = res_auroc
  }else{
    top = res_auprc
  }

  top_model = top %>%
    dplyr::slice(1) %>%
    dplyr::pull(model)

  return(list("AUROC" = res_auroc, "AUPRC" = res_auprc, "Top_model" = top_model))

}

#' Bar plot of the cross-validation performance of each model
#'
#' Internal helper used by \code{compute_cv_AUC()} (AUROC, AUPRC) and \code{compute_cv_CINDEX()} (C-index), so the
#' cross-validation plots of classification and survival look the same: models sorted from best to worst, the
#' selected model in blue, the median of each model written above its bar, error bars of one MAD (cut at 0 and 1,
#' the limits of the metrics) and a dashed line for the performance of a random prediction.
#'
#' @param res Data frame with one row per model, sorted from best to worst: \code{model},
#'   \code{Median_<metric>} and \code{MAD_<metric>}.
#' @param metric Character. Suffix of the median and MAD columns of \code{res} (\code{"AUROC"}, \code{"AUPRC"} or
#'   \code{"CINDEX"}).
#' @param chance Numeric. Value of a random prediction (dashed line).
#' @param selected_model Character. Name of the selected model (blue bar).
#' @param selected_by Character. Metric used to select the model, shown in the subtitle.
#' @param n_resamples Integer. Number of cross-validation resamples, shown in the subtitle.
#' @param label Character. Name of the metric in the title and axis. Default: \code{metric}.
#' @param wrap_names Logical. If \code{TRUE}, the model names are split at \code{"_"} over several lines (long
#'   survival model names).
#' @param chance_label Character. Name of the random prediction in the caption. Default:
#'   \code{"random classifier"}.
#' @param stat,spread Character. Prefixes of the columns of \code{res} with the summary of each model and its
#'   spread: \code{"Median"} and \code{"MAD"} (default), or \code{"Mean"} and \code{"SD"}.
#'
#' @return A ggplot object.
#' @keywords internal
plot_cv_metric <- function(res, metric, chance, selected_model, selected_by, n_resamples, label = metric,
                           wrap_names = FALSE, chance_label = "random classifier", stat = "Median", spread = "MAD") {
  df <- data.frame(model = factor(res$model, levels = res$model),
                   median = res[[paste0(stat, "_", metric)]],
                   mad = res[[paste0(spread, "_", metric)]])
  df$selected <- ifelse(df$model == selected_model, "selected", "other")
  df$lower <- pmax(0, df$median - df$mad)
  df$upper <- pmin(1, df$median + df$mad)

  ggplot2::ggplot(df, ggplot2::aes(x = .data$model, y = .data$median)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$selected), width = 0.55) +
    ggplot2::geom_hline(yintercept = chance, linetype = "dashed", linewidth = 0.4, colour = "#52514e") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), width = 0.15, linewidth = 0.4, colour = "#0b0b0b") +
    ggplot2::geom_text(ggplot2::aes(y = .data$upper, label = sprintf("%.2f", .data$median)), vjust = -0.7, size = 3.3, colour = "#52514e") +
    ggplot2::scale_fill_manual(values = c(selected = "#2a78d6", other = "#c3c2b7"), guide = "none") +
    ggplot2::scale_x_discrete(labels = if (wrap_names) function(x) gsub("_", "\n", x) else ggplot2::waiver()) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, by = 0.1), expand = c(0, 0)) +
    ggplot2::coord_cartesian(ylim = c(0, 1.08)) +
    ggplot2::labs(title = paste0("Cross-validation ", label, " of each model"),
                  subtitle = paste0(stat, " across ", n_resamples, " resamples (error bars: +/- ", spread, "). ",
                                    "Selected model, by ", selected_by, ", in blue: ", selected_model),
                  caption = paste0("Dashed line: ", chance_label, " (", sprintf("%.2f", chance), ")"),
                  x = NULL,
                  y = paste0(stat, " ", label)) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   plot.title.position = "plot",
                   plot.subtitle = ggplot2::element_text(colour = "#52514e"),
                   plot.caption = ggplot2::element_text(colour = "#52514e"),
                   panel.grid.major.x = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_line(colour = "#e1e0d9", linewidth = 0.3),
                   axis.text = ggplot2::element_text(colour = "#52514e"),
                   axis.text.x = ggplot2::element_text(size = 11))
}

#' @title Internal: Calculate AUROC from Resample Predictions
#'
#' @description
#' Computes the Area Under the ROC Curve (AUROC) for a single cross-validation resample.
#' This function assumes binary classification with the positive class labeled `"yes"`.
#' Samples with the same predicted probability enter the curve together, so the result does not depend on
#' the order of the samples.
#'
#' @param obs Vector of observed class labels (`"yes"` / `"no"`).
#' @param pred Numeric vector of predicted probabilities for the positive class `"yes"`.
#'
#' @return Numeric value of AUROC. \code{NA} (with a warning) if the resample has samples of a single class.
#'
#' @keywords internal
calculate_auc_roc_resample = function(obs, pred){

  if (length(unique(obs)) < 2) {
    warning("AUROC cannot be calculated in a resample with samples of a single class: NA returned.")
    return(NA_real_)
  }

  prob_obs = data.frame("yes" = pred, "obs" = obs)

  prob_obs = prob_obs %>%
    dplyr::arrange(dplyr::desc(pred)) %>% #need to be arrange for apply cumulative sum
    dplyr::mutate(is_yes = (obs == "yes"),
            tp = cumsum(is_yes), #true positive above the threshold - cumulative sum to refer to the threshold
            fp = cumsum(!is_yes), #false positive above the threshold - cumulative sum to refer to the threshold
            tp = stats::ave(tp, yes, FUN = max), #samples with the same probability enter the curve together (if not, the result depends on the order of the rows)
            fp = stats::ave(fp, yes, FUN = max),
            fpr = fp/sum(obs == 'no'),
            tpr = tp/sum(obs == 'yes'))

  auc_value = calculate_auroc(prob_obs$fpr, prob_obs$tpr)

  return(auc_value)
}

#' @title Internal: Calculate AUPRC from Resample Predictions
#'
#' @description
#' Computes the Area Under the Precision-Recall Curve (AUPRC) for a single cross-validation resample.
#' Assumes binary classification with positive class `"yes"`.
#' Samples with the same predicted probability enter the curve together, so the result does not depend on
#' the order of the samples.
#'
#' @param obs Vector of observed class labels (`"yes"` / `"no"`).
#' @param pred Numeric vector of predicted probabilities for the positive class `"yes"`.
#'
#' @return Numeric value of AUPRC. \code{NA} (with a warning) if the resample has samples of a single class.
#'
#' @keywords internal
calculate_auc_prc_resample = function(obs, pred) {

  if (length(unique(obs)) < 2) {
    warning("AUPRC cannot be calculated in a resample with samples of a single class: NA returned.")
    return(NA_real_)
  }

  prob_obs = data.frame("yes" = pred, "obs" = obs)

  prob_obs = prob_obs %>%
    dplyr::arrange(dplyr::desc(pred)) %>% # Sort by predicted probability
    dplyr::mutate(is_yes = (obs == "yes"),
                  tp = cumsum(is_yes), # True positives
                  fp = cumsum(!is_yes), # False positives
                  tp = stats::ave(tp, yes, FUN = max), # Samples with the same probability enter the curve together (if not, the result depends on the order of the rows)
                  fp = stats::ave(fp, yes, FUN = max),
                  fn = sum(obs == "yes") - tp, # False negatives
                  precision = tp / (tp + fp), # Precision
                  recall = tp / (tp + fn)) # Recall

  # Now use your existing calculate_auprc function to calculate AUC-PRC
  auc_prc_value = calculate_auprc(prob_obs$recall, prob_obs$precision)

  return(auc_prc_value)
}

#' @title Internal: Calculate Accuracy and Kappa from Resample Predictions
#'
#' @description
#' Computes accuracy and Cohen's kappa statistic for a single cross-validation resample.
#' Ensures factors are aligned and calculates expected agreement for kappa.
#'
#' @param obs Vector of observed class labels (factor or character).
#' @param pred Vector of predicted class labels (factor or character), must match levels of `obs`.
#'
#' @return Named numeric vector with `Accuracy_resample` and `Kappa_resample`.
#'
#' @keywords internal
calculate_accuracy_kappa_resample <- function(obs, pred) {
  # Ensure input is factor with the same levels
  obs <- factor(obs)
  pred <- factor(pred, levels = levels(obs))

  # Confusion matrix components
  cm <- table(pred, obs)

  # Total observations
  total <- sum(cm)

  # Accuracy = (TP + TN) / Total
  accuracy <- sum(diag(cm)) / total

  # Row and column totals
  row_totals <- rowSums(cm)
  col_totals <- colSums(cm)

  # Expected accuracy (by chance)
  expected_accuracy <- sum(row_totals * col_totals) / (total ^ 2)

  # Kappa = (observed - expected) / (1 - expected)
  kappa <- (accuracy - expected_accuracy) / (1 - expected_accuracy)

  return(c(Accuracy_resample = accuracy, Kappa_resample = kappa))
}

#' Compute F1 Score
#'
#' The F1 score is the harmonic mean of precision and recall, and is used to evaluate the balance between the two metrics.
#' It is particularly useful when the class distribution is imbalanced.
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity" (one row per probability threshold).
#' @param target A vector of true class labels (`"yes"` / `"no"`).
#'
#' @return A numeric vector with the F1 score (between 0 and 1) at each probability threshold.
#' @keywords internal
#'
calculate_f1 = function(metrics, target) {

  confusion_values <- calculate_confusion_values(metrics, target)
  TP <- confusion_values$TP
  FN <- confusion_values$FN
  FP <- confusion_values$FP

  precision <- TP / (TP + FP)
  recall <- TP / (TP + FN)

  f1_score = ifelse((precision + recall) > 0, 2 * (precision * recall) / (precision + recall), 0) # F1 Score

  return(f1_score)
}

#' Compute Matthews Correlation Coefficient (MCC) Score
#'
#' The Matthews correlation coefficient (MCC) is a metric used for binary classification problems.
#' It takes into account true and false positives and negatives, and is considered a balanced metric.
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity" (one row per probability threshold).
#' @param target A vector of true class labels (`"yes"` / `"no"`).
#'
#' @return A numeric vector with the MCC score (between -1 and 1) at each probability threshold.
#' @keywords internal
#'
calculate_mcc = function(metrics, target) {

  confusion_values <- calculate_confusion_values(metrics, target)
  TP <- confusion_values$TP
  FN <- confusion_values$FN
  FP <- confusion_values$FP
  TN <- confusion_values$TN

  numerator = (TP * TN) - (FP * FN)
  denominator = sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))

  mcc = ifelse(denominator > 0, numerator / denominator, 0) # MCC Calculation

  return(mcc)
}

#' Calculate Sensitivity and Specificity Values
#'
#' This function calculates sensitivity (recall), specificity, and other related metrics (accuracy, precision, recall, F1 score, MCC)
#' at each probability threshold, from the predicted probabilities and the true class labels.
#'
#' @param predictions A data frame with a column `yes`: the predicted probability of the positive class of each sample.
#' @param observed A vector of true class labels (`"yes"` / `"no"`), in the same order as the rows of `predictions`.
#' @param ml.model Character. Name of the model, stored in the column `model` of the output.
#'
#' @return A data frame with one row per sample, sorted by decreasing predicted probability. Each row gives the metrics
#'   obtained when that sample and all the samples above it are predicted as positive: `yes` (the probability used as
#'   threshold), `model`, `Sensitivity`, `Specificity`, `fpr`, `Accuracy`, `Precision`, `Recall`, `F1` and `MCC`.
#' @keywords internal
#'
get_sensitivity_specificity = function(predictions, observed, ml.model){
  prob_obs = dplyr::bind_cols(predictions, observed = observed)

  prob_obs = prob_obs %>%
    dplyr::arrange(dplyr::desc(yes)) %>% #need to be arrange for apply cumulative sum
    dplyr::mutate(is_yes = (observed == "yes"),
                  tp = cumsum(is_yes), #true positive above the threshold - cumulative sum to refer to the threshold
                  fp = cumsum(!is_yes), #false positive above the threshold - cumulative sum to refer to the threshold
                  tp = stats::ave(tp, yes, FUN = max), #samples with the same probability enter the curve together (if not, the result depends on the order of the rows)
                  fp = stats::ave(fp, yes, FUN = max),
                  Sensitivity = tp/sum(observed == 'yes'),
                  fpr = fp/sum(observed == 'no'),
                  Specificity = 1 - fpr) %>%
    dplyr::select(yes, Sensitivity, Specificity, fpr) %>%
    dplyr::mutate(model = ml.model)

  prob_obs = prob_obs %>%
    dplyr::mutate(Accuracy = calculate_accuracy(., observed),
                  Precision = calculate_precision(., observed),
                  Recall = calculate_recall(., observed),
                  F1 = calculate_f1(., observed),
                  MCC = calculate_mcc(., observed)) %>%
    dplyr::select(yes, model, dplyr::everything())

  return(prob_obs)

}

#' Calculate AUC from ROC Curve
#'
#' This function calculates the Area Under the Receiver Operating Characteristic (ROC) curve.
#' It uses the trapezoidal rule to compute the AUC from the false positive rate (FPR) and sensitivity (true positive rate).
#' The curve is started at the point (0, 0).
#'
#' @param fpr A numeric vector of false positive rates from the ROC curve.
#' @param sensitivity A numeric vector of sensitivities (true positive rates) from the ROC curve.
#'
#' @return The AUC score, a numeric value between 0 and 1.
#' @keywords internal
#'
calculate_auroc <- function(fpr, sensitivity) {
  #tpr is sensitivity

  # Sort by FPR to ensure trapezoidal rule is correctly applied (Already ordered)
  ordered <- order(fpr)
  fpr <- fpr[ordered]
  sensitivity <- sensitivity[ordered]

  # The curve starts at (0, 0): needed when the samples with the highest probability are tied
  fpr <- c(0, fpr)
  sensitivity <- c(0, sensitivity)

  auc <- 0
  for (i in 1:(length(fpr) - 1)) { #-1 to avoid NA cause last terms are TPR = 1 and FPR = 1
    # Trapezoidal rule: (TPR_i + TPR_{i+1}) / 2 * (FPR_{i+1} - FPR_i)
    auc <- auc + ((sensitivity[i+1] + sensitivity[i]) / 2) * (fpr[i+1] - fpr[i])
  }
  return(auc)

}

#' Calculate AUC from Precision-Recall Curve
#'
#' This function calculates the Area Under the Precision-Recall Curve (AUPRC).
#' It uses the trapezoidal rule to compute the AUPRC from the recall and precision values.
#' The curve is started at recall 0, with the precision of its first point.
#'
#' @param recall A numeric vector of recall values (sensitivity) from the precision-recall curve.
#' @param precision A numeric vector of precision values from the precision-recall curve.
#'
#' @return The AUPRC score, a numeric value between 0 and 1.
#' @keywords internal
#'
calculate_auprc <- function(recall, precision) {
  # Sort by Recall to ensure trapezoidal rule is correctly applied
  ordered <- order(recall)
  recall <- recall[ordered]
  precision <- precision[ordered]

  # The curve starts at recall 0, with the precision of its first point
  recall <- c(0, recall)
  precision <- c(precision[1], precision)

  auprc <- 0
  for (i in 1:(length(recall) - 1)) { # -1 to avoid NA from the last terms
    # Trapezoidal rule: (precision[i] + precision[i+1]) / 2 * (recall[i+1] - recall[i])
    auprc <- auprc + ((precision[i+1] + precision[i]) / 2) * (recall[i+1] - recall[i])
  }
  return(auprc)
}

#' Compute Prediction Metrics for a Trained Machine Learning Model
#'
#' Applies a trained model to a test set and evaluates it. For classification, it computes AUROC and AUPRC
#' with bootstrap confidence intervals, and Accuracy, Sensitivity, Specificity, Precision, Recall, F1 score and
#' MCC at each probability threshold. For survival, it predicts risk scores and computes the C-index.
#'
#' @param model The trained model returned as \code{$Model} by \code{compute_features.training.ML()}
#'   (e.g. \code{res$Model}).
#' @param test_data A data frame of predictor variables for the test set (for classification, a matrix is also
#'   accepted). It must contain all the features of the model; other columns are ignored for classification.
#' @param target_var Vector of true labels for the test set, in the order of the rows of \code{test_data}
#'   (classification only).
#' @param trait.positive Value in \code{target_var} representing the positive class (classification only).
#' @param task_type Character. Either \code{"classification"} or \code{"survival"}.
#' @param time_var Numeric vector of survival/follow-up times of the test samples, in the order of the rows of
#'   \code{test_data} (required for survival tasks).
#' @param event_var Numeric vector of event indicators of the test samples (1 = event, 0 = censored; required for
#'   survival tasks).
#' @param file.name Character. File name prefix of the plots saved in \code{Results/}.
#' @param return Logical. Whether to save the plots in \code{Results/} (ROC and precision-recall curves for
#'   classification, Kaplan-Meier curves by predicted risk group for survival). Default = FALSE.
#' @param n_groups Integer. Number of risk groups of the Kaplan-Meier plot (survival only, used with
#'   \code{return = TRUE}). Default = 2. See \code{plot_survival_performance()}.
#'
#' @return For classification, a list containing:
#' \describe{
#'   \item{\code{Metrics}}{Data frame of performance metrics (Accuracy, Sensitivity, Specificity,
#'                         Precision, Recall, F1 score, MCC) for each threshold: one row per test sample,
#'                         sorted by decreasing predicted probability.}
#'   \item{\code{AUC}}{List with \code{AUROC} and \code{AUPRC}, each a list with the \code{estimate} on the
#'     test set and the \code{lower} and \code{upper} bounds of its 95% bootstrap confidence interval.}
#'   \item{\code{Predictions}}{Data frame of predicted probabilities for each class (columns \code{no} and
#'     \code{yes}), in the order of the rows of \code{test_data}.}
#'   \item{\code{Curve_bands}}{List with \code{ROC} (columns \code{fpr}, \code{lower}, \code{upper}) and
#'     \code{PRC} (columns \code{recall}, \code{lower}, \code{upper}): pointwise 95% bootstrap bands
#'     around the ROC and precision-recall curves.}
#' }
#' For survival, a list containing:
#' \describe{
#'   \item{\code{preds}}{Predicted risk scores (higher values mean higher risk).}
#'   \item{\code{c_index}, \code{c_index_lower}, \code{c_index_upper}}{C-index on the test set and its 95%
#'     confidence interval.}
#' }
#'
#' @details
#' Confidence intervals of AUROC and AUPRC come from 1000 bootstrap resamples of the test samples, stratified by
#' class (positives and negatives resampled separately, so every resample has both), and the confidence interval
#' of the C-index from 1000 bootstrap resamples stratified by event. Both use the fixed seed 123 only inside the
#' bootstrap: the state of the random number generator of the session is not changed.
#'
#' Survival models can predict a linear predictor, a survival time or a survival probability. The modelling
#' library returns all three so that higher values mean longer survival (also the linear predictor of Cox
#' models); they are reversed, so that higher predictions always mean higher risk.
#'
#' @seealso \code{\link{get_curves}}, \code{\link{plot_survival_performance}}
#'
#' @examples
#' \dontrun{
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123)
#' train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
#'
#' res <- compute_features.training.ML(features_train = X[train_idx, ],
#'                                     target_var = y[train_idx],
#'                                     task_type = "classification",
#'                                     trait.positive = "1",
#'                                     k_folds = 5,
#'                                     n_rep = 2)
#'
#' pred <- compute_prediction(model = res$Model,
#'                            test_data = X[-train_idx, ],
#'                            target_var = y[-train_idx],
#'                            task_type = "classification",
#'                            trait.positive = "1")
#' pred$AUC
#' }
#'
#' @import caret
#' @import dplyr
#' @import ggplot2
#' @import reshape2
#' @import grDevices
#' @export
compute_prediction = function(model, test_data, target_var = NULL, trait.positive = NULL, task_type = "classification", time_var = NULL, event_var = NULL, file.name = NULL, return = FALSE, n_groups = 2){

  if (length(task_type) != 1 || !task_type %in% c("classification", "survival")) {
    stop("`task_type` must be either 'classification' or 'survival'.\n")
  }

  # The model returned as $Model by compute_features.training.ML(): a caret train object (classification) or a
  # list with the fitted model in $Model_object (survival)
  if (task_type == "classification" && !inherits(model, "train")) {
    stop("For classification, `model` must be the caret train object returned as `$Model` by ",
         "compute_features.training.ML() (e.g. res$Model).\n")
  }
  if (task_type == "survival" && (!is.list(model) || is.null(model[["Model_object"]]))) {
    stop("For survival, `model` must be the model returned as `$Model` by compute_features.training.ML() ",
         "(e.g. res$Model), with the fitted model in `$Model_object`.\n")
  }

  # Sanitize test_data column names to match caret's internal make.names() conversion applied during training
  colnames(test_data) <- make.names(colnames(test_data))

  # --------------------------------------
  # Classification task
  # --------------------------------------
  if(task_type == "classification"){
    if(is.null(target_var) | is.null(trait.positive)) stop("target_var and trait.positive must be provided for classification")
    if (anyNA(target_var)) {
      stop("`target_var` contains missing values (NA). Remove those samples from `test_data` and `target_var`.\n")
    }
    if (!trait.positive %in% target_var || all(target_var == trait.positive)) {
      stop("`target_var` must contain test samples with and without `trait.positive` ('", trait.positive,
           "') to calculate AUROC and AUPRC. Values found: ", paste(unique(target_var), collapse = ", "), ".\n")
    }
    target = as.factor(ifelse(target_var == trait.positive, 'yes', 'no'))
    target <- factor(target, levels = c("no", "yes"))  # Order (just in case) to ensure positive class is not well defined

    cat("Predicting target variable using provided ML model.................................................\n")

    test_data = test_data[,colnames(test_data)%in%model[["coefnames"]], drop = FALSE] #Only use features defined in the model
    features <- colnames(test_data)
    method = model$method
    are_equal = dplyr::setequal(model[["coefnames"]], features)
    if(are_equal == F){
      stop("Testing set does not count with the same features as model")
    }
    #Predict target variable
    predict <- data.frame(stats::predict(model, test_data, type = "prob"))

    #Get metrics
    sens_spec = get_sensitivity_specificity(predict, target, method)

    auroc <- list(
      estimate = calculate_auroc(sens_spec$fpr, sens_spec$Sensitivity),
      lower    = NA,
      upper    = NA
    )

    auprc <- list(
      estimate = calculate_auprc(sens_spec$Recall, sens_spec$Precision),
      lower    = NA,
      upper    = NA
    )

    #Bootstrap confidence intervals
    boot_auc <- bootstrap_auc(
      predict = predict,
      target = target,
      method = method,
      B = 1000
    )

    auroc$lower <- boot_auc$AUROC$lower
    auroc$upper <- boot_auc$AUROC$upper

    auprc$lower <- boot_auc$AUPRC$lower
    auprc$upper <- boot_auc$AUPRC$upper

    if(return == TRUE){
      # Plot ROC and PRC
      get_curves(data = sens_spec,
                 spec = "Specificity",
                 sens = "Sensitivity",
                 reca = "Recall",
                 prec = "Precision",
                 color = "model",
                 auc_roc = auroc,
                 auc_prc = auprc,
                 roc_band = boot_auc$ROC_band,
                 prc_band = boot_auc$PRC_band,
                 file.name = file.name)
    }

    cat("\nPrediction finished!.................................................\n")

    return(list(Metrics = sens_spec, AUC = list("AUROC" = auroc, "AUPRC" = auprc), Predictions = predict,
                Curve_bands = list(ROC = boot_auc$ROC_band, PRC = boot_auc$PRC_band)))
  }

  # --------------------------------------
  # Survival task
  # --------------------------------------
  if(task_type == "survival"){
    if(is.null(time_var) | is.null(event_var)) stop("time_var and event_var must be provided for survival")

    cat("Predicting survival outcomes using provided ML model...\n")

    # Predict survival using pre-trained model
    test_data = test_data %>%
      dplyr::mutate("event" = event_var,
                    "time" = time_var)

    prediction = predict_and_evaluate_survival(model$Model_object, test_data, "time", "event")

    # Kaplan-Meier plot
    if(return == TRUE){
      plot_survival_performance(df_test = test_data, prediction = prediction, n_groups = n_groups, file_name = file.name)
    }

    cat("\nPrediction finished!.................................................\n")

    return(prediction)
  }

}

#' Calculates accuracy values from prediction
#'
#' This function calculates the accuracy of a model based on the provided metrics and the true target values.
#' The accuracy is computed as the ratio of correct predictions (both true positives and true negatives)
#' to the total number of predictions.
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity".
#' @param target A character vector containing the true values from the target variable.
#'   It should have the same length as the predictions.
#'
#' @return A numeric vector representing the accuracy values.
#'   The result is the fraction of correct predictions out of all predictions.
#' @keywords internal
calculate_accuracy <- function(metrics, target) {
  sensitivity = metrics[,"Sensitivity", drop = T]
  specificity = metrics[,"Specificity", drop = T]
  total_positives = sum(target == "yes")
  total_negatives = sum(target == "no")
  TP <- sensitivity * total_positives
  FN <- total_positives - TP
  TN <- specificity * total_negatives
  FP <- total_negatives - TN

  accuracy <- (TP + TN) / (TP + TN + FP + FN)

  return(accuracy)
}

#' Calculate confusion values
#'
#' This function computes the confusion matrix values (True Positives, False Negatives,
#' True Negatives, and False Positives) based on the given metrics and the true target values.
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity".
#' @param target A character vector containing the true values from the target variable.
#'   It should have the same length as the predictions.
#' @keywords internal
#' @return A list containing four elements:
#'   - `TP`: True Positives
#'   - `FN`: False Negatives
#'   - `TN`: True Negatives
#'   - `FP`: False Positives
#'
calculate_confusion_values <- function(metrics, target) {
  sensitivity <- metrics[,"Sensitivity", drop = T]
  specificity <- metrics[,"Specificity", drop = T]

  # Count total positives and negatives
  total_positives <- sum(target == "yes")
  total_negatives <- sum(target == "no")

  # Calculate confusion matrix values
  TP <- sensitivity * total_positives
  FN <- total_positives - TP
  TN <- specificity * total_negatives
  FP <- total_negatives - TN

  return(list(TP = TP, FN = FN, TN = TN, FP = FP))
}

#' Calculate precision values
#'
#' This function calculates the precision of a model based on the provided metrics and the true target values.
#' Precision is defined as the ratio of true positive predictions to all positive predictions (true positives + false positives).
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity".
#' @param target A character vector containing the true values from the target variable.
#'   It should have the same length as the predictions.
#'
#' @return A numeric vector representing the precision values.
#'   Precision is the fraction of true positive predictions among all positive predictions.
#' @keywords internal
calculate_precision <- function(metrics, target) {
  confusion_values <- calculate_confusion_values(metrics, target)
  TP <- confusion_values$TP
  FP <- confusion_values$FP

  precision <- TP / (TP + FP)

  return(precision)
}

#' Calculate recall values
#'
#' This function calculates the recall (also known as sensitivity) of a model based on the provided metrics and the true target values.
#' Recall is defined as the ratio of true positive predictions to all actual positive instances (true positives + false negatives).
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity".
#' @param target A character vector containing the true values from the target variable.
#'   It should have the same length as the predictions.
#'
#' @return A numeric vector representing the recall values.
#'   Recall is the fraction of actual positive instances that were correctly predicted.
#' @keywords internal
calculate_recall <- function(metrics, target) {
  confusion_values <- calculate_confusion_values(metrics, target)
  TP <- confusion_values$TP
  FN <- confusion_values$FN

  # Calculate recall (sensitivity)
  recall <- TP / (TP + FN)

  return(recall)
}

#' Get performance curves
#'
#' This function generates and saves the Receiver Operating Characteristic (ROC) curve
#' and Precision-Recall curve based on the provided metrics. It also includes the AUC values
#' for both curves in the plot legends.
#'
#' @param data A data frame containing the prediction metrics at each threshold, as returned in
#'   \code{compute_prediction()$Metrics} (sorted by decreasing predicted probability within each curve).
#' @param spec The name of the column containing the specificity values.
#' @param sens The name of the column containing the sensitivity values.
#' @param reca The name of the column containing the recall values.
#' @param prec The name of the column containing the precision values.
#' @param color The name of the column that identifies each curve (e.g. \code{"model"} for the output of
#'        \code{compute_prediction()}, or the column with the cohort names). Each value will have a
#'        corresponding color in the plot. Several curves (several values in this column) are only supported
#'        with \code{LODO = TRUE}.
#' @param auc_roc A list with elements \code{estimate}, \code{lower} and \code{upper}
#'   giving the AUROC and its confidence interval, as returned in
#'   \code{compute_prediction()$AUC$AUROC}. When \code{LODO = TRUE}, each element is a
#'   vector with one value per cohort, named to match the values of the \code{color} column.
#' @param auc_prc Same structure as \code{auc_roc}, for the AUPRC
#'   (\code{compute_prediction()$AUC$AUPRC}).
#' @param LODO Logical. If TRUE, the function assumes the data contains stacked predictions from
#'   multiple cohorts and assigns AUROC/AUPRC per cohort (default = FALSE). \code{auc_roc} and \code{auc_prc}
#'   must then hold named vectors, with the names of the cohorts.
#' @param roc_band Optional data frame with columns \code{fpr}, \code{lower}, \code{upper}
#'   (as in \code{compute_prediction()$Curve_bands$ROC}). If supplied and \code{LODO = FALSE},
#'   it is drawn as a shaded pointwise confidence band around the ROC curve.
#' @param prc_band Optional data frame with columns \code{recall}, \code{lower}, \code{upper}
#'   (as in \code{compute_prediction()$Curve_bands$PRC}), drawn around the precision-recall
#'   curve in the same way.
#' @param file.name Optional character string added to the names of the saved plots.
#' @param width A numeric value for the width of plot
#' @param height A numeric value for the height of plot
#'
#'
#' @return No return value. Saves two PDF plots in the "Results/" directory: \code{ROC_curve_<file.name>.pdf}
#'         for the ROC curve and \code{PRC_curve_<file.name>.pdf} for the Precision-Recall curve
#'         (\code{ROC_curve.pdf} and \code{PRC_curve.pdf} if \code{file.name} is \code{NULL}).
#'
#' @details
#' The ROC curve is drawn from the point (0, 0), and the precision-recall curve from recall 0 with the precision of
#' its first point, which are the starting points used to calculate AUROC and AUPRC.
#'
#' @examples
#' \dontrun{
#' # pred: output of compute_prediction() (classification)
#' get_curves(data = pred$Metrics,
#'            color = "model",
#'            auc_roc = pred$AUC$AUROC,
#'            auc_prc = pred$AUC$AUPRC,
#'            roc_band = pred$Curve_bands$ROC,
#'            prc_band = pred$Curve_bands$PRC,
#'            file.name = "Example")
#' }
#' @export
#'
get_curves = function(data, spec = "Specificity", sens = "Sensitivity", reca = "Recall", prec = "Precision", color, auc_roc, auc_prc, LODO = FALSE, file.name = NULL, width = 6, height = 6,
                      roc_band = NULL, prc_band = NULL){

  data <- as.data.frame(data) # a tibble returns a table, not a vector, with data[, column]

  curves <- unique(as.character(data[,color]))
  if (LODO) {
    if (!all(curves %in% names(auc_roc$estimate)) || !all(curves %in% names(auc_prc$estimate))) {
      stop("With `LODO = TRUE`, the elements of `auc_roc` and `auc_prc` must be vectors named with the values of the column '",
           color, "' (", paste(curves, collapse = ", "), ").\n")
    }
  } else if (length(curves) > 1) {
    stop("`data` contains several curves (", length(curves), " values in the column '", color, "'). Use `LODO = TRUE` and give ",
         "`auc_roc` and `auc_prc` as vectors named with these values.\n")
  }

  # Colors: the "Set1" palette has 9 colors
  if (length(curves) <= 9) {
    color_scale <- scale_color_brewer(palette = "Set1")
    fill_scale <- scale_fill_brewer(palette = "Set1")
  } else {
    color_scale <- scale_color_manual(values = grDevices::hcl.colors(length(curves), "Dark 3"))
    fill_scale <- scale_fill_manual(values = grDevices::hcl.colors(length(curves), "Dark 3"))
  }

  data = data %>%
    dplyr::mutate(specificity = data[,spec],
                  sensitivity = data[,sens],
                  recall = data[,reca],
                  precision = data[,prec],
                  color = data[,color])

  # ---------------------------------------------------------------------------
  # Repeat AUROC / AUPRC per row
  # If LODO = TRUE, we assume data has multiple cohorts stacked
  # If LODO = FALSE, single AUROC/AUPRC for the whole dataset
  # ---------------------------------------------------------------------------
  if (LODO) {
    # AUROC
    auc_roc_df <- tibble::tibble(
      cohort = names(auc_roc$estimate),
      auc_mean  = unname(auc_roc$estimate),
      auc_lower = unname(auc_roc$lower),
      auc_upper = unname(auc_roc$upper)
    )

    # AUPRC
    auc_prc_df <- tibble::tibble(
      cohort = names(auc_prc$estimate),
      auprc_mean  = unname(auc_prc$estimate),
      auprc_lower = unname(auc_prc$lower),
      auprc_upper = unname(auc_prc$upper)
    )

    data <- data %>%
      dplyr::left_join(auc_roc_df, by = c(color = "cohort")) %>%
      dplyr::left_join(auc_prc_df, by = c(color = "cohort"))

  } else {
    data$auc_mean  <- rep(auc_roc$estimate, nrow(data))
    data$auc_lower <- rep(auc_roc$lower, nrow(data))
    data$auc_upper <- rep(auc_roc$upper, nrow(data))

    data$auprc_mean  <- rep(auc_prc$estimate, nrow(data))
    data$auprc_lower <- rep(auc_prc$lower, nrow(data))
    data$auprc_upper <- rep(auc_prc$upper, nrow(data))
  }

  ## ---- ROC Curve ----
  data$color_label_roc <- paste0(data$color,
                             "\n(AUC-ROC = ", round(data$auc_mean, 2),
                             " [", round(data$auc_lower, 2), "-", round(data$auc_upper, 2), "])")

  # Each curve starts at (0, 0), as in calculate_auroc()
  roc_start <- data[!duplicated(data$color), , drop = FALSE]
  roc_start$specificity <- 1
  roc_start$sensitivity <- 0

  roc <- ggplot(rbind(roc_start, data), aes(x = 1 - specificity, y = sensitivity, color = color_label_roc))

  if(!LODO && !is.null(roc_band)){ ## Pointwise CI band, drawn under the curve
    roc_band$color_label_roc <- data$color_label_roc[1]
    roc <- roc +
      geom_ribbon(data = roc_band,
                  aes(x = .data$fpr, ymin = .data$lower, ymax = .data$upper, fill = .data$color_label_roc),
                  inherit.aes = FALSE, alpha = 0.2, color = NA)
  }

  roc <- roc +
    geom_line(linewidth = 1.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
    color_scale +
    fill_scale +
    labs(title = "ROC Curve", x = "1 - Specificity", y = "Sensitivity") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    guides(color = guide_legend(ncol = min(length(curves), 3))) + # at most 3 legend entries per row, so they fit in the page
    theme_minimal(base_size = 14) +
    theme(legend.title = element_blank(),
          legend.position = "bottom",
          axis.title = element_text(face = "bold"))

  ## ---- PRC Curve ----
  data$color_label_prc <- paste0(data$color,
                                 "\n(AUC-PRC = ", round(data$auprc_mean, 2),
                                 " [", round(data$auprc_lower, 2), "-", round(data$auprc_upper, 2), "])")

  # Each curve starts at recall 0, with the precision of its first point, as in calculate_auprc()
  prc_start <- data[!duplicated(data$color), , drop = FALSE]
  prc_start$recall <- 0

  prc <- ggplot(rbind(prc_start, data), aes(x = recall, y = precision, color = color_label_prc))

  if(!LODO && !is.null(prc_band)){ ## Pointwise CI band, drawn under the curve
    prc_band$color_label_prc <- data$color_label_prc[1]
    prc <- prc +
      geom_ribbon(data = prc_band,
                  aes(x = .data$recall, ymin = .data$lower, ymax = .data$upper, fill = .data$color_label_prc),
                  inherit.aes = FALSE, alpha = 0.2, color = NA)
  }

  prc <- prc +
    geom_line(linewidth = 1.2) +
    color_scale +
    fill_scale +
    labs(title = "Precision-Recall Curve", x = "Recall", y = "Precision") +
    ylim(0,1) +
    guides(color = guide_legend(ncol = min(length(curves), 3))) +
    theme_minimal(base_size = 14) +
    theme(legend.title = element_blank(),
          legend.position = "bottom",
          axis.title = element_text(face = "bold"))

  ## ---- Save PDFs ----
  grDevices::pdf(paste0("Results/ROC_curve", if (!is.null(file.name)) paste0("_", file.name), ".pdf"), width = width, height = height)
  print(roc)
  grDevices::dev.off()

  grDevices::pdf(paste0("Results/PRC_curve", if (!is.null(file.name)) paste0("_", file.name), ".pdf"), width = width, height = height)
  print(prc)
  grDevices::dev.off()

}

#' Construct Stratified Cohort Folds for Cross-Validation
#'
#' Generates stratified k-fold cross-validation indices for multiple datasets while preserving class
#' proportions within each dataset. Supports multiple repeats.
#'
#' @param train_data Data frame containing the training data.
#' @param batch_id Column name indicating cohort or batch membership for each sample.
#' @param target_id Column name of the target variable used for stratification.
#' @param k_folds Number of folds for cross-validation.
#' @param n_rep Number of repeated cross-validation runs.
#'
#' @return A named list with the row indices of the training samples of each fold, named
#'   \code{Fold<i>.Rep<j>} (\code{k_folds} x \code{n_rep} elements).
#'
#' @details
#' Each cohort is split into \code{k_folds} folds stratified by the target, and the folds of all cohorts are
#' merged, so every fold preserves the class distribution within each cohort. Stops with an error if a cohort
#' has fewer samples than \code{k_folds}.
#'
#' @keywords internal
construct_stratified_cohort_folds = function(train_data, batch_id, target_id, k_folds, n_rep){

  ## Named cohort and target variable
  train_data = train_data %>%
    dplyr::mutate(dataset = as.factor(train_data[,batch_id]),
                  target = as.factor(train_data[,target_id]))

  # Each cohort is split into k folds: it needs at least k samples
  cohort_sizes <- table(train_data$dataset)
  if (any(cohort_sizes < k_folds)) {
    stop("Cohort(s) with fewer samples than `k_folds` (", k_folds, "): ",
         paste0(names(cohort_sizes)[cohort_sizes < k_folds], " (", cohort_sizes[cohort_sizes < k_folds], ")", collapse = ", "),
         ". Reduce `k_folds`, or remove these cohorts or merge them with another one.\n")
  }

  # Create stratified folds across different repeats
  folds_list <- purrr::map(1:n_rep, ~{
    # Split within each dataset
    dataset_folds <- train_data %>%
      dplyr::group_by(dataset) %>% #Groups data by dataset
      dplyr::group_split() %>% #Splits into a list where each dataset is a separate dataframe
      purrr::map(~{
        # get global indices for this dataset subset
        global_idx <- which(train_data$dataset == unique(.x$dataset))

        #Inside each dataset, stratified k-fold splits are created ensuring class balance
        local_folds <- caret::createFolds(.x$target, k = k_folds, returnTrain = TRUE)

        # convert local fold indices to global indices
        purrr::map(local_folds, ~ global_idx[.x])
      })

    fold_indices <- vector("list", k_folds) #Creates an empty list for k folds

    for (i in seq_len(k_folds)) {
      # Extracts the i-th fold from each dataset
      # unlist() now merges globally-corrected indices from all datasets
      fold_indices[[i]] <- unlist(purrr::map(dataset_folds, ~ .x[[i]])) #Merges fold indices from all datasets into a single vector
    }

    return(fold_indices)
  })

  multifolds <- unlist(folds_list, recursive = FALSE)

  # Name folds like "Fold1.Rep1", "Fold2.Rep1", ..., "FoldK.RepN"
  fold_names <- unlist(lapply(1:n_rep, function(rep) {
    paste0("Fold", 1:k_folds, ".Rep", rep)
  }))
  names(multifolds) <- fold_names

  return(multifolds)
}

#' Construct Leave-One-Cohort-Out Folds for Cross-Validation
#'
#' Generates one cross-validation fold per cohort: the model is trained on all other cohorts and validated on
#' that cohort.
#'
#' @param train_data Data frame containing the training data.
#' @param batch_id Column name indicating cohort or batch membership for each sample.
#' @param target_id Column name of the target variable.
#'
#' @return A named list with the row indices of the training samples of each fold (all samples outside the
#'   validation cohort), named \code{Out_<cohort>}.
#'
#' @details Stops with an error if there are fewer than 2 cohorts, or if a cohort has samples of a single class
#'   (its AUROC and AUPRC could not be computed).
#'
#' @keywords internal
construct_leave_one_cohort_out_folds = function(train_data, batch_id, target_id){

  cohort <- as.character(train_data[[batch_id]])
  cohorts <- unique(cohort)
  if (length(cohorts) < 2) {
    stop("Leave-one-cohort-out cross-validation needs at least 2 cohorts in `batch_var`.\n")
  }

  # The AUROC and AUPRC of a validation cohort need samples of both classes
  n_classes <- sapply(cohorts, function(co) length(unique(train_data[[target_id]][cohort == co])))
  if (any(n_classes < 2)) {
    stop("Cohort(s) with samples of a single class, which cannot be validation folds: ",
         paste(cohorts[n_classes < 2], collapse = ", "), ".\n")
  }

  multifolds <- lapply(cohorts, function(co) which(cohort != co))
  names(multifolds) <- paste0("Out_", make.names(cohorts))

  return(multifolds)
}

#' Calculate Cross-Validated Metrics for Machine Learning Models
#'
#' This function computes cross-validated performance metrics for a trained machine learning model,
#' including AUROC, AUPRC, Accuracy, and other threshold-based metrics derived from out-of-fold predictions.
#' It also handles hyperparameter tuning by selecting the optimal parameter set based on a specified metric.
#'
#' @param ml_model A trained machine learning model object containing `Prediction_folds` (out-of-fold predictions),
#'   `Results_folds` and `Resample_matrix`.
#' @param metric Character string specifying the metric to optimize when selecting hyperparameters. Either `"AUROC"` or `"AUPRC"`.
#' @param hyperparameters Character vector of hyperparameter column names of `Prediction_folds` to evaluate. For a model
#'   without hyperparameters (treebag), `"parameter"` is used: the column that holds `"none"`. With `NULL`, no
#'   hyperparameter tuning is performed and all resamples get the same aggregated value.
#' @param summary Character. How each hyperparameter combination is summarized across resamples to select it:
#'   \code{"median"} (default; median over the out-of-fold predictions of all resamples) or \code{"mean"} (one value
#'   per resample, then their mean: each resample weighted equally, whatever its size).
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{Prediction_folds}}{Data frame of out-of-fold predictions with computed metrics for each resample and hyperparameter combination,
#'     sorted by resample, hyperparameters and decreasing predicted probability.}
#'   \item{\code{Resample_matrix}}{Data frame of per-resample performance metrics (AUROC, AUPRC, Accuracy) for the tuned model.}
#'   \item{\code{Results_folds}}{Median AUROC, AUPRC and Accuracy of each hyperparameter combination.}
#'   \item{\code{bestTune}}{Optimal hyperparameter configuration based on the selected metric. Set to `"none"` if no hyperparameters are provided.}
#' }
#'
#' @details
#' The function performs the following steps:
#' 1. Calculates AUROC and AUPRC for each resample in `Prediction_folds` using `calculate_auc_roc_resample()` and `calculate_auc_prc_resample()`.
#' 2. Computes threshold-based metrics (Accuracy, Sensitivity, Specificity, Precision, F1-score, MCC) for each resample using `get_sensitivity_specificity()`.
#' 3. If hyperparameters are provided:
#'    - Aggregates metrics across all resamples per hyperparameter combination.
#'    - Selects the best hyperparameters based on the `metric` argument.
#'    - Filters predictions and recomputes metrics for the tuned configuration.
#' 4. If no hyperparameters are provided, aggregates metrics across all resamples.
#' 5. Updates `Resample_matrix` and returns all relevant components.
#'
#' This workflow ensures robust cross-validation evaluation and hyperparameter tuning in a reproducible way.
#'
#' @keywords internal
calculate_cv_metrics = function(ml_model, metric, hyperparameters = NULL, summary = "median"){

  ## List hyperparameters
  if(is.null(hyperparameters)==F){
    group_vars = c("Resample", hyperparameters)
  }else{
    group_vars = "Resample"
  }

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
  if (!is.null(hyperparameters) && anyNA(ml_model$Prediction_folds$yes)) {
    failed = ml_model$Prediction_folds %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(hyperparameters))) %>%
      dplyr::summarise(failed = anyNA(yes), .groups = "drop")
    if (all(failed$failed)) stop("No hyperparameter combination could compute class probabilities in every fold.")
    ml_model$Prediction_folds = ml_model$Prediction_folds %>%
      dplyr::semi_join(failed[!failed$failed, hyperparameters, drop = FALSE], by = hyperparameters)
    warning(sum(failed$failed), " hyperparameter combination(s) excluded: class probabilities missing in at least one fold.", call. = FALSE)
  }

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

  if(is.null(hyperparameters) == F){
    # -------------------------------------------------------------------------

    ############# Results_folds (when there are hyperparameters)

    # If the model includes hyperparameters, we first evaluate the performance of each hyperparameter combination using the out-of-fold predictions stored in `Prediction_folds`.
    # Step 1 - Evaluate hyperparameter combinations
    #    Predictions are grouped by the hyperparameter values (not by Resample).
    #    This allows aggregating performance across all CV resamples for each hyperparameter configuration.
    #    The median AUROC, AUPRC, and Accuracy are computed to obtain robust estimates of performance.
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
    if (summary == "mean") {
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
    } else {
      ml_model$Results_folds <- ml_model$Prediction_folds %>%
        dplyr::group_by(dplyr::across(dplyr::all_of(hyperparameters))) %>% ## here we only group by hyperparameter not resample (to choose best hyperparams combination)
        dplyr::summarise(
          AUROC = median(AUROC, na.rm = TRUE),
          AUPRC = median(AUPRC, na.rm = TRUE),
          Accuracy = median(Accuracy, na.rm = TRUE),
          .groups = "keep"  # Ensures all groups are retained
        ) %>%
        dplyr::ungroup()
    }

    ##### Hyperparameter tuning
    tune = which.max(data.frame(ml_model$Results_folds)[,metric]) # Tuning parameter (select combination with top AUROC or AUPRC)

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
      dplyr::ungroup()

  }else{

    # -------------------------------------------------------------------------

    ############# Results_folds (when there are no hyperparameters)

    # Aggregate cross-validation performance across resamples
    # Here we summarise the performance metrics obtained from the out-of-fold predictions stored in `Prediction_folds`.
    # Since metrics such as AUROC, AUPRC, and Accuracy are computed per resample (fold x repeat), we aggregate them to obtain a single
    # representative value for the model. The median is used instead of the mean to provide a more robust estimate that is less sensitive
    # to extreme values across folds (in other words, i am taking the mediam across resamples).
    # Steps:
    # 1. Compute the median AUROC, AUPRC, and Accuracy across all resamples.
    # 2. Remove hyperparameter-related columns and redundant performance summaries from `Results_folds`.
    # 3. Append the aggregated metrics (`df_avg`) to `Results_folds`.

    # Finally, `bestTune` is set to `"none"` because this workflow does not involve hyperparameter tuning; the model is trained with fixed settings.
    # Result:
    # - `Results_folds` now contains the aggregated cross-validation performance metrics for the model.

    # -------------------------------------------------------------------------

    df_avg <- ml_model$Prediction_folds %>%
      dplyr::summarise(
        AUROC = median(AUROC, na.rm = TRUE),
        AUPRC = median(AUPRC, na.rm = TRUE),
        Accuracy = median(Accuracy, na.rm = TRUE),
        .groups = "keep"  # Ensures all groups are retained
      ) %>%
      dplyr::ungroup()

    ml_model$Results_folds <- ml_model$Results_folds %>%
      dplyr::select(-dplyr::all_of(hyperparameters), -Accuracy, -Kappa, -AccuracySD, -KappaSD) %>%
      dplyr::bind_cols(df_avg)

    ml_model$bestTune = tibble::tibble(parameter = "none")
  }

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
    { if ("Resample" %in% colnames(.)) dplyr::select(., -Resample) else . }


  return(list(
    Prediction_folds = ml_model$Prediction_folds,   # Contains all out-of-fold predictions per resample and hyperparameter combination, with computed metrics (AUROC, AUPRC, Accuracy, etc.).
    Resample_matrix = ml_model$Resample_matrix,     # Contains per-resample performance metrics (AUROC, AUPRC, Accuracy) for the tuned model.
    Results_folds = ml_model$Results_folds,         # Aggregated performance metrics (median AUROC, AUPRC, Accuracy) per hyperparameter combination.
    bestTune = ml_model$bestTune                    # The optimal hyperparameter configuration selected based on the chosen metric.
  ))

}


#' Compute SHAP Values for Machine Learning Models
#'
#' This function calculates SHAP (SHapley Additive exPlanations) values to assess feature importance
#' for the final model selected by \code{compute_features.training.ML()}, i.e. the model trained on all
#' training samples with the tuned hyperparameters. SHAP values are computed for every training sample,
#' on the features of the final model, so each feature has the same definition for all samples (including
#' features built by a custom fold construction function, which are computed once on all training samples).
#' It supports both classification and survival tasks.
#'
#' @param model_trained The trained model returned as \code{$Model} by \code{compute_features.training.ML()}
#'   (e.g. \code{res$Model}). Everything else is taken from it:
#'   \itemize{
#'     \item Classification: the caret \code{train} object; features of the training samples from
#'       \code{$trainingData}; SHAP values explain the predicted probability of the positive class (\code{"yes"}).
#'     \item Survival: the final fitted model in \code{$Model_object}; features of the training samples from
#'       \code{$trainingData} (the \code{time} and \code{event} columns are not used as features);
#'       SHAP values explain the predicted risk score.
#'   }
#' @param task_type Character. Either `"classification"` (default) or `"survival"`.
#' @param seed Integer. Random seed for reproducible SHAP values (they are Monte Carlo estimates).
#'   Default: \code{123}. Use \code{NULL} to leave the random number generator untouched.
#'
#' @return A data frame of SHAP values, with rows corresponding to training samples (sample IDs as rownames)
#'   and columns to the features of the final model. Values are in the units of the model output
#'   (probability of the positive class for classification, risk score for survival). The average prediction
#'   of the model on the training samples is stored in the attribute \code{"baseline"}: for each sample, the
#'   baseline plus the sum of its SHAP values equals its prediction. If the model predicts the same value for
#'   all samples, a warning is issued and \code{NULL} is returned.
#'
#' @details
#' SHAP values are estimated with \code{fastshap::explain()} (100 Monte Carlo simulations per feature), using
#' the training samples both as the samples to explain and as background data.
#'
#' Because the final model was trained on the samples it explains, SHAP values describe how the model uses each
#' feature on its training data. With flexible models and small datasets, a model that overfits can assign
#' importance to features that help fit the training samples but do not generalize: compare the training
#' performance with the cross-validation performance before interpreting them.
#'
#' @examples
#' \dontrun{
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' res <- compute_features.training.ML(features_train = X,
#'                                     target_var = data_example_classification$target,
#'                                     task_type = "classification",
#'                                     trait.positive = "1",
#'                                     k_folds = 5,
#'                                     n_rep = 2)
#'
#' shap <- compute_shap_values(res$Model, task_type = "classification")
#' head(shap)
#'
#' # Global importance: mean absolute SHAP value of each feature
#' sort(colMeans(abs(shap)), decreasing = TRUE)
#' }
#'
#' @import dplyr
#' @import caret
#' @export
compute_shap_values <- function(model_trained, task_type = "classification", seed = 123) {

  if (task_type == "classification") {

    ensure_caret() # the "knn" model needs caret attached (see ensure_caret())

    # Final model: the caret train object; caret stores its training data (outcome renamed to ".outcome")
    # in $trainingData, with the features used by the final model
    if (!inherits(model_trained, "train") || is.null(model_trained$trainingData)) {
      stop("For classification, model_trained must be the caret train object returned as $Model by ",
           "compute_features.training.ML() (e.g. res$Model), with $trainingData.")
    }
    fit <- model_trained
    X <- as.data.frame(model_trained$trainingData)
    X$.outcome <- NULL

    pred_fun <- function(object, newdata) {
      stats::predict(object, newdata, type = "prob")[, "yes"]
    }

  } else if (task_type == "survival") {

    ensure_censored()

    # Final model: $Model_object, fitted on all training samples; compute_k_fold_CV_survival() stores its
    # training data (features + "time" + "event") in $trainingData
    if (is.null(model_trained$Model_object) || is.null(model_trained$trainingData)) {
      stop("For survival, model_trained must be the $Model returned by compute_features.training.ML() ",
           "(e.g. res$Model), with $Model_object and $trainingData. Models trained with an older pipeML ",
           "version do not store $trainingData: retrain the model.")
    }
    fit <- model_trained$Model_object
    X <- as.data.frame(model_trained$trainingData)
    X <- X[, setdiff(colnames(X), c("time", "event")), drop = FALSE]

    pred_fun <- function(object, newdata) {
      # Outcome columns are NULL on purpose: SHAP only needs the standardized risk scores, and newdata holds
      # features only, so the C-index evaluation (which needs time/event) must not run
      prediction <- predict_and_evaluate_survival(object, newdata, NULL, NULL)
      as.numeric(unlist(prediction$preds))
    }

  } else {
    stop("task_type must be either 'classification' or 'survival'")
  }

  # SHAP values are 0 for every feature if the model predicts the same value for all samples
  if (length(unique(round(pred_fun(fit, X), 5))) == 1) {
    warning("The final model predicts the same value for all training samples. SHAP values cannot be calculated")
    return(NULL)
  }

  cat("Computing SHAP values of the final model on", nrow(X), "training samples and", ncol(X), "features...\n")

  # Computed sequentially: fastshap's parallel mode does not seed its workers, so its results are not reproducible
  shap_values <- fastshap::explain(
    object = fit,
    X = X,
    pred_wrapper = pred_fun,
    newdata = X,
    nsim = 100,
    adjust = TRUE,
    seed = seed
  )

  shap_df <- as.data.frame(shap_values)
  rownames(shap_df) <- rownames(X)
  attr(shap_df, "baseline") <- attr(shap_values, "baseline")

  cat("SHAP analysis finished! \n\n")

  return(shap_df)
}

#' Reset foreach backend to sequential
#'
#' Internal helper that unregisters any active parallel backend used by
#' \pkg{foreach} and restores the sequential backend via
#' \code{foreach::registerDoSEQ()}. This is used to ensure that parallel
#' clusters created during model training are properly released and that
#' subsequent operations run sequentially.
#'
#' @keywords internal
unregister_dopar <- function() {
  if (!is.null(foreach::getDoParRegistered())) {
    # switch back to sequential backend
    foreach::registerDoSEQ()
    gc()
  }
}

#' Ensure the censored package is loaded
#'
#' Internal helper that loads the \pkg{censored} namespace, which registers the
#' "censored regression" engines used by \pkg{parsnip}. Loading the namespace is
#' sufficient; the package does not need to be attached.
#'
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
    list(booster = xgboost::xgb.train(params = params, data = dtrain, nrounds = param$nrounds, ...))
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

#' Train a caret model, with pipeML's xgbTree definition
#'
#' Internal wrapper around \code{caret::train()} that replaces \code{method = "xgbTree"} with
#' \code{xgbtree_model()} and keeps \code{"xgbTree"} as the \code{method} of the returned object.
#'
#' @param ... Arguments passed to \code{caret::train()}.
#' @param method Character. caret method name.
#'
#' @return A caret \code{train} object.
#'
#' @keywords internal
caret_train <- function(..., method) {
  if (!identical(method, "xgbTree")) return(caret::train(..., method = method))
  fit <- caret::train(..., method = xgbtree_model())
  fit$method <- "xgbTree"
  fit
}

#' Preprocess Features for Machine Learning
#'
#' This function preprocesses a set of features by removing features with
#' near-zero variance and highly correlated features. It ensures that the
#' resulting feature set is more suitable for machine learning models. It receives the features only:
#' the callers set the outcome columns aside and add them back, so the outcome is not used.
#'
#' @param data A data frame with the numeric features only (no outcome column).
#' @param cor_thresh A numeric value between 0 and 1 specifying the correlation
#'   threshold for removing highly correlated features. Default is \code{0.9}.
#'
#' @details
#' The preprocessing steps include:
#' \enumerate{
#'   \item Removing near-zero variance features (using \code{caret::nearZeroVar}).
#'   \item Removing highly correlated features: for each pair with an absolute correlation above
#'         the threshold, one of the two is removed (using \code{caret::findCorrelation}).
#' }
#'
#' The function stops if a feature is not numeric, or if no feature is left after preprocessing.
#'
#' @return A data frame with the features that are kept (same rows).
#'
#' @examples
#' \dontrun{
#' library(caret)
#' library(dplyr)
#'
#' set.seed(123)
#' df <- data.frame(
#'   feature1 = c(1, 1, 1, 1, 1),             # constant
#'   feature2 = c(1, 2, 3, 4, 5),             # numeric
#'   feature3 = c(1, 2, 3, 4, 5) * 2          # highly correlated with feature2
#' )
#'
#' clean_df <- preprocess_features(df, cor_thresh = 0.9)
#' }
#'
#' @importFrom dplyr select all_of
#' @importFrom caret nearZeroVar findCorrelation
#'
#' @keywords internal
preprocess_features <- function(data, cor_thresh = 0.9) {

  non_numeric <- names(data)[!vapply(data, is.numeric, logical(1))]
  if (length(non_numeric) > 0) {
    stop("All features must be numeric. Non-numeric features: ", paste(utils::head(non_numeric, 10), collapse = ", "),
         if (length(non_numeric) > 10) paste0(" ... (", length(non_numeric), " in total)"))
  }

  # ---- Step 1: Remove near-zero variance features ----
  if (ncol(data) > 0) {
    nzv <- caret::nearZeroVar(data, saveMetrics = TRUE)
    data <- data[, !nzv$nzv, drop = FALSE]
  }

  # ---- Step 2: Remove highly correlated features ----
  if (ncol(data) > 1) {
    cor_matrix <- stats::cor(data, use = "pairwise.complete.obs")
    high_cor <- caret::findCorrelation(cor_matrix, cutoff = cor_thresh)
    if (length(high_cor) > 0) {
      data <- data[, -high_cor, drop = FALSE]
    }
  }

  if (ncol(data) == 0) {
    stop("No feature is left after preprocessing: all the features have near-zero variance or are highly correlated.")
  }

  return(data)
}

# Not used: the final classification model of the custom-fold path (with tunable arguments) is built in
# compute_k_fold_CV() with the bestTune selected by `metric`. This function built it a first time with the bestTune
# selected by Accuracy, and all its outputs were then replaced (see CLAUDE.md, Feature Preprocessing). Kept for reference.

# #' Train model with optimized hyperparameters for classification tasks
# #'
# #' Used with a custom fold construction function that has tunable arguments.
# #' Given the cross-validation results of one model, this function rebuilds
# #' the features on all training samples with the selected feature parameters,
# #' preprocesses them, and trains the model on the complete training data with
# #' the selected hyperparameters. It does not run the cross-validation itself.
# #'
# #' @param train_data A data frame containing the full training dataset,
# #'   including predictors and the target variable.
# #' @param optimized The cross-validation results of one model: one element of the
# #'   list returned by \code{aggregate_results()}, with \code{bestTune} (selected model
# #'   hyperparameters and feature parameters), \code{Results_folds},
# #'   \code{Prediction_folds} and \code{Resample_matrix}.
# #' @param ml_method A character string specifying the machine learning method
# #'   to be passed to \code{caret::train} (\code{"lasso"} and \code{"ridge"} are trained as \code{"glmnet"}).
# #' @param fold_construction_fun The custom fold construction function, called with
# #'   \code{bestune} to build the features of all training samples.
# #' @param fold_construction_args_fixed A named list of additional fixed arguments
# #'   to pass to \code{fold_construction_fun}.
# #' @param preprocess Logical. If \code{TRUE} (default), the training features are preprocessed with
# #'   \code{preprocess_features()}.
# #'
# #' @details
# #' The workflow proceeds in the following steps:
# #' \enumerate{
# #'   \item Takes the selected hyperparameters from \code{optimized$bestTune}.
# #'   \item Reconstructs the training set using \code{fold_construction_fun} and
# #'         the selected feature parameters.
# #'   \item Preprocesses the training features by removing near-zero variance
# #'         and highly correlated features
# #'         (via \code{\link{preprocess_features}}), if \code{preprocess = TRUE}.
# #'   \item Retrains the model on the complete training data with the selected
# #'         model hyperparameters (\code{bestTune} without the feature parameters).
# #' }
# #'
# #' The returned model is a \code{caret} model object that includes
# #' additional elements derived from the custom cross-validation.
# #'
# #' @return A list with the following components:
# #' \describe{
# #'   \item{\code{Model}}{A trained \code{caret} model object with the cross-validation
# #'         results attached in \code{Results_folds}, \code{Prediction_folds} and \code{Resample_matrix}.}
# #'   \item{\code{training_set}}{The final preprocessed training dataset.}
# #'   \item{\code{custom_output}}{Custom output from \code{fold_construction_fun}, plus the
# #'         selected feature parameters in \code{Parameters}.}
# #' }
# #'
# #' @examples
# #' \dontrun{
# #' # agg: output of aggregate_results() (one element per model); the second one is "rf"
# #' result <- wrapper_train_best_hyperparams_classification(
# #'   train_data = train_data,
# #'   optimized  = agg[[2]],
# #'   ml_method  = "rf",
# #'   fold_construction_fun = your_fold_fun,
# #'   fold_construction_args_fixed = list(arg1 = "value")
# #' )
# #'
# #' result$Model
# #' }
# #'
# #' @seealso \code{\link{compute_custom_k_fold_CV}},
# #'   \code{\link{preprocess_features}}
# #' @keywords internal
# #' @importFrom caret train trainControl
# wrapper_train_best_hyperparams_classification <- function(train_data, optimized, ml_method, fold_construction_fun, fold_construction_args_fixed, preprocess = TRUE) {
# 
#   # Extract optimized hyperparams
#   besttune <- optimized$bestTune
# 
#   # Create complete training set using tuned hyperparams from custom function
#   training_all <- do.call(fold_construction_fun,
#                           c(list(data = train_data, bestune = optimized$bestTune), fold_construction_args_fixed))
# 
#   # Preprocess features
#   training_set <- if (preprocess) preprocess_features(training_all[[1]], cor_thresh = 0.9, target_col = "target") else training_all[[1]]
# 
#   # Wrap correct model type for lasso and ridge
#   if(ml_method == "lasso"){
#     ml_method = "glmnet"
#   }else if(ml_method == "ridge"){
#     ml_method = "glmnet"
#   }
# 
#   # Retrain ML model with tuned ML hyperparams
#   fit <- caret_train(
#     target ~ .,
#     data = training_set,
#     method = ml_method,
#     trControl = caret::trainControl(method = "none", allowParallel = F, classProbs = TRUE),
#     tuneGrid = besttune %>% select(-colnames(training_all[[3]]))
#   )
# 
#   # Return caret-like object
#   fit$Results_folds  <- optimized$Results_folds
#   fit$Prediction_folds     <- optimized$Prediction_folds
#   fit$Resample_matrix <- optimized$Resample_matrix ## Resample matrix contains the performance per resample with tuned param conf
# 
#   ##### training_all[[2]] needs to be filter to return only features from training_set (not possible because we need to generalize custom_fold function so sometimes the structure will be different)
# 
#   return(list(Model = fit, training_set = training_set, custom_output = c(training_all[[2]], list("Parameters" = training_all[[3]]))))
# }

#' Train the Best Survival Model Using Optimized Hyperparameters
#'
#' Fits a survival model on the full training data using the optimal
#' hyperparameters obtained from cross-validation. Used with a custom fold
#' construction function.
#' This wrapper ensures consistent retraining for different survival
#' model types (Cox, penalized Cox, AFT, tree-based, or ensemble models),
#' and supports preprocessing pipelines such as CellTFusion through a
#' user-provided fold construction function.
#'
#' @param train_data A data frame containing the original training data
#'   used for cross-validation (features plus \code{time} and \code{event}), passed to
#'   \code{fold_construction_fun} as \code{data}.
#' @param optimized The cross-validation results of one model (one element of the output of
#'   [`aggregate_results()`]): `Results_folds`, `Prediction_folds`, `Resample_matrix` and `bestTune`.
#'   With tunable arguments, `bestTune` is a data frame with the selected feature parameters and model
#'   hyperparameters; without them, a list with the model hyperparameters and `fold_construction_args_fixed`.
#' @param ml_method Character string specifying the survival model to train.
#'   Must be one of:
#'   \itemize{
#'     \item `"cox_ph_survival"` - Cox proportional hazards model.
#'     \item `"proportional_hazards_glmnet"` - Penalized Cox (elastic net).
#'     \item `"survreg_flexsurv"` - Parametric AFT model.
#'     \item `"rand_forest_partykit"` - Random survival forest via `partykit`.
#'     \item `"rand_forest_aorsf"` - Oblique random survival forest.
#'     \item `"decision_tree_partykit"` - Single survival tree.
#'     \item `"bag_tree_rpart"` - Bagged CART-based survival trees.
#'     \item `"boost_tree_mboost"` - Gradient boosting for censored data.
#'   }
#'   `"rand_forest_partykit"` and `"boost_tree_mboost"` are supported here but are not run by default
#'   (they are commented out of `model_list` in [`compute_k_fold_CV_survival()`]).
#' @param fold_construction_fun A custom function used to construct folds and
#'   preprocessed data (e.g., `prepare_CellTFusion_folds()`).
#'   Must accept the arguments `data` and `bestune`. Called with `bestune`, it returns a list with the features
#'   built on all training samples plus `time` and `event`, its custom output, and the selected parameters.
#' @param fold_construction_args_fixed A named list of fixed arguments to pass
#'   to `fold_construction_fun()` (e.g., paths, deconvolution matrices, etc.).
#' @param outcome_col Character string naming the survival time column
#'   (default = `"time"`).
#' @param event_col Character string naming the event indicator column
#'   (default = `"event"`).
#' @param preprocess Logical. If `TRUE` (default), the training features are preprocessed with
#'   `preprocess_features()`.
#'
#' @details
#' This function performs the following steps:
#' \enumerate{
#'   \item Extracts the optimal hyperparameters from the `optimized` object.
#'   \item Reconstructs the training dataset using the provided
#'         `fold_construction_fun()`, including any custom preprocessing
#'         or feature generation.
#'   \item Preprocesses the features (`preprocess_features()`), if `preprocess = TRUE`.
#'   \item Applies the optimal model hyperparameters to the model specification (the feature parameters
#'         are only used by `fold_construction_fun`).
#'   \item Fits the final model using the full training data. If the fit fails, a warning is given and
#'         `NULL` is returned, so the model is excluded.
#' }
#'
#' If the selected model type has no tunable hyperparameters,
#' the function automatically detects this and proceeds with
#' the default model configuration.
#'
#' @return `NULL` if the final fit fails. Otherwise a named list containing:
#' \describe{
#'   \item{`Model`}{A list containing the model name (`model`), the fitted workflow (`fitted`),
#'   the cross-validation results (`Results_folds`, `Prediction_folds`, `Resample_matrix`)
#'   and the selected model hyperparameters (`bestTune`; the feature parameters are in
#'   `custom_output$Parameters`).}
#'   \item{`training_set`}{The final training set used for fitting (preprocessed if `preprocess = TRUE`).}
#'   \item{`custom_output`}{Additional data returned by the custom fold construction
#'   function (e.g., CellTFusion outputs), plus its third element in `Parameters`.}
#' }
#'
#' @keywords internal
#' @importFrom tune tune
wrapper_train_best_hyperparams_survival <- function(train_data,
                                                    optimized,
                                                    ml_method,
                                                    fold_construction_fun,
                                                    fold_construction_args_fixed,
                                                    outcome_col = "time",
                                                    event_col = "event",
                                                    preprocess = TRUE) {
  ensure_censored()


  # Extract optimized hyperparams
  besttune <- optimized$bestTune

  # Build full training data using tuned hyperparams
  training_all <- do.call(
    fold_construction_fun,
    c(list(data = train_data, bestune = besttune), fold_construction_args_fixed)
  )

  # training_all[[1]]: features
  # training_all[[2]]: custom CellTFusion output, etc.
  # training_all[[3]]: parameter table

  # Preprocess features (the outcome columns are set aside and added back)
  training_set <- training_all[[1]]
  if (preprocess) training_set <- cbind(preprocess_features(training_set[setdiff(names(training_set), c("time", "event"))]),
                                        training_set[c("time", "event")])

  # Define the model specification based on ml_method
  model <- ml_method
  model_spec <- NULL

  if (model == "cox_ph_survival") {
    model_spec <- parsnip::proportional_hazards(mode = "censored regression", engine = "survival")

  } else if (model == "proportional_hazards_glmnet") {
    model_spec <- parsnip::proportional_hazards(
      penalty = tune(), mixture = tune(),
      mode = "censored regression", engine = "glmnet"
    )

  } else if (model == "survreg_flexsurv") {
    model_spec <- parsnip::survival_reg(mode = "censored regression", engine = "flexsurv")

  } else if (model == "rand_forest_partykit") {
    model_spec <- parsnip::rand_forest(trees = tune(), mode = "censored regression", engine = "partykit")

  } else if (model == "rand_forest_aorsf") {
    model_spec <- parsnip::rand_forest(trees = tune(), mode = "censored regression", engine = "aorsf")

  } else if (model == "decision_tree_partykit") {
    model_spec <- parsnip::decision_tree(mode = "censored regression", engine = "partykit")

  } else if (model == "bag_tree_rpart") {
    model_spec <- parsnip::bag_tree(mode = "censored regression", engine = "rpart")

  } else if (model == "boost_tree_mboost") {
    model_spec <- parsnip::boost_tree(trees = tune(), mode = "censored regression", engine = "mboost")

  } else {
    stop("Unsupported survival model: ", model)
  }

  model_hyperparams <- if (is.data.frame(besttune)) {
    # Case 1: besttune is a data.frame --> means it has tunable params
    besttune %>%
      dplyr::select(-dplyr::all_of(colnames(training_all[[3]])))

  } else if (is.list(besttune)) {
    # Case 2: besttune is a list --> means came from fixed params
    besttune[setdiff(names(besttune), names(fold_construction_args_fixed))]

  } else {
    stop("`besttune` must be either a data.frame or a list.")
  }

  # Bagged trees: the number of bags is an engine argument (nbagg), as in compute_ml_survival()
  if (model == "bag_tree_rpart" && !is.null(model_hyperparams$trees)) {
    n_bags <- as.integer(model_hyperparams$trees)
    model_spec <- parsnip::set_engine(model_spec, "rpart", nbagg = !!n_bags)
    model_hyperparams$trees <- NULL
  }

  # If ML model doesnt have hyperparams
  if (is.null(model_hyperparams) || (is.data.frame(model_hyperparams) && ncol(model_hyperparams) == 0) || (is.list(model_hyperparams) && length(model_hyperparams) == 0)){
    model_hyperparams <- NULL
  }

  # Apply hyperparameters to model spec if available
  if (!is.null(model_hyperparams)) {
    model_spec <- do.call(parsnip::set_args, c(list(object = model_spec), model_hyperparams))
  }

  # Build survival formula
  formula_model <- stats::as.formula(paste0("survival::Surv(", outcome_col, ", ", event_col, ") ~ ."))

  wf <- workflows::workflow() %>%
    workflows::add_model(model_spec) %>%
    workflows::add_formula(formula_model)

  # Fit on full training set. A failed fit excludes this model (warning and NULL), as in cross-validation
  fitted <- tryCatch(parsnip::fit(wf, data = training_set), error = function(e) e)
  if (inherits(fitted, "error")) {
    warning("Model ", model, " could not be fitted on all training samples and is excluded: ", conditionMessage(fitted),
            call. = FALSE)
    return(NULL)
  }

  # Create a caret-like output
  fit <- list()
  fit$model <- model
  fit$fitted <- fitted
  fit$Results_folds <- optimized$Results_folds
  fit$Prediction_folds <- optimized$Prediction_folds
  fit$Resample_matrix <- optimized$Resample_matrix
  # Model hyperparameters only (as in classification): the selected feature parameters are in custom_output$Parameters
  fit$bestTune <- if (is.data.frame(besttune)) besttune %>% dplyr::select(-dplyr::all_of(colnames(training_all[[3]]))) else besttune

  # Return the same structure as the classification custom path
  return(list(
    Model = fit,
    training_set = training_set,
    custom_output = c(training_all[[2]], list("Parameters" = training_all[[3]]))
  ))
}

#' Aggregate Cross-Validation Results for Classification or Survival Tasks
#'
#' Aggregates performance metrics from cross-validation experiments for
#' either **classification** or **survival** models.
#' This function takes the resampled predictions (per fold and
#' hyperparameter combination) and computes overall performance summaries,
#' identifies the best hyperparameter configuration, and collates
#' per-resample metrics for detailed inspection.
#'
#' @param all_loaded A nested list containing the results of cross-validation runs.
#'   Each element corresponds to a fold (resample) and holds the results of every model:
#'   \itemize{
#'     \item For classification (output of `compute_custom_k_fold_CV()`): `all_loaded[[fold]][[param]][[model]][[1]]`
#'       is a data frame with one row per test sample and hyperparameter configuration (`rowIndex`, `Resample`,
#'       `obs`, `pred`, the class probabilities, the hyperparameter values and, with tunable arguments, the
#'       feature parameters), and `[[2]]` the **names** of the model hyperparameters.
#'     \item For survival: `all_loaded[[fold]][[param]][[model]]` is a data frame with one row per test sample
#'       and hyperparameter configuration: `predictions`, the C-index of the fold repeated on each row
#'       (`c_index`), `Resample`, `model`, the hyperparameter values and, with tunable arguments, the feature
#'       parameters. A failed fit gives a single row with its error message in `fit_error`.
#'   }
#'   The `[[param]]` level only exists when the custom fold construction function has tunable
#'   arguments; otherwise the structure is `all_loaded[[fold]][[model]]`.
#' @param task Character string specifying the task type.
#'   Must be one of: `"classification"` or `"survival"`.
#'
#' @details
#' The function detects from the nesting of `all_loaded` whether the custom fold construction function had
#' tunable arguments (`has_params`). The model hyperparameters are always there; the feature parameters
#' (tunable arguments) are then handled as extra hyperparameter columns.
#'
#' For **classification** tasks:
#' \itemize{
#'   \item Binds the predictions of all folds and computes Accuracy and Kappa per resample and configuration.
#'   \item Computes their median and MAD (scaled, robust SD) across resamples.
#'   \item Selects the configuration with the highest median Accuracy. This `bestTune` is only provisional:
#'     `compute_k_fold_CV()` selects it again by AUROC or AUPRC with `calculate_cv_metrics()`.
#' }
#'
#' For **survival** tasks:
#' \itemize{
#'   \item Binds the C-index rows of all folds and configurations.
#'   \item Reports the fits that failed, and the resamples where the C-index could not be computed (`NA`, e.g. a
#'     held-out fold without events), and excludes every configuration with a failed fit or an `NA` C-index in
#'     at least one resample, so all configurations are compared over the same resamples. A model without any
#'     configuration left is `NULL`.
#'   \item Computes the median and MAD (scaled, robust SD, as for classification) of the C-index per configuration.
#'   \item Selects the configuration with the highest median C-index.
#' }
#'
#' The function is compatible with results produced by
#' [`compute_k_fold_CV_survival()`] and analogous classification CV pipelines.
#'
#' @return A list of length equal to the number of models evaluated.
#' Each element (`NULL` for a survival model without any configuration left) contains:
#' \describe{
#'   \item{`Prediction_folds`}{The rows of all folds and configurations bound together (see `all_loaded`).}
#'   \item{`Results_folds`}{One row per configuration: classification `Accuracy`, `Kappa`, `AccuracySD`,
#'     `KappaSD` (median and MAD across resamples); survival `c_index_median` and `c_index_mad`.}
#'   \item{`bestTune`}{The selected configuration: model hyperparameters plus, with tunable arguments, the feature
#'     parameters.}
#'   \item{`Resample_matrix`}{Results of the selected configuration: classification, `Accuracy` and `Kappa` per
#'     resample; survival, its rows of `Prediction_folds` (one per test sample, with the C-index of the fold).}
#' }
#'
#'
#' @keywords internal
#'
aggregate_results <- function(all_loaded, task = c("classification", "survival")) {

  # Detect structure (whether has tunable parameters or not)
  if(task == "classification"){
    has_params <-  length(all_loaded[[1]][[1]]) > 3
  }else{
    # With fold construction parameters, each fold holds one list of models per parameter set; without them,
    # each fold holds one data frame of results per model
    has_params <- is.list(all_loaded[[1]][[1]]) && !is.data.frame(all_loaded[[1]][[1]])
  }

  n_folds  <- length(all_loaded)
  n_models <- if (has_params) length(all_loaded[[1]][[1]]) else length(all_loaded[[1]])
  n_params <- if (has_params) length(all_loaded[[1]]) else 1

  results <- vector("list", n_models)

  # ============================================================
  # === CLASSIFICATION =========================================
  # ============================================================
  if (task == "classification") {

    for (m in seq_len(n_models)) {

      all_preds   <- NULL
      hp_cols_all <- character()

      # ---- Gather predictions across folds ----
      for (f in seq_len(n_folds)) {
        if (has_params) {
          for (p in seq_len(n_params)) {
            preds <- all_loaded[[f]][[p]][[m]][[1]]
            hp    <- all_loaded[[f]][[p]][[m]][[2]]

            if (is.null(all_preds)) {
              all_preds <- preds
            } else {
              all_preds <- dplyr::bind_rows(all_preds, preds)
            }

            hp_cols_all <- union(hp_cols_all, hp)
          }
        } else {
          preds <- all_loaded[[f]][[m]][[1]]
          hp    <- all_loaded[[f]][[m]][[2]]

          if (is.null(all_preds)) {
            all_preds <- preds
          } else {
            all_preds <- dplyr::bind_rows(all_preds, preds)
          }

          hp_cols_all <- union(hp_cols_all, hp)
        }
      }

      rownames(all_preds) <- NULL

      if(has_params){
        # Add any extra columns if present
        extra_cols <- setdiff(
          names(all_preds),
          c("rowIndex", "Resample", "obs", "pred", "no", "yes", hp_cols_all)
        )
        if (length(extra_cols) > 0) {
          hp_cols_all <- c(hp_cols_all, extra_cols)
        }
      }

      # ---- Compute metrics per resample ----
      results_matrix <- all_preds %>%
        dplyr::group_by(dplyr::across(dplyr::all_of(hp_cols_all)), Resample) %>%
        dplyr::summarise(
          metrics = list(calculate_accuracy_kappa_resample(obs, pred)),
          .groups = "drop"
        ) %>%
        tidyr::unnest_wider(metrics) %>%
        dplyr::group_by(dplyr::across(dplyr::all_of(hp_cols_all))) %>%
        dplyr::summarise(
          Accuracy   = median(.data$Accuracy_resample),
          Kappa      = median(.data$Kappa_resample),
          AccuracySD = stats::mad(.data$Accuracy_resample),
          KappaSD    = stats::mad(.data$Kappa_resample),
          .groups = "keep"
        )

      # ---- Select best hyperparameters ----
      best_row <- results_matrix %>%
        dplyr::ungroup() %>%
        dplyr::arrange(dplyr::desc(Accuracy)) %>%
        dplyr::slice_max(Accuracy, n = 1, with_ties = FALSE)

      besttune <- best_row %>% dplyr::select(dplyr::all_of(hp_cols_all))

      # ---- Compute resample summaries for besttune ----
      resample_df <- all_preds %>%
        dplyr::inner_join(besttune, by = hp_cols_all) %>%
        dplyr::group_by(Resample) %>%
        dplyr::summarise(
          metrics = list(calculate_accuracy_kappa_resample(obs, pred)),
          .groups = "drop"
        ) %>%
        tidyr::unnest_wider(metrics) %>%
        dplyr::rename(
          Accuracy = Accuracy_resample,
          Kappa = Kappa_resample
        ) %>%
        dplyr::select(Accuracy, Kappa, Resample) %>%
        dplyr::arrange(Resample)

      results[[m]] <- list(
        Prediction_folds = all_preds,
        Results_folds    = results_matrix,
        bestTune         = besttune,
        Resample_matrix  = resample_df
      )
    }

    return(results)
  }

  # ============================================================
  # === SURVIVAL ===============================================
  # ============================================================
  if (task == "survival") {

    for (m in seq_len(n_models)) {

      all_preds   <- NULL
      hp_cols_all <- character()

      # ---- Gather predictions ----
      for (f in seq_len(n_folds)) {
        if (has_params) {
          for (p in seq_len(n_params)) {
            preds <- all_loaded[[f]][[p]][[m]]
            hp_cols <- setdiff(names(preds), c("predictions", "Resample", "rowIndex", "model", "c_index", "fit_error"))
            all_preds <- dplyr::bind_rows(all_preds, preds)
            hp_cols_all <- union(hp_cols_all, hp_cols)
          }
        } else {
          preds <- all_loaded[[f]][[m]]
          hp_cols <- setdiff(names(preds), c("predictions", "Resample",  "rowIndex", "model", "c_index", "fit_error"))
          all_preds <- dplyr::bind_rows(all_preds, preds)
          hp_cols_all <- union(hp_cols_all, hp_cols)
        }
      }

      rownames(all_preds) <- NULL

      # A C-index that could not be computed (NA, e.g. no event in the held-out fold) is handled as a failed fit
      if (!is.null(all_preds) && nrow(all_preds) > 0) {
        if (!"fit_error" %in% names(all_preds)) all_preds$fit_error <- NA_character_
        all_preds$fit_error[is.na(all_preds$fit_error) & is.na(all_preds$c_index)] <-
          "C-index is NA (e.g. no event in the held-out fold)"
      }

      # Failed fits (compute_ml_survival() returned an error, or NA C-index): report them, and exclude every
      # configuration that failed in at least one resample, since its C-index would be summarized over fewer resamples
      if (!is.null(all_preds) && "fit_error" %in% names(all_preds)) {
        failed <- all_preds[!is.na(all_preds$fit_error), , drop = FALSE]
        if (nrow(failed) > 0) {
          if (length(hp_cols_all) > 0) {
            failed_configs <- dplyr::distinct(failed, dplyr::across(dplyr::all_of(hp_cols_all)))
            all_preds <- dplyr::anti_join(all_preds, failed_configs, by = hp_cols_all)
          } else {
            failed_configs <- failed[1, , drop = FALSE]
            all_preds <- all_preds[0, , drop = FALSE]
          }
          n_failed <- nrow(dplyr::distinct(failed, Resample, dplyr::across(dplyr::all_of(hp_cols_all)))) # fits, not rows
          message(sprintf("Model %s: %d fit(s) failed; %d hyperparameter configuration(s) excluded%s. Error: %s",
                          failed$model[1], n_failed, nrow(failed_configs),
                          if (nrow(all_preds) == 0) " (no configuration left: model excluded)" else "",
                          paste(utils::head(unique(failed$fit_error), 3), collapse = " | ")))
        }
        all_preds$fit_error <- NULL
      }

      if (!is.null(all_preds) && nrow(all_preds) > 0){
        # ---- Summarize performance per hyperparameter configuration ----
        results_matrix <- all_preds %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(hp_cols_all))) %>%
          dplyr::summarise(
            c_index_median = stats::median(c_index, na.rm = TRUE),
            c_index_mad    = stats::mad(c_index, na.rm = TRUE), # scaled MAD, as in classification
            .groups = "drop" ## keep only c_index and mad
          ) %>%
          dplyr::arrange(dplyr::desc(c_index_median))

        # ---- Select best configuration ----
        best_row <- results_matrix %>%
          dplyr::slice_max(c_index_median, n = 1, with_ties = FALSE)

        besttune <- best_row %>% dplyr::select(dplyr::all_of(hp_cols_all))

        # ---- Compute per-fold for best config ----
        if(length(hp_cols_all)>0){
          resample_df <- all_preds %>%
            dplyr::inner_join(besttune, by = hp_cols_all) %>%
            dplyr::arrange(Resample)
        }else{
          resample_df = all_preds %>%
            dplyr::arrange(Resample)
        }

        # ---- Store results ----
        results[[m]] <- list(
          Prediction_folds = all_preds,
          Results_folds    = results_matrix,
          bestTune         = besttune,
          Resample_matrix  = resample_df
        )
      }else{
        results[m] <- list(NULL) # results[[m]] <- NULL would delete the element and shift the next models
      }
    }

    return(results)
  }
}


#' Get Hyperparameter Grid for a Classification Method
#'
#' Internal helper that returns the hyperparameter grid evaluated for each
#' classification method during custom-fold cross-validation: \code{compute_k_fold_CV()} passes it to
#' \code{compute_custom_k_fold_CV()}, which trains every row in every fold. The grids are deliberately small so
#' that the full grid can be evaluated in every fold. The standard path (no fold construction function) does not
#' use these grids: it uses caret's default grids, except for lasso and ridge, which use the same \code{lambda}
#' values as here.
#'
#' @param method Character. One of \code{"glmnet"}, \code{"lasso"}, \code{"ridge"},
#'   \code{"rf"}, \code{"svmRadial"}, \code{"treebag"}, \code{"C5.0"}, \code{"knn"},
#'   \code{"rpart"}, \code{"svmLinear"}, or \code{"xgbTree"}.
#' @param train_data Data frame with the training features and the \code{target} column (the only non-feature
#'   column). Only used by \code{"rf"}, to scale \code{mtry} to the number of features (\code{ncol - 1}), and by
#'   \code{"svmRadial"}, to estimate \code{sigma}. \code{compute_k_fold_CV()} passes the fold training data
#'   with the fewest features after preprocessing, the same in all folds, so that the grid is the same in all folds.
#'
#' @return A data frame with one row per hyperparameter combination, suitable as
#'   the \code{tuneGrid} argument of \code{caret::train()}:
#' \describe{
#'   \item{glmnet}{\code{alpha} of 0 or 1, times 20 \code{lambda} values from 0.001 to 1, evenly spaced on
#'     the log scale (40 rows).}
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
    return(expand.grid(alpha = c(0,1), lambda = 10^seq(-3, 0, length = 20)))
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

  stop(paste("No grid defined for method:", method))
}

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
#' parametric survival regression, decision trees, bagging, random forests, and gradient boosting.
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
#'     \item \code{"rand_forest_partykit"} - Random survival forest (ctree-based)
#'     \item \code{"rand_forest_aorsf"} - Oblique random survival forest
#'     \item \code{"boost_tree_mboost"} - Gradient boosting for survival
#'   }
#' @param train_x Optional data frame or matrix of training predictors (features only).
#'   Its number of columns gives the range of \code{mtry} (number of features sampled at each split of the
#'   forests): without \code{train_x}, the forest grids have no \code{mtry} and the engine's default is used.
#'   Its number of rows, with \code{v}, caps \code{min_n} of the tree and the forests; without it, \code{min_n} is
#'   not capped.
#' @param levels Integer specifying how many values to generate per hyperparameter.
#'   Defaults to \code{5}. Must be at least 2.
#' @param v Integer. Number of folds for K-fold cross-validation (default = 5), used to cap \code{min_n}
#'   to the size of the training part of a fold.
#'
#' @return A named list with one numeric vector of values per tuned argument (the grid is all their
#'   combinations), or \code{NULL} for models without tunable hyperparameters:
#'   \itemize{
#'     \item \code{"proportional_hazards_glmnet"}: \code{penalty}, \code{mixture}.
#'     \item \code{"decision_tree_partykit"}: \code{tree_depth}, \code{min_n}.
#'     \item \code{"bag_tree_rpart"}: \code{trees}, the number of bagged trees (25 to 100). It is passed to the
#'       engine as \code{nbagg} (\code{ipred::bagging()}) by \code{compute_ml_survival()} and
#'       \code{wrapper_train_best_hyperparams_survival()}.
#'     \item \code{"rand_forest_aorsf"}, \code{"rand_forest_partykit"}: \code{trees}, \code{min_n}, \code{mtry}.
#'     \item \code{"boost_tree_mboost"}: \code{trees}, \code{min_n}, \code{tree_depth}.
#'   }
#'
#' @details
#' The helper function \code{vs()} internally calls \code{dials::value_seq()}
#' to generate evenly spaced sequences of parameter values across their default ranges.
#' For data-dependent parameters (like \code{mtry}), \code{dials::finalize()}
#' is used to compute appropriate limits based on \code{train_x}.
#'
#' @keywords internal
get_default_hyperparams <- function(model_name, train_x = NULL, levels = 5, v = 5) {
  stopifnot(levels >= 2)

  # --- helpers -----------------------------------------------------------
  vs <- function(param) dials::value_seq(param, n = levels)  # evenly spaced across default range
  p  <- if (!is.null(train_x)) ncol(train_x) else NA_integer_ #number of columns (features)
  n_total <- if (!is.null(train_x)) nrow(train_x) else NA_integer_ #number of rows (samples)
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

  } else if (model_name %in% c("rand_forest_partykit", "rand_forest_aorsf")) {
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

  } else if (model_name == "boost_tree_mboost") {
    # Only the arguments that reach mboost (blackboost): learn_rate, sample_size and stop_iter are dropped by
    # parsnip, and loss_reduction becomes mincriterion, which must be between 0 and 1 (dials' range goes up to 31.6)
    return(list(
      trees          = vs(dials::trees()),
      min_n          = vs(dials::min_n()),
      tree_depth     = vs(dials::tree_depth())
    ))

  } else {
    stop("Unsupported model name: ", model_name)
  }
}

#' Train and Evaluate a Survival Model (Internal)
#'
#' This internal function trains and evaluates a survival model using the **tidymodels**
#' framework. It supports Cox, penalized Cox, AFT, random forests, bagged trees, and
#' gradient boosting survival models.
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
#'     \item `"rand_forest_partykit"` - Random survival forest (ctree engine)
#'     \item `"rand_forest_aorsf"` - Oblique random survival forest
#'     \item `"decision_tree_partykit"` - Single survival tree
#'     \item `"bag_tree_rpart"` - Bagged survival trees
#'     \item `"boost_tree_mboost"` - Gradient boosting for survival data
#'   }
#' @param models_hyperparameters List with one element: the hyperparameter values to apply.
#'   Example: `list(list(trees = 500, min_n = 10))`. Use `list(NULL)` for the engine defaults.
#' @param return_model Logical. If `TRUE`, returns the fitted model along with predictions.
#'   Default is `FALSE`.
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
#' @importFrom tune tune
#' @seealso [predict_and_evaluate_survival()]
#' @keywords internal
compute_ml_survival <- function(df_train, df_test = NULL,
                                outcome_col, event_col,
                                model, models_hyperparameters, return_model = F){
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
  #   - "mboost"   -> Gradient boosting for censored data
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

  } else if (model == "rand_forest_partykit") {
    # Random survival forest via conditional inference framework
    model_spec <- parsnip::rand_forest(
      trees = tune(),
      mode = "censored regression",
      engine = "partykit"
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

  } else if (model == "boost_tree_mboost") {
    # Gradient boosting for censored data
    model_spec <- parsnip::boost_tree(
      trees = tune(),
      mode = "censored regression",
      engine = "mboost"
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


#' Repeated K-fold Cross-Validation for Survival Models (Internal)
#'
#' Performs repeated k-fold cross-validation with hyperparameter tuning for survival
#' models using the **tidymodels** ecosystem. Supports both standard event-stratified
#' K-fold CV and Leave-One-Dataset-Out (LODO) setups. Hyperparameter grids are automatically
#' generated for each model type.
#'
#' The function can:
#' \enumerate{
#'   \item Build folds internally or accept a custom fold construction function.
#'   \item Train multiple survival models with optional hyperparameter tuning.
#'   \item Compute and aggregate the Concordance Index (C-index) across folds.
#'   \item Train the selected model (best median C-index) on all training samples with its tuned
#'     hyperparameters. With `fold_construction_fun`, every model is trained on the features rebuilt on all
#'     training samples, and the best one is kept; without it, only the selected model is retrained.
#' }
#'
#' @param df_features Data frame of predictor variables (features). With `LODO = TRUE`, it also contains the
#'   cohort column named by `batch_id`.
#' @param df_outcome Data frame of survival outcomes (time and event columns).
#' @param outcome_col Character. Name of the survival time column. Must be `"time"`: the custom fold path, the final
#'   fit and the prediction functions use the columns `time` and `event` directly, so other names are not supported.
#' @param event_col Character. Name of the event indicator column (`0 = censored`, `1 = event`). Must be
#'   `"event"` (see `outcome_col`).
#' @param k_folds Integer. Number of folds for K-fold CV.
#' @param n_rep Integer. Number of repeated CV iterations.
#' @param ncores Integer. Number of CPU cores. Without `fold_construction_fun`, the folds run in parallel; with
#'   it and tunable arguments, the parameter combinations of each fold run in parallel. `NULL` or 1: sequential.
#' @param return Logical. Whether to save the plot of the cross-validation C-index in `"Results/"`.
#' @param LODO Logical. If `TRUE`, the folds are stratified by cohort (`batch_id`) and event.
#' @param batch_id Character. Name of the column of `df_features` with the cohort/batch. Required if `LODO = TRUE`.
#'   The column is removed after the folds are built, so the cohort is not a predictor.
#' @param file_name Optional string. Suffix for generated C-index summary PDF saved in `"Results/"`.
#' @param fold_construction_fun Optional custom function that builds the features of each fold (fold-aware
#'   features). It receives `data` (the features plus the `time` and `event` columns), `folds` and `bestune`:
#'   with `bestune = NULL` it saves each fold in `Results/fold_<fold name>.rds`; with `bestune` it returns
#'   the features built on all training samples (plus `time` and `event`), its custom output and the selected
#'   parameters. See the `fold_construction_fun` argument of [compute_features.training.ML()] for the full contract.
#' @param fold_construction_args_fixed Optional list of fixed arguments passed to `fold_construction_fun`.
#' @param fold_construction_args_tunable Optional list of tunable arguments passed to `fold_construction_fun` during hyperparameter tuning.
#' @param seed Integer. Random seed set before the folds are drawn, so fold assignment and model fitting are
#'   reproducible. In the parallel custom-fold branch, each worker iteration is seeded from `seed`, the fold
#'   and the parameter configuration, so results do not depend on worker scheduling. `NULL` leaves the random
#'   number generator untouched.
#' @param preprocess Logical. If `TRUE` (default), near-zero variance and highly correlated features are
#'   removed with `preprocess_features()`: once on all training samples before the cross-validation, or,
#'   with `fold_construction_fun`, on the training part of each fold and on the final training set.
#'
#' @return A named list containing:
#' \describe{
#'   \item{`Model`}{The selected model: a list with the cross-validation results (`Results_folds`,
#'     `Prediction_folds`, `Resample_matrix`), the selected hyperparameters (`bestTune`), the workflow fitted on
#'     all training samples (`Model_object`) and its training data (`trainingData`: features plus `time` and
#'     `event`).}
#'   \item{`ML_Models`}{All survival models with their cross-validation results (`NULL` for a model excluded
#'     because no configuration could be fitted and evaluated).}
#'   \item{`C_index_median`}{Median cross-validation C-index of the selected model.}
#'   \item{`Custom_output`}{Only with `fold_construction_fun`: the custom output of the selected model, plus the
#'     selected feature parameters in `Parameters`.}
#' }
#'
#' @details
#' The function internally:
#' \itemize{
#'   \item Merges predictors and outcomes.
#'   \item Creates stratified folds using **rsample**, either by event or by cohort x event (LODO).
#'   \item Preprocesses the features (`preprocess = TRUE`): once before the cross-validation, or, with
#'     `fold_construction_fun`, on each fold's training table and on the final training set.
#'   \item Builds the hyperparameter grids with [get_default_hyperparams()]. With `fold_construction_fun`,
#'     the `mtry` of the forests is sized from the features built by the function (the fold with the fewest
#'     features), not from the input columns.
#'   \item Evaluates predefined survival models: Cox PH, penalized Cox (glmnet), AFT (flexsurv),
#'     decision trees, bagged trees, and random forests.
#'   \item Aggregates the median and MAD of C-index across resamples with [aggregate_results()], which excludes
#'     every configuration with a failed fit or an `NA` C-index in a resample (a model without any configuration
#'     left is excluded).
#'   \item Trains the selected model on all training samples (see above). The function stops with a clear message
#'     if no model is left.
#' }
#'
#' Without `fold_construction_fun`, the folds run in parallel when `ncores > 1`. With
#' `fold_construction_fun`, the folds are processed one after the other; if it has tunable
#' arguments, the parameter combinations of each fold run in parallel. Additional outputs of
#' the custom function are returned in `Custom_output`.
#'
#' @seealso [compute_ml_survival()], [get_default_hyperparams()], [aggregate_results()]
#' @keywords internal
compute_k_fold_CV_survival <- function(df_features, df_outcome, outcome_col, event_col, k_folds, n_rep, ncores, return = FALSE,
                                       LODO = FALSE, batch_id = NULL, file_name = NULL, fold_construction_fun = NULL,
                                       fold_construction_args_fixed = NULL,
                                       fold_construction_args_tunable = NULL,
                                       seed = 123, preprocess = TRUE){
  ensure_censored()

  if (!is.null(seed)) set.seed(seed)


  # ---------------------------------------------------------------------------
  # Step 2: Merge features and outcomes
  # ---------------------------------------------------------------------------
  # Combine predictor variables (df_features) with survival outcomes (df_outcome)
  # to ensure consistent ordering before creating cross-validation folds.
  #
  df_all <- df_features %>%
    dplyr::bind_cols(df_outcome) ## df with time and event columns

  # ---------------------------------------------------------------------------
  # Step 3: Define cross-validation folds
  # ---------------------------------------------------------------------------
  # Generate stratified K-fold CV partitions using {rsample}.
  #   - If LODO = FALSE -> standard stratification by event rate.
  #   - If LODO = TRUE  -> stratify by cohort x event to preserve domain balance.
  #
  if (isTRUE(LODO)) {
    if (is.null(batch_id) || !batch_id %in% names(df_all)) {
      stop("When LODO = TRUE, you must provide 'batch_id' as a column name in df_all.")
    }

    batch_col <- batch_id

    # Create composite stratification variable: cohort x event
    df_all <- df_all %>%
      dplyr::mutate(strata = interaction(.data[[batch_col]], .data[[event_col]], drop = TRUE))

    folds <- rsample::vfold_cv(
      df_all,
      v = k_folds,
      repeats = n_rep,
      strata = "strata"
    )

  } else {
    cat("Creating stratified v-fold CV (stratified by event rate only)\n")

    folds <- rsample::vfold_cv(
      df_all,
      v = k_folds,
      repeats = n_rep,
      strata = all_of(event_col) # stratify by event indicator only
    )
  }

  ### -------------------------------------------------------------------------
  ### Step 4: Reformat folds to caret-compatible list format
  ### -------------------------------------------------------------------------
  # Convert the rsample object into a list of training indices, enabling reuse
  # of legacy caret-compatible aggregation utilities.
  # Folds are named "Fold1.Rep1", ..., "FoldK.RepN" (same convention as classification), so that
  # Resample labels and custom fold files all match.
  # rsample only sets id2 when repeats > 1 (id = "RepeatR", id2 = "FoldK"); otherwise id = "FoldK".
  #
  fold_num <- as.integer(gsub("\\D", "", if ("id2" %in% names(folds)) folds$id2 else folds$id))
  rep_num  <- if ("id2" %in% names(folds)) as.integer(gsub("\\D", "", folds$id)) else rep(1L, nrow(folds))

  multifolds <- purrr::map(
    seq_len(nrow(folds)),
    ~ folds$splits[[.x]]$in_id
  ) %>%
    purrr::set_names(paste0("Fold", fold_num, ".Rep", rep_num))

  # LODO: the cohort label (batch_id) and the "strata" helper are only used to build the folds. Remove them so
  # they are not used as predictors (as in classification)
  if (isTRUE(LODO)) {
    df_all <- df_all[, setdiff(colnames(df_all), c(batch_id, "strata")), drop = FALSE]
    df_features <- df_features[, setdiff(colnames(df_features), batch_id), drop = FALSE]
  }

  # Standard path: preprocessing features (remove collinear variables and no-variance) on all training samples,
  # before the CV
  if (is.null(fold_construction_fun) && preprocess) {
    df_features <- preprocess_features(df_features)
    df_all <- df_all[, c(colnames(df_features), outcome_col, event_col), drop = FALSE]
  }

  # ---------------------------------------------------------------------------
  # Step 5: Define candidate survival models
  # ---------------------------------------------------------------------------
  # Each model is a tidymodels-compatible specification supporting censored data.
  #
  model_list <- c(
    "cox_ph_survival",              # classical Cox proportional hazards model
    "proportional_hazards_glmnet",  # penalized Cox (LASSO / elastic net)
    "survreg_flexsurv",             # parametric AFT regression
    "decision_tree_partykit",       # single survival tree
    "bag_tree_rpart",               # bagged decision trees
    #"rand_forest_partykit",        # random survival forest (ctree engine)
    "rand_forest_aorsf"             # oblique random survival forest
    #"boost_tree_mboost"            # gradient boosting for survival (optional)
  )

  # ---------------------------------------------------------------------------
  # Step 6: Generate default hyperparameter grids
  # ---------------------------------------------------------------------------
  # Construct model-specific grids (via get_default_hyperparams()).
  # Each element corresponds to a model with tunable parameter ranges.
  #
  model_grids <- purrr::map(model_list, ~ get_default_hyperparams(.x, train_x = df_features, v = k_folds))
  names(model_grids) <- model_list

  # Initialize master list to store everything in memory
  models_all_folds <- vector("list", k_folds*n_rep)

  # ---------------------------------------------------------------------------
  # Step 7: Run nested cross-validation and model training
  # ---------------------------------------------------------------------------
  # Depending on whether fold_construction_fun is defined, this section either:
  #   - Performs standard nested CV (train/test splits within this function), or
  #   - Executes an external custom fold construction pipeline (e.g., CellTFusion).
  #
  # Each fold produces performance results stored for later aggregation.
  if(is.null(fold_construction_fun)){
    # Folds run in parallel when ncores > 1 (sequentially otherwise). Each fold seeds itself from its position,
    # so results do not depend on ncores. The cluster is released also on error.
    use_parallel <- !is.null(ncores) && ncores > 1
    if (use_parallel) {
      cl <- parallel::makeCluster(ncores)
      doParallel::registerDoParallel(cl)
    }
    `%run_folds%` <- if (use_parallel) foreach::`%dopar%` else foreach::`%do%`

    models_all_folds <- tryCatch(
      foreach::foreach(fold_i = seq_along(multifolds), .packages = c("dplyr", "pipeML", "censored")) %run_folds% {
      if (!is.null(seed)) set.seed(seed + fold_i)
      cat("Running fold_i", fold_i, "\n")
      train_idx <- multifolds[[fold_i]]
      test_idx <- setdiff(seq_len(nrow(df_all)), train_idx)

      # Standard path: the features are preprocessed once before the CV (see above), so the CV folds and the
      # final model (Model_object) use the same features
      train_data <- df_all[train_idx, , drop = FALSE]
      test_data <- df_all[test_idx, , drop = FALSE]

      # Run all ML methods for this parameter configuration
      models <- lapply(
        model_list,
        function(method) {
          # Retrieve hyperparameter grid for the current model
          hyperparams <- model_grids[[method]]
          cat("Running ", method, "\n")
          # Fallback: if the model has no tunable parameters, create a single configuration
          if (is.null(hyperparams)) {
            param_grid <- tibble::tibble(.config_id = 1)
          } else {
            param_grid <- tidyr::expand_grid(!!!hyperparams) %>%
              dplyr::mutate(.config_id = row_number())
          }

          model_results <- purrr::map_dfr(1:nrow(param_grid), function(g) {

            current_params <- param_grid[g, , drop = FALSE]

            # Train model and evaluate C-index on the held-out fold
            trained <- compute_ml_survival(df_train = train_data,
                                           df_test = test_data,
                                           outcome_col = outcome_col, event_col = event_col,
                                           model = method,
                                           models_hyperparameters = if (is.null(hyperparams)) NULL else list(
                                             current_params %>% dplyr::select(-.config_id)))

            # Failed fit: one row with the error message (reported and excluded by aggregate_results())
            if (inherits(trained, "pipeML_fit_error")) {
              return(tibble::tibble(model = method, Resample = names(multifolds)[fold_i], fit_error = trained$error) %>%
                       dplyr::bind_cols(current_params %>% dplyr::select(-.config_id)))
            }

            trained %>%
              data.frame() %>%
              dplyr::mutate(
                model = method,
                Resample = names(multifolds)[fold_i],
                rowIndex = test_idx,
              ) %>%
              dplyr::bind_cols(current_params %>% dplyr::select(-.config_id))%>%
              dplyr::relocate(c_index, .after = dplyr::last_col())

          })

        }
      )

      # Results of this fold
      models
      },
      finally = if (use_parallel) {
        parallel::stopCluster(cl)
        unregister_dopar()
      }
    )

    models = aggregate_results(models_all_folds, task = 'survival')
    #names(models) <- model_list[seq_along(models)]
    names(models) <- model_list

    ## Sanity check (each param conf has to be evaluated in all resamples)
    for(i in 1:length(models)){
      if(!is.null(models[[i]])){
        hp_cols_all = names(models[[i]][["bestTune"]]) ### Hyperparameter names
        x = models[[i]][["Prediction_folds"]] %>%
          dplyr::distinct(Resample, dplyr::across(all_of(hp_cols_all))) %>%
          dplyr::count(dplyr::across(all_of(hp_cols_all)), name = "n_resamples") %>%
          dplyr::arrange(desc(n_resamples))

        # Expected number of resamples (folds x repeats)
        expected_resamples <- length(unique(models[[i]][["Prediction_folds"]]$Resample))

        # Sanity check
        if (any(x$n_resamples != expected_resamples)) {
          stop("Inconsistent number of resamples detected for parameter configuration\n",
               paste0(hp_cols_all, collapse = " "))
        }
      }
    }

    custom_outputs = NULL

  }else{
    # Fold files left in Results/ by an interrupted run would be read below as extra resamples: remove them first
    invisible(file.remove(list.files("Results", pattern = "^fold_.*\\.rds$", full.names = TRUE)))

    # Custom fold construction (is running in parallel)
    # The fold function receives the features with the outcome ("time" and "event" columns), as classification
    # receives the "target" column; it must remove them before building features
    do.call(fold_construction_fun, c(list(data = df_all, folds = multifolds), fold_construction_args_fixed, fold_construction_args_tunable))

    ### Extract the file names of the folds
    result_files <- list.files("Results", pattern = "^fold_.*\\.rds$", full.names = TRUE)

    # Fold with the fewest features built by the custom function (after preprocessing, as the models are trained on
    # the preprocessed features): the mtry grid of the forests is sized from it (as the rf grid in classification),
    # not from the input columns, so the grid is the same in all folds and valid in all of them
    grid_data <- NULL
    for (f in result_files) {
      result <- readRDS(f)
      for (r in if (!is.null(result$train_data)) list(result) else result) {
        if (preprocess) r[["train_data"]] <- cbind(preprocess_features(r[["train_data"]][setdiff(names(r[["train_data"]]), c("time", "event"))]),
                                                   r[["train_data"]][c("time", "event")])
        if (is.null(grid_data) || ncol(r[["train_data"]]) < ncol(grid_data)) grid_data <- r[["train_data"]]
      }
    }
    grid_data <- grid_data[, setdiff(colnames(grid_data), c(outcome_col, event_col)), drop = FALSE]
    for (m in intersect(c("rand_forest_partykit", "rand_forest_aorsf"), model_list)) {
      model_grids[[m]]$mtry <- get_default_hyperparams(m, train_x = grid_data, v = k_folds)$mtry
    }

    # With tunable arguments, the parameter combinations of each fold run in parallel when ncores > 1 (sequentially
    # otherwise, as in the standard path). The cluster is created once for all folds and released also on error
    use_parallel <- !is.null(fold_construction_args_tunable) && !is.null(ncores) && ncores > 1
    if (use_parallel) {
      cl <- parallel::makeCluster(ncores)
      doParallel::registerDoParallel(cl)
      on.exit({try(parallel::stopCluster(cl), silent = TRUE); unregister_dopar()})
    }
    `%run_params%` <- if (use_parallel) foreach::`%dopar%` else foreach::`%do%`

    # Iterate across folds and inside each subfold corresponding to each param combination (if exist)
    for (fold_i in seq_along(result_files)) { ### number of folds (k_fold x n_rep)

      result = readRDS(result_files[[fold_i]]) ## per resample

      # Fold name from the file written by fold_construction_fun ("Results/fold_<name>.rds").
      # list.files() sorts alphabetically, so fold_i is not the position in multifolds.
      fold_name <- sub("^fold_(.*)\\.rds$", "\\1", basename(result_files[[fold_i]]))

      # Each fold contains multiple parameter sets (list of lists) --> fold_construction_args_tunable != NULL
      if (!is.null(fold_construction_args_tunable)) {
        models_all_params <- vector("list", length(result))

        foreach_pkgs <- c("dplyr", "caret", "pipeML", "censored")
        models_all_params <- foreach::foreach(parameter_i = seq_along(result),
                                              .packages = foreach_pkgs) %run_params% {

                                                # Workers do not share the main session's RNG: seed each iteration
                                                if (!is.null(seed)) set.seed(seed + 1000L * fold_i + parameter_i)

                                                train_data_i <- result[[parameter_i]][["train_data"]]
                                                test_data_i  <- result[[parameter_i]][["test_data"]]

                                                # Preprocessing features (remove collinear variables and no-variance)
                                                if (preprocess) train_data_i <- cbind(preprocess_features(train_data_i[setdiff(names(train_data_i), c("time", "event"))]),
                                                                                      train_data_i[c("time", "event")])

                                                # Replace in original train/test datasets
                                                result[[parameter_i]][["train_data"]] <- train_data_i

                                                common_features <- intersect(
                                                  colnames(train_data_i),
                                                  colnames(test_data_i)
                                                )

                                                result[[parameter_i]][["test_data"]] <- test_data_i[, common_features, drop = FALSE]

                                                # Run all ML methods for this parameter configuration
                                                models <- lapply(
                                                  model_list,
                                                  function(method) {
                                                    cat("Running model", method, "with param configuration", parameter_i, "and fold", fold_i, "\n")

                                                    # Retrieve hyperparameter grid for the current model
                                                    hyperparams <- model_grids[[method]]

                                                    # Fallback: if the model has no tunable parameters, create a single configuration
                                                    if (is.null(hyperparams)) {
                                                      param_grid <- tibble::tibble(.config_id = 1)
                                                    } else {
                                                      param_grid <- tidyr::expand_grid(!!!hyperparams) %>%
                                                        dplyr::mutate(.config_id = row_number())
                                                    }

                                                    model_results <- purrr::map_dfr(1:nrow(param_grid), function(g) {

                                                      current_params <- param_grid[g, , drop = FALSE]

                                                      # Train model and evaluate C-index on the held-out fold
                                                      trained <- compute_ml_survival(df_train = result[[parameter_i]][["train_data"]],
                                                                                     df_test = result[[parameter_i]][["test_data"]],
                                                                                     outcome_col = outcome_col, event_col = event_col,
                                                                                     model = method,
                                                                                     models_hyperparameters = if (is.null(hyperparams)) NULL else list(
                                                                                       current_params %>% dplyr::select(-.config_id)),
                                                                                     return_model = TRUE)

                                                      # Failed fit: one row with the error message (reported and excluded by aggregate_results())
                                                      if (inherits(trained, "pipeML_fit_error")) {
                                                        return(tibble::tibble(model = method, Resample = fold_name, fit_error = trained$error) %>%
                                                                 dplyr::bind_cols(current_params %>% dplyr::select(-.config_id)) %>%
                                                                 dplyr::bind_cols(result[[parameter_i]][["params"]]))
                                                      }

                                                      trained_df <- trained$Metrics %>%
                                                        data.frame() %>%
                                                        dplyr::mutate(
                                                          model = method,
                                                          Resample = fold_name
                                                        ) %>%
                                                        dplyr::bind_cols(current_params %>% dplyr::select(-.config_id))%>%
                                                        dplyr::bind_cols(result[[parameter_i]][["params"]]) %>%
                                                        dplyr::relocate(c_index, .after = dplyr::last_col())

                                                    })

                                                  }
                                                )

                                                models
                                              }

        # Store all parameter results for this fold
        models_all_folds[[fold_i]] <- models_all_params

      }else { # Custom function does not have hyperparams to tune --> fold_construction_args_tunable != NULL
        train_data_i <- result[["train_data"]]
        test_data_i <- result[["test_data"]]

        # Preprocessing
        if (preprocess) train_data_i <- cbind(preprocess_features(train_data_i[setdiff(names(train_data_i), c("time", "event"))]),
                                              train_data_i[c("time", "event")])

        # Replace
        result[["train_data"]] = train_data_i
        result[["test_data"]] = test_data_i[, setdiff(colnames(train_data_i), "target"), drop = FALSE]

        # Run all ML methods for this parameter configuration
        models <- lapply(
          model_list,
          function(method) {

            # Retrieve hyperparameter grid for the current model
            hyperparams <- model_grids[[method]]

            # Fallback: if the model has no tunable parameters, create a single configuration
            if (is.null(hyperparams)) {
              param_grid <- tibble::tibble(.config_id = 1)
            } else {
              param_grid <- tidyr::expand_grid(!!!hyperparams) %>%
                dplyr::mutate(.config_id = row_number())
            }

            model_results <- purrr::map_dfr(1:nrow(param_grid), function(g) {

              current_params <- param_grid[g, , drop = FALSE]

              # Train model and evaluate C-index on the held-out fold
              trained <- compute_ml_survival(df_train = result[["train_data"]],
                                             df_test = result[["test_data"]],
                                             outcome_col = outcome_col, event_col = event_col,
                                             model = method,
                                             models_hyperparameters = if (is.null(hyperparams)) NULL else list(
                                               current_params %>% dplyr::select(-.config_id)),
                                             return_model = TRUE)

              # Failed fit: one row with the error message (reported and excluded by aggregate_results())
              if (inherits(trained, "pipeML_fit_error")) {
                return(tibble::tibble(model = method, Resample = fold_name, fit_error = trained$error) %>%
                         dplyr::bind_cols(current_params %>% dplyr::select(-.config_id)))
              }

              trained_df <- trained$Metrics %>%
                data.frame() %>%
                dplyr::mutate(
                  model = method,
                  Resample = fold_name
                ) %>%
                dplyr::bind_cols(current_params %>% dplyr::select(-.config_id))%>%
                dplyr::relocate(c_index, .after = dplyr::last_col())

            })

          }
        )

        models_all_folds[[fold_i]] <- models

      }
    }

    if (use_parallel) {
      parallel::stopCluster(cl)  # stop the cluster after parallel execution
      unregister_dopar() #Stop Dopar from running in the background
    }

    # Delete the fold files after using them (as in classification), otherwise the next custom-fold run
    # would read them again together with its own folds
    file.remove(result_files)

    # Step 8: Aggregate results and validate fold consistency
    # ---------------------------------------------------------------------------
    # Combines all model results using aggregate_results().
    # Ensures that each hyperparameter configuration was evaluated across all folds.
    models = aggregate_results(models_all_folds, task = 'survival')
    names(models) <- model_list

    ## Sanity check (each param conf has to be evaluated in all resamples)
    for(i in 1:length(models)){
      if (is.null(models[[i]])) next # model excluded (no configuration could be fitted)
      hp_cols_all = names(models[[i]][["bestTune"]]) ### Hyperparameter names
      x = models[[i]][["Prediction_folds"]] %>%
        dplyr::distinct(Resample, dplyr::across(all_of(hp_cols_all))) %>%
        dplyr::count(dplyr::across(all_of(hp_cols_all)), name = "n_resamples") %>%
        dplyr::arrange(desc(n_resamples))

      # Expected number of resamples (folds x repeats)
      expected_resamples <- length(unique(models[[i]][["Prediction_folds"]]$Resample))

      # Sanity check
      if (any(x$n_resamples != expected_resamples)) {
        stop("Inconsistent number of resamples detected for parameter configuration\n",
             paste0(hp_cols_all, collapse = " "))
      }
    }
  }

  # Seed the final training (random models: forests, bagged trees). Without ncores, the per-fold set.seed() calls
  # above run in this session, with ncores in the workers: without this, the final model depended on ncores
  if (!is.null(seed)) set.seed(seed)

  if(!is.null(fold_construction_fun)){
    if (!is.null(fold_construction_args_tunable)){

      ################################ Train model with optimized hyperparameters

      optimized_models <- lapply(seq_along(model_list), function(i) {
        if (is.null(models[[i]])) return(NULL) # model excluded (no configuration could be fitted)
        cat("\nRunning model...", model_list[i], "\n")
        wrapper_train_best_hyperparams_survival(
          train_data = df_all,
          optimized = models[[i]],
          ml_method = model_list[i],
          fold_construction_fun,
          fold_construction_args_fixed,
          preprocess = preprocess
        )
      })

      # Split components across lists
      training_sets <- lapply(optimized_models, `[[`, "training_set")
      custom_outputs <- lapply(optimized_models, `[[`, "custom_output")
      models           <- lapply(optimized_models, `[[`, "Model")

      # Assign pretty names
      names(training_sets) <- model_list
      names(custom_outputs) <- model_list
      names(models) <- model_list
    }else{

      optimized_models <- lapply(seq_along(model_list), function(i) {
        if (is.null(models[[i]])) return(NULL) # model excluded (no configuration could be fitted)
        cat("\nRunning model...", model_list[i], "\n")

        temp = models[[i]]$bestTune
        models[[i]]$bestTune = c(temp, fold_construction_args_fixed)

        p = wrapper_train_best_hyperparams_survival(
            train_data = df_all,
            optimized = models[[i]],
            ml_method = model_list[i],
            fold_construction_fun,
            fold_construction_args_fixed,
            preprocess = preprocess
          )

        if (is.null(p)) return(NULL) # final fit failed: model excluded (see the warning)

        # Keep bestTune as the original data frame in the returned model: c() above turned it into a plain
        # list (needed by the wrapper), which breaks later steps that expect a table (pruning, SHAP)
        p$Model$bestTune <- temp

        p

      })

      # Split components across lists
      training_sets <- lapply(optimized_models, `[[`, "training_set")
      custom_outputs <- lapply(optimized_models, `[[`, "custom_output")
      models           <- lapply(optimized_models, `[[`, "Model")

      # Assign pretty names
      names(training_sets) <- model_list
      names(custom_outputs) <- model_list
      names(models) <- model_list
    }
  }

  # Step 9: Retrain best model on full data (if tuning performed)
  # ---------------------------------------------------------------------------
  # Once optimal hyperparameters are found per model, retrain the top model
  # using wrapper_train_best_hyperparams_survival().

  #Top model with best accuracy or AUC
  if (all(vapply(models, is.null, logical(1)))) {
    stop("No survival model could be fitted and evaluated (see the messages and warnings above).")
  }
  metrics <- compute_cv_CINDEX(models, plot_results = return, file_name = file_name)

  top_model = metrics[["Top_model"]]
  c_index_median = metrics[["CINDEX_summary"]] %>%
    dplyr::filter(model == top_model) %>%
    dplyr::pull(Median_CINDEX)

  model_metrics = models[[top_model]]

  cat("Best ML model found: ", top_model, "\n")

  ############# Final model used for prediction (Model_object)
  if (!is.null(model_metrics$fitted)) {
    # Custom path: wrapper_train_best_hyperparams_survival() already fitted the best model on the custom
    # features rebuilt on all training samples. Refitting on df_all would use the raw features instead.
    model_metrics[["Model_object"]] <- model_metrics$fitted
  } else {
    # Standard path: CV only produced fold models, so re-train the 'best model' on all training data
    model_metrics[["Model_object"]] <- compute_ml_survival(
                                          df_train = df_all,
                                          outcome_col = "time",
                                          event_col   = "event",
                                          model = top_model,
                                          models_hyperparameters = list(model_metrics$bestTune)
                                        )
    if (inherits(model_metrics[["Model_object"]], "pipeML_fit_error")) {
      stop("The selected model (", top_model, ") could not be fitted on all training samples: ",
           model_metrics[["Model_object"]]$error)
    }
  }

  # Keep the training data of the final model (like caret's $trainingData), so that compute_shap_values() can
  # explain the final model: features + time + event of all training samples
  if (!is.null(model_metrics$fitted)) {
    # Custom path: the custom features rebuilt on all training samples, used to fit the final model
    model_metrics[["trainingData"]] <- training_sets[[top_model]]
  } else {
    # Standard path: the input features ("strata" is only a helper column created for LODO fold stratification)
    model_metrics[["trainingData"]] <- df_all[, setdiff(colnames(df_all), "strata"), drop = FALSE]
  }

  cat("Returning model trained\n")

  output = list("Model" = model_metrics, "ML_Models" = models, "C_index_median" = c_index_median)

  if(!is.null(custom_outputs) && !is.null(custom_outputs[[top_model]])){ # custom output of the selected model (other models may have been excluded)
    output[[length(output)+1]] = custom_outputs[[top_model]]
    names(output)[length(output)] = "Custom_output"
  }

  return(output)
}

#' Summarize and Visualize C-index from Survival Model Cross-Validation (Internal)
#'
#' Aggregates and visualizes C-index (concordance index) results from
#' cross-validation of multiple survival models. Computes median and MAD
#' (median absolute deviation) per model, identifies the top-performing model,
#' and optionally generates a bar plot summarizing performance.
#'
#' @param models Named list of survival model objects (from [aggregate_results()]). Each element contains
#'   a `Resample_matrix` data frame with one row per test sample of each resample (for the selected
#'   configuration), with columns:
#'   \describe{
#'     \item{`c_index`}{C-index of the resample, repeated on each of its rows.}
#'     \item{`Resample`}{Resample identifier (e.g., "Fold1.Rep1").}
#'   }
#'   Excluded models are `NULL` and are ignored.
#' @param file_name Optional character string to name the output PDF saved under
#'   `"Results/CINDEX_CV_methods_<file_name>.pdf"`. If `NULL`, the file is
#'   `"Results/CINDEX_CV_methods_.pdf"`.
#' @param plot_results Logical (default = TRUE). If `TRUE`, saves a bar plot of the median C-index +/- MAD
#'   of each model, with the same layout as the classification AUROC/AUPRC plots ([plot_cv_metric()]): models
#'   sorted from best to worst, selected model in blue, values above the bars and a dashed line at 0.5 (random
#'   prediction).
#'
#' @details
#' - The median and MAD are computed over the rows of `Resample_matrix`, i.e. each resample counts in proportion
#'   to its number of test samples (the same as per resample when the folds have the same size).
#' - The MAD is scaled (`stats::mad()` default, comparable to a standard deviation), as for the classification
#'   AUROC and AUPRC.
#' - Models without cross-validation results (excluded because they could not be fitted) are ignored.
#' - The optional plot displays model performance with error bars +/- MAD (see `plot_results`).
#'
#' @return A list with:
#' \describe{
#'   \item{`CINDEX_summary`}{Tibble with one row per model (`model`, `Median_CINDEX`, `MAD_CINDEX`), sorted from
#'     best to worst.}
#'   \item{`All_folds`}{Tibble with the rows of all models (`model`, `c_index`, `Resample`): one row per test sample
#'     of each resample.}
#'   \item{`Top_model`}{Character string of the model with highest median C-index.}
#' }
#'
#' @seealso [aggregate_results()], [predict_and_evaluate_survival()]
#' @keywords internal
compute_cv_CINDEX <- function(models, file_name = NULL, plot_results = TRUE){
  # Step 1: Extract C-index values per fold from all models
  # ---------------------------------------------------------------------------
  # Each element in `models` must contain $Resample_matrix with columns:
  #   - c_index: numeric value per resample (e.g., per fold)
  #   - Resample: fold identifier (e.g., "Fold1", "Fold2", ...)
  #
  res_cindex <- purrr::map_df(names(models), function(m) {
    model_obj <- models[[m]]
    if (!is.null(model_obj$Resample_matrix) && "c_index" %in% colnames(model_obj$Resample_matrix)) {
      tibble::tibble(
        model = m,
        c_index = model_obj$Resample_matrix$c_index,
        Resample = model_obj$Resample_matrix$Resample
      )
    } else {
      tibble::tibble(model = m, c_index = NA_real_, Resample = NA_character_)
    }
  })

  # Remove missing values (in case some models failed)
  res_cindex <- res_cindex %>% dplyr::filter(!is.na(c_index))

  # ---------------------------------------------------------------------------
  # Step 2: Summarize performance statistics per model
  # ---------------------------------------------------------------------------
  summary_cindex <- res_cindex %>%
    dplyr::group_by(model) %>%
    dplyr::summarise(
      Median_CINDEX = stats::median(c_index, na.rm = TRUE),
      MAD_CINDEX = stats::mad(c_index, na.rm = TRUE), # scaled MAD, as in classification
      .groups = "drop"
    ) %>%
    dplyr::arrange(dplyr::desc(Median_CINDEX))

  # ---------------------------------------------------------------------------
  # Step 3: Optional plotting
  # ---------------------------------------------------------------------------
  if (plot_results) {

    # Same plot as the classification AUROC/AUPRC plots (plot_cv_metric()); a random prediction has a C-index of 0.5
    grDevices::pdf(paste0("Results/CINDEX_CV_methods_", file_name, ".pdf"), width = 10)
    plot(plot_cv_metric(summary_cindex, "CINDEX", chance = 0.5, selected_model = summary_cindex$model[1],
                        selected_by = "C-index", n_resamples = length(unique(res_cindex$Resample)),
                        label = "C-index", wrap_names = TRUE, chance_label = "random prediction"))
    grDevices::dev.off()
  }

  # ---------------------------------------------------------------------------
  # Step 4: Identify top-performing model
  # ---------------------------------------------------------------------------
  top_model <- summary_cindex %>%
    dplyr::slice_max(Median_CINDEX, n = 1, with_ties = FALSE) %>%
    dplyr::pull(model)

  # ---------------------------------------------------------------------------
  # Step 5: Return structured summary
  # ---------------------------------------------------------------------------
  return(list(CINDEX_summary = summary_cindex, All_folds = res_cindex, Top_model = top_model))
}

#' Plot Kaplan-Meier Curves by Predicted Risk Group
#'
#' Stratifies individuals into risk groups based on predicted risk scores from
#' a fitted survival model, plots Kaplan-Meier survival curves per risk group,
#' performs a log-rank test, and displays the concordance index (C-index) with
#' confidence interval. The plot is saved as a PDF in "Results/".
#'
#' @param df_test Data frame with the observed outcome of the test samples, in columns \code{time} and
#'   \code{event} (1 = event, 0 = censored), in the order of the predictions.
#' @param prediction The output of \code{compute_prediction()} with \code{task_type = "survival"} (risk scores
#'   in \code{$preds}, C-index and its confidence interval in \code{$c_index}, \code{$c_index_lower} and
#'   \code{$c_index_upper}).
#' @param n_groups Integer. Number of risk groups for stratification (default = 2, as in \code{compute_prediction()}).
#'   It must be at least 2 and not larger than the number of samples. Groups are labelled
#'   Low/High risk (2 groups), Low/Medium/High risk (3 groups) or Group 1 (lowest risk) to Group n (highest risk).
#' @param file_name Optional character. The Kaplan-Meier plot is saved
#'   to "Results/Survival_KM_<file_name>.pdf" ("Results/Survival_KM.pdf" if \code{NULL}).
#'
#' @details
#' Risk groups are defined by quantiles of the predicted risk scores. Kaplan-Meier
#' curves visualize survival per risk group, and a log-rank test assesses
#' differences. The C-index and its 95% confidence interval are displayed in the
#' plot subtitle.
#'
#' When the predictions take few distinct values (e.g. tree-based models) and some quantiles are equal, samples
#' with the same prediction are kept in the same group. Fewer groups than \code{n_groups} can then be formed
#' (with a message); the function stops if all predictions are equal.
#'
#' \code{df_test} must have one row per prediction, in the same order. Samples without a prediction (\code{NA}) are
#' left out of the plot, with a message.
#'
#' @return Invisibly returns a \code{km_plot} object, a list of two ggplot objects that can be customized:
#'   \code{plot} (the curves) and \code{table} (the number at risk). Printing it draws both together. The plot is
#'   saved as a PDF.
#'
#' @examples
#' \dontrun{
#' # res_survival: output of compute_features.training.ML(task_type = "survival")
#' pred <- compute_prediction(model = res_survival$Model,
#'                            test_data = X_test,
#'                            task_type = "survival",
#'                            time_var = time_test,
#'                            event_var = event_test)
#'
#' plot_survival_performance(df_test = data.frame(time = time_test, event = event_test),
#'                           prediction = pred,
#'                           n_groups = 3,
#'                           file_name = "Example")
#' }
#'
#' @export
plot_survival_performance <- function(df_test,
                                      prediction,
                                      n_groups = 2,
                                      file_name = NULL) {

  # ---------------------------------------------------------------------------
  # Add predictions to test data
  # ---------------------------------------------------------------------------

  if (nrow(df_test) != nrow(prediction$preds)) {
    stop("df_test must have one row per prediction (in the same order): ", nrow(df_test), " rows for ",
         nrow(prediction$preds), " predictions.\n")
  }
  df_test$.pred <- prediction$preds$.pred

  c_index <- prediction$c_index
  c_low   <- prediction$c_index_lower
  c_high  <- prediction$c_index_upper

  # ---------------------------------------------------------------------------
  # Check required columns
  # ---------------------------------------------------------------------------

  required_cols <- c("time", "event", ".pred")

  if (!all(required_cols %in% names(df_test))) {
    stop("df_test must include columns: time, event, and .pred")
  }

  if (n_groups < 2) {
    stop("`n_groups` must be at least 2.\n")
  }

  # Samples without a prediction cannot be assigned to a risk group
  if (anyNA(df_test$.pred)) {
    message(sum(is.na(df_test$.pred)), " sample(s) without a prediction are left out of the Kaplan-Meier plot.")
    df_test <- df_test[!is.na(df_test$.pred), , drop = FALSE]
  }

  if (n_groups > nrow(df_test)) {
    stop("`n_groups` (", n_groups, ") must not be larger than the number of samples with a prediction (",
         nrow(df_test), ").\n")
  }

  # ---------------------------------------------------------------------------
  # Create risk groups
  # ---------------------------------------------------------------------------

  breaks <- stats::quantile(
    df_test$.pred,
    probs = seq(0, 1, length.out = n_groups + 1),
    na.rm = TRUE
  )

  if (anyDuplicated(breaks)) {
    # Few distinct predictions (e.g. tree models): some quantiles are equal. Samples with the same prediction are
    # kept in the same group, which can give fewer groups than requested
    group <- ceiling(n_groups * rank(df_test$.pred, ties.method = "average") / nrow(df_test))
    group <- match(group, sort(unique(group)))
    if (max(group) < 2) {
      stop("Risk groups cannot be formed: the model predicts the same risk for all samples.\n")
    }
    if (max(group) < n_groups) {
      message("Only ", max(group), " risk groups can be formed: the predictions take few distinct values.")
      n_groups <- max(group)
    }
  } else {
    group <- cut(df_test$.pred, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  }

  # ---------------------------------------------------------------------------
  # Risk group labels
  # ---------------------------------------------------------------------------

  labels <- if (n_groups == 2) {
    c("Low risk", "High risk")
  } else if (n_groups == 3) {
    c("Low risk", "Medium risk", "High risk")
  } else {
    paste0("Group ", seq_len(n_groups), c(" (lowest risk)", rep("", n_groups - 2), " (highest risk)"))
  }

  df_test$risk_group <- factor(group, levels = seq_len(n_groups), labels = labels)

  # ---------------------------------------------------------------------------
  # Kaplan-Meier model
  # ---------------------------------------------------------------------------

  fit_km <- survival::survfit(
    survival::Surv(time, event) ~ risk_group,
    data = df_test
  )

  # ---------------------------------------------------------------------------
  # Log-rank test
  # ---------------------------------------------------------------------------

  logrank <- survival::survdiff(
    survival::Surv(time, event) ~ risk_group,
    data = df_test
  )

  p_val <- 1 - stats::pchisq(logrank$chisq, df = length(logrank$n) - 1)

  # ---------------------------------------------------------------------------
  # Subtitle with C-index + CI
  # ---------------------------------------------------------------------------

  subtitle_text <- paste0(
    "C-index: ",
    round(c_index, 3),
    " (95% CI ",
    round(c_low, 3), "-",
    round(c_high, 3), ")",
    " | Log-rank p ",
    if (p_val < 0.001) "< 0.001" else paste0("= ", signif(p_val, 3))
  )

  # ---------------------------------------------------------------------------
  # Plot KM curves
  # ---------------------------------------------------------------------------

  # Drawn with ggplot2 rather than survminer::ggsurvplot(): survminer's dependencies (car, pbkrtest, doBy, Deriv)
  # need R >= 4.5
  palette <- if (n_groups <= 3) c("#1B9E77", "#7570B3", "#D95F02")[1:n_groups] else grDevices::hcl.colors(n_groups, "Dark 3")
  names(palette) <- labels

  # survfit() stores the curves of all groups one after the other; each curve starts at (0, 1)
  strata <- factor(sub("^risk_group=", "", rep(names(fit_km$strata), fit_km$strata)), levels = labels)
  km_data <- rbind(
    data.frame(time = 0, surv = 1, lower = 1, upper = 1, n.censor = 0, risk_group = unique(strata)),
    data.frame(time = fit_km$time, surv = fit_km$surv, lower = fit_km$lower, upper = fit_km$upper,
               n.censor = fit_km$n.censor, risk_group = strata)
  )

  # Confidence band drawn as steps, like the curve: each value holds until the next time of the same group
  band <- do.call(rbind, lapply(split(km_data, km_data$risk_group, drop = TRUE), function(d) {
    next_time <- c(d$time[-1], d$time[nrow(d)])
    data.frame(time = c(rbind(d$time, next_time)), lower = rep(d$lower, each = 2), upper = rep(d$upper, each = 2),
               risk_group = d$risk_group[1])
  }))

  x_breaks <- pretty(c(0, max(df_test$time)))

  km_plot <- ggplot2::ggplot(km_data, ggplot2::aes(x = .data$time, color = .data$risk_group, fill = .data$risk_group)) +
    ggplot2::geom_ribbon(data = band, ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         alpha = 0.2, color = NA, na.rm = TRUE) +
    ggplot2::geom_step(ggplot2::aes(y = .data$surv), linewidth = 0.8) +
    ggplot2::geom_point(data = km_data[km_data$n.censor > 0, ], ggplot2::aes(y = .data$surv), shape = 3, size = 2) +
    ggplot2::scale_color_manual(values = palette) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::scale_x_continuous(breaks = x_breaks, limits = range(x_breaks)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Time", y = "Survival probability", color = "Risk Group", fill = "Risk Group",
                  title = paste0("Test-set Survival Performance", if (!is.null(file_name)) paste0(" - ", file_name)),
                  subtitle = subtitle_text) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "top")

  # Number at risk at the time axis breaks
  at_risk <- summary(fit_km, times = x_breaks, extend = TRUE)
  risk_table <- data.frame(time = at_risk$time, n.risk = at_risk$n.risk,
                           risk_group = factor(sub("^risk_group=", "", as.character(at_risk$strata)), levels = labels))

  table_plot <- ggplot2::ggplot(risk_table, ggplot2::aes(x = .data$time, y = .data$risk_group, label = .data$n.risk,
                                                         color = .data$risk_group)) +
    ggplot2::geom_text(size = 3.5, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = palette) +
    ggplot2::scale_x_continuous(breaks = x_breaks, limits = range(x_breaks)) +
    ggplot2::scale_y_discrete(limits = rev(levels(droplevels(risk_table$risk_group)))) +
    ggplot2::labs(x = "Time", y = NULL, title = "Number at risk") +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), plot.title = ggplot2::element_text(size = 11))

  plot_obj <- structure(list(plot = km_plot, table = table_plot), class = "km_plot")

  grDevices::pdf(paste0("Results/Survival_KM", if (!is.null(file_name)) paste0("_", file_name), ".pdf"), width = 8, height = 6)
  print(plot_obj, newpage = FALSE)   # main plot + risk table together (newpage = FALSE: no blank first page)
  grDevices::dev.off()

  invisible(plot_obj)

}

#' Draw the Kaplan-Meier curves and the number-at-risk table returned by plot_survival_performance()
#'
#' @param x A \code{km_plot} object.
#' @param newpage Logical. Start a new page before drawing (default \code{TRUE}).
#' @param ... Not used.
#' @noRd
#' @export
print.km_plot <- function(x, newpage = TRUE, ...) {
  main <- ggplot2::ggplotGrob(x$plot)
  table <- ggplot2::ggplotGrob(x$table)
  # Same left and right margins, so that the time axes of the curves and of the table line up
  widths <- grid::unit.pmax(main$widths, table$widths)
  main$widths <- widths
  table$widths <- widths

  if (newpage) grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1, heights = grid::unit(c(3, 1), "null"))))
  grid::pushViewport(grid::viewport(layout.pos.row = 1))
  grid::grid.draw(main)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 2))
  grid::grid.draw(table)
  grid::popViewport(2)
  invisible(x)
}

#' Predict and Evaluate Survival Model Performance (Internal)
#'
#' Generates predictions from a fitted survival model and evaluates
#' performance using the Concordance Index (C-index). Handles multiple
#' prediction output types from different survival engines and standardizes
#' predictions into a comparable numeric format.
#'
#' @param model_fit A fitted survival model object (typically from `parsnip` or `workflow`).
#' @param data Data frame with the predictors and, to compute the C-index, the survival outcome columns.
#' @param outcome_col Character string specifying the survival time column of `data`. Default `NULL`.
#' @param event_col Character string specifying the event indicator column of `data`. Default `NULL`. If
#'   `outcome_col` or `event_col` is `NULL`, the C-index is not computed (`NA`): only predictions are returned.
#' @param ci Logical. If `TRUE` (default), the 95% confidence interval of the C-index is computed with
#'   [compute_cindex_ci()] (1000 bootstrap resamples). `FALSE` computes the C-index only, as cross-validation does
#'   ([compute_ml_survival()]), since its confidence interval is not used there.
#'
#' @details
#' The function attempts predictions using multiple types depending on model support:
#' \itemize{
#'   \item `"linear_pred"` - Linear predictor. `parsnip` returns it so that higher = longer survival (for Cox
#'     models, the log hazard with the sign changed); reversed internally.
#'   \item `"time"` - Expected survival time (higher = longer survival, reversed internally).
#'   \item `"survival"` - Survival probability at the median observed time of `data` (higher = better survival,
#'     reversed internally). Only tried when `outcome_col` and `event_col` are given; none of the default models
#'     needs it.
#' }
#' The C-index is computed before the predictions are reversed, since it expects higher = longer survival. The
#' returned predictions are risk scores: higher = higher risk.
#'
#' Standardizes output into a tibble with a single numeric `.pred` column.
#' Computes the C-index if outcome/event columns are provided, with its 95% confidence interval if `ci = TRUE`
#' (`compute_cindex_ci()`: percentile interval over 1000 bootstrap resamples of the samples, stratified by event,
#' seed 123, without
#' changing the random number state of the session).
#'
#' @return A list containing:
#' \describe{
#'   \item{`preds`}{Tibble with the risk scores in `.pred` (higher = higher risk), one row per sample of `data`.}
#'   \item{`c_index`}{The C-index (`NA` without outcome columns, `NaN` if `data` has no event).}
#'   \item{`c_index_lower`}{Lower bound of the 95% CI of the C-index (`NA` without outcome columns or with
#'     `ci = FALSE`).}
#'   \item{`c_index_upper`}{Upper bound of the 95% CI of the C-index (same).}
#' }
#'
#' @keywords internal
predict_and_evaluate_survival <- function(model_fit,
                                          data,
                                          outcome_col = NULL,
                                          event_col = NULL,
                                          ci = TRUE) {
  ensure_censored()

  # ---------------------------------------------------------------------------
  # Generate predictions on test data
  # ---------------------------------------------------------------------------
  # The code tries different prediction "types" depending on what the fitted model supports.
  #
  # 1. "linear_pred"  -> Risk score or log hazard (e.g., Cox model)
  #      - parsnip returns it with the sign changed for Cox models: higher values = longer survival
  #      - Direction: higher = better outcome (will be reversed later)
  #
  # 2. "time"         -> Expected survival time (e.g., parametric AFT models)
  #      - Higher values = longer expected lifetime
  #      - Direction: higher = better outcome (will be reversed later)
  #
  # 3. "survival"     -> Survival probability at a given evaluation time
  #      - Higher values = more likely to survive (less risk)
  #      - Direction: higher = better outcome (will be reversed later)
  #
  # The try-catch structure ensures the code works for any survival model:
  # - Try risk-based prediction first
  # - If not supported, try time-based prediction
  # - If that fails, fall back to survival probability at a fixed eval_time
  # ---------------------------------------------------------------------------
  pred_type = NULL

  preds <- tryCatch({
    pred_type = "linear_pred"
    stats::predict(model_fit, new_data = data, type = "linear_pred")
  }, error = function(e1) {
    tryCatch({
      pred_type = "time"
      stats::predict(model_fit, new_data = data, type = "time")
    }, error = function(e2) {
      # Only try "survival" prediction if outcome/event columns exist
      if (!is.null(outcome_col) && !is.null(event_col)) {
        eval_time <- stats::median(data[[outcome_col]], na.rm = TRUE)
        pred_type <- "survival"
        stats::predict(model_fit, new_data = data, type = "survival", eval_time = eval_time)
      } else {
        stop("This model predicts neither a linear predictor nor a survival time, and survival probabilities need ",
             "the observed times (outcome_col and event_col) to choose the evaluation time.")
      }
    })
  })

  # ---------------------------------------------------------------------------
  # Standardize prediction output into a numeric tibble
  # ---------------------------------------------------------------------------
  # Prediction outputs vary by engine:
  #   - Some return numeric vectors (risk scores)
  #   - Others return matrices (e.g., survival curves across time)
  #   - Some may return lists of probabilities
  #
  # This section standardizes all prediction outputs into a tibble with a
  # single numeric column `.pred`, computing the median when multiple
  # predictions per sample exist.
  #
  if ("matrix" %in% class(preds[[1]])) {
    preds <- tibble::tibble(.pred = apply(as.data.frame(preds[[1]]), 1, median, na.rm = TRUE))
  } else if (is.list(preds[[1]])) {
    # type = "survival": one small tibble per sample (.eval_time, .pred_survival) in a list column
    preds <- tibble::tibble(.pred = vapply(preds[[1]], function(x) x$.pred_survival[1], numeric(1)))
  } else if (!is.numeric(preds[[1]])) {
    preds <- tibble::tibble(.pred = apply(as.matrix(preds), 1, median, na.rm = TRUE))
  } else {
    pred_col <- names(preds)[1]
    preds <- preds %>% dplyr::rename(.pred = dplyr::all_of(pred_col))
  }

  # ---------------------------------------------------------------------------
  # Evaluate model performance using the Concordance Index (C-index) only if outcome/event are available
  # ---------------------------------------------------------------------------
  # The C-index measures how well the model ranks survival times relative to
  # true outcomes (i.e., discrimination ability). It ranges from 0.5 (random)
  # to 1 (perfect discrimination).
  #
  # yardstick::concordance_survival_vec() computes it (in compute_cindex_ci() when a confidence interval is
  # requested). It is NaN when data has no event (no comparable pair).
  #

  if (!is.null(outcome_col) && !is.null(event_col) && !ci) {

    # C-index only (cross-validation): no bootstrap
    metric_val <- yardstick::concordance_survival_vec(
      truth = survival::Surv(data[[outcome_col]], data[[event_col]]),
      estimate = preds$.pred
    )
    ci_lower <- NA_real_
    ci_upper <- NA_real_

  } else if (!is.null(outcome_col) && !is.null(event_col)) {

    df_eval <- data
    df_eval$.pred <- preds$.pred

    cindex_res <- compute_cindex_ci(
      data = df_eval,
      time_col = outcome_col,
      event_col = event_col,
      pred_col = ".pred"
    )

    metric_val <- cindex_res$c_index
    ci_lower <- cindex_res$CI_lower
    ci_upper <- cindex_res$CI_upper

  } else {

    metric_val <- NA_real_
    ci_lower <- NA_real_
    ci_upper <- NA_real_

  }

  # ---------------------------------------------------------------------------
  # Ensure direction consistency (higher = higher risk)
  # ---------------------------------------------------------------------------

  # Reverse predictions: every type is returned as "more = better survival" (parsnip also returns linear_pred
  # that way). Done after the C-index, which is computed with "more = better survival"
  preds$.pred <- -preds$.pred

  # ---------------------------------------------------------------------------
  # Return the model name and computed C-index
  # ---------------------------------------------------------------------------
  # The function returns a tibble containing the model name and the computed
  # C-index, making it easy to aggregate and compare across models and folds.
  #
  return(list(preds = preds, c_index = metric_val,
              c_index_lower = ci_lower, c_index_upper = ci_upper))

}

#' Evaluate an ROC Curve on a Fixed False-Positive-Rate Grid (Internal)
#'
#' Returns, for each grid value, the sensitivity of the ROC curve at that false positive rate, with straight
#' lines between consecutive points: the curve as \code{get_curves()} draws it (\code{geom_line()}) and as
#' \code{calculate_auroc()} integrates it (trapezoids). At a vertical step (several points with the same false
#' positive rate), the highest sensitivity is used. Tied probabilities of both classes give diagonal segments,
#' which a step function would place below the drawn curve.
#'
#' @param fpr Numeric vector of false positive rates, non-decreasing (as produced
#'   by \code{get_sensitivity_specificity()}).
#' @param sensitivity Numeric vector of sensitivities, same length as \code{fpr}.
#' @param grid Numeric vector of false positive rates in \[0, 1\].
#'
#' @return Numeric vector of sensitivities, one per grid value (\code{NA} if the
#'   curve is undefined, e.g. a resample without positives).
#' @keywords internal
roc_at_grid <- function(fpr, sensitivity, grid) {
  if (all(is.na(fpr)) || all(is.na(sensitivity))) return(rep(NA_real_, length(grid)))
  fpr <- c(0, fpr)
  sensitivity <- c(0, cummax(sensitivity))
  k <- findInterval(grid, fpr)     # last point at or before the grid value (top of a vertical step)
  nxt <- pmin(k + 1, length(fpr))  # next point of the curve
  w <- ifelse(fpr[nxt] > fpr[k], (grid - fpr[k]) / (fpr[nxt] - fpr[k]), 0)
  sensitivity[k] + w * (sensitivity[nxt] - sensitivity[k])  # straight line between the two points
}

#' Evaluate a Precision-Recall Curve on a Fixed Recall Grid (Internal)
#'
#' Returns, for each grid value, the precision of the precision-recall curve at that recall, with straight lines
#' between consecutive points: the curve as \code{get_curves()} draws it (\code{geom_line()}) and as
#' \code{calculate_auprc()} integrates it, starting at recall 0 with the precision of the first point. At a
#' grid value equal to the recall of a point, it is the precision at the first threshold reaching that recall
#' (so the final drop to the prevalence at recall 1 is not in the band).
#'
#' @param recall Numeric vector of recall values, non-decreasing (as produced by
#'   \code{get_sensitivity_specificity()}).
#' @param precision Numeric vector of precision values, same length as \code{recall}.
#' @param grid Numeric vector of recall values in \[0, 1\].
#'
#' @return Numeric vector of precisions, one per grid value (\code{NA} if the
#'   curve is undefined, e.g. a resample without positives).
#' @keywords internal
prc_at_grid <- function(recall, precision, grid) {
  if (all(is.na(recall))) return(rep(NA_real_, length(grid)))
  recall <- c(0, recall)                     # the curve starts at recall 0, as in calculate_auprc()
  precision <- c(precision[1], precision)
  nxt <- findInterval(grid, recall, left.open = TRUE) + 1  # first point reaching the grid value
  nxt[nxt > length(recall)] <- NA
  k <- pmax(nxt - 1, 1)                      # previous point
  w <- ifelse(recall[nxt] > recall[k], (grid - recall[k]) / (recall[nxt] - recall[k]), 1)
  precision[k] + w * (precision[nxt] - precision[k])  # straight line between the two points
}

#' Bootstrap-based AUROC and AUPRC Estimation (Internal)
#'
#' Computes the bootstrap distribution of AUROC (Area Under the ROC Curve)
#' and AUPRC (Area Under the Precision-Recall Curve) for a set of predictions.
#' This function resamples the data with replacement and computes the metrics
#' for each bootstrap iteration, returning the mean, 95% confidence interval,
#' and all bootstrap values. The bootstrap is stratified: the positive and negative samples are resampled
#' separately, keeping their numbers, so every resample contains both classes (as pROC does for AUC intervals).
#' The intervals and bands are the 2.5% and 97.5% percentiles of the resamples.
#'
#' @param predict Data frame of predicted class probabilities, with a column `yes` (probability of the
#'   positive class), one row per sample.
#' @param target Vector of observed outcomes (`"yes"` / `"no"`), in the order of the rows of `predict`.
#' @param method Character string specifying the ML model or method name.
#' @param B Integer. Number of bootstrap iterations (default = 1000).
#' @param seed Integer. Random seed of the bootstrap resamples (default = 123). It is only used inside the function:
#'   the random number state of the session is restored afterwards.
#'
#' @param n_grid Integer. Number of evenly spaced points in \[0, 1\] at which the
#'   pointwise curve bands are evaluated (default = 101).
#'
#' @return A list with four elements:
#' \describe{
#'   \item{AUROC}{List with `mean`, `lower`, `upper` 95% CI, and all `values` from bootstrap.}
#'   \item{AUPRC}{List with `mean`, `lower`, `upper` 95% CI, and all `values` from bootstrap.}
#'   \item{ROC_band}{Data frame with columns `fpr`, `lower`, `upper`: pointwise 95% bootstrap
#'     band for sensitivity at each false positive rate.}
#'   \item{PRC_band}{Data frame with columns `recall`, `lower`, `upper`: pointwise 95% bootstrap
#'     band for precision at each recall level.}
#' }
#' @importFrom stats quantile
#' @keywords internal
bootstrap_auc <- function(predict, target, method, B = 1000, seed = 123, n_grid = 101){

  # Seed only for the bootstrap: the random number state of the session is saved here and restored when the
  # function ends (set.seed() alone would reset it). withr::local_seed() is not used: in withr 3.0.2 it does not
  # restore the state
  withr::local_preserve_seed()
  set.seed(seed)
  grid <- seq(0, 1, length.out = n_grid)

  # Stratified bootstrap: positives and negatives are resampled separately, keeping their numbers, so every
  # resample has both classes (AUROC and AUPRC need both; a resample of one class gave NaN and stopped quantile())
  pos <- which(target == "yes")
  neg <- which(target != "yes")

  auroc_vals <- numeric(B)
  auprc_vals <- numeric(B)
  roc_mat <- matrix(NA_real_, nrow = B, ncol = n_grid)
  prc_mat <- matrix(NA_real_, nrow = B, ncol = n_grid)

  for(b in seq_len(B)){

    idx <- c(pos[sample.int(length(pos), replace = TRUE)], neg[sample.int(length(neg), replace = TRUE)])

    predict_b <- predict[idx, , drop = FALSE]
    target_b  <- target[idx]

    sens_spec_b <- get_sensitivity_specificity(
      predictions = predict_b,
      observed = target_b,
      ml.model = method
    )

    auroc_vals[b] <- calculate_auroc(
      sens_spec_b$fpr,
      sens_spec_b$Sensitivity
    )

    auprc_vals[b] <- calculate_auprc(
      sens_spec_b$Recall,
      sens_spec_b$Precision
    )

    roc_mat[b, ] <- roc_at_grid(sens_spec_b$fpr, sens_spec_b$Sensitivity, grid)
    prc_mat[b, ] <- prc_at_grid(sens_spec_b$Recall, sens_spec_b$Precision, grid)
  }

  band <- function(mat) {
    list(lower = apply(mat, 2, stats::quantile, probs = 0.025, na.rm = TRUE, names = FALSE),
         upper = apply(mat, 2, stats::quantile, probs = 0.975, na.rm = TRUE, names = FALSE))
  }
  roc_band <- band(roc_mat)
  prc_band <- band(prc_mat)

  list(
    ROC_band = data.frame(fpr = grid, lower = roc_band$lower, upper = roc_band$upper),
    PRC_band = data.frame(recall = grid, lower = prc_band$lower, upper = prc_band$upper),
    AUROC = list(
      mean  = mean(auroc_vals),
      lower = stats::quantile(auroc_vals, 0.025),
      upper = stats::quantile(auroc_vals, 0.975),
      values = auroc_vals
    ),
    AUPRC = list(
      mean  = mean(auprc_vals),
      lower = stats::quantile(auprc_vals, 0.025),
      upper = stats::quantile(auprc_vals, 0.975),
      values = auprc_vals
    )
  )
}

#' Compute Concordance Index with Bootstrap Confidence Interval (Internal)
#'
#' Computes the C-index (concordance index) for survival predictions and
#' estimates a 95% confidence interval via bootstrap resampling (percentile interval of the C-index over
#' \code{n_boot} resamples of the rows). The bootstrap is stratified by event: samples with an event and censored
#' samples are resampled separately, keeping their numbers, so every resample contains events. The predictions must be in the direction "higher = longer survival".
#'
#' @param data Data frame containing survival outcomes and predictions.
#' @param time_col Character. Name of the survival time column (default = `"time"`).
#' @param event_col Character. Name of the event indicator column (default = `"event"`).
#' @param pred_col Character. Name of the prediction column (default = `".pred"`).
#' @param n_boot Integer. Number of bootstrap iterations for CI estimation (default = 1000).
#' @param seed Integer. Random seed of the bootstrap resamples (default = 123). It is only used inside the function:
#'   the random number state of the session is restored afterwards.
#'
#' @return A tibble with:
#' \describe{
#'   \item{c_index}{Observed C-index on the input data.}
#'   \item{CI_lower}{Lower bound of 95% bootstrap confidence interval.}
#'   \item{CI_upper}{Upper bound of 95% bootstrap confidence interval.}
#' }
#'
#' @keywords internal
compute_cindex_ci <- function(data, time_col = "time", event_col = "event",
                              pred_col = ".pred", n_boot = 1000, seed = 123){

  # Seed only for the bootstrap: the random number state of the session is saved here and restored when the
  # function ends (set.seed() alone would reset it). withr::local_seed() is not used: in withr 3.0.2 it does not
  # restore the state
  withr::local_preserve_seed()
  set.seed(seed)

  # Stratified bootstrap: samples with an event and censored samples are resampled separately, keeping their
  # numbers, so every resample has events (without events the C-index is NaN, and those resamples were dropped)
  ev <- which(data[[event_col]] == 1)
  cens <- which(data[[event_col]] != 1)

  # Observed C-index
  c_index_obs <- yardstick::concordance_survival_vec(
    truth = survival::Surv(data[[time_col]], data[[event_col]]),
    estimate = data[[pred_col]]
  )

  # Bootstrap distribution
  cindex_boot <- replicate(n_boot, {

    idx <- c(ev[sample.int(length(ev), replace = TRUE)], cens[sample.int(length(cens), replace = TRUE)])

    boot_data <- data[idx, ]

    yardstick::concordance_survival_vec(
      truth = survival::Surv(boot_data[[time_col]], boot_data[[event_col]]),
      estimate = boot_data[[pred_col]]
    )

  })

  # Confidence interval
  ci <- stats::quantile(cindex_boot, probs = c(0.025, 0.975), na.rm = TRUE)

  tibble::tibble(
    c_index = c_index_obs,
    CI_lower = ci[1],
    CI_upper = ci[2]
  )
}

