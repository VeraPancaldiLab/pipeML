# Model registry (choice of models and grids), stacked ensemble and renamed functions (added 2026-12-07)

test_that("select_ml_models() returns the built-in models in their order and validates the user's choices", {
  all <- pipeML:::select_ml_models()
  expect_equal(names(all)[1:11], c("BAG", "RF", "C50", "GLMNET", "KNN", "CART", "LASSO", "RIDGE",
                                   "SVM_radial", "SVM_linear", "XGboost"))
  expect_true(all(c("RANGER", "PAM", "SPLSDA", "SDA", "NAIVE_BAYES") %in% names(pipeML:::ml_model_registry())))

  expect_equal(names(pipeML:::select_ml_models(c("RF", "KNN"))), c("RF", "KNN"))
  expect_error(pipeML:::select_ml_models("FOO"), "Unknown model")
  expect_error(pipeML:::select_ml_models("RF", custom_models = list(KNN = "knn")), "already used")
  expect_error(pipeML:::select_ml_models("RF", custom_models = list("knn")), "named list")
  expect_error(pipeML:::select_ml_models("RF", tune_grids = list(KNN = data.frame(k = 3))), "not trained")
  expect_error(pipeML:::select_ml_models("RF", custom_models = list(X = "not_a_caret_model")), "no model called")

  # a chosen model whose package is missing stops (here a caret custom model needing a package that does not exist)
  fake <- caret::getModelInfo("glmnet", regex = FALSE)[[1]]
  fake$library <- "pipeMLnotapackage"
  expect_error(pipeML:::select_ml_models("RF", custom_models = list(FAKE = list(method = fake))), "not installed")

  sel <- pipeML:::select_ml_models("KNN", custom_models = list(GLM2 = "glmnet"), tune_grids = list(KNN = data.frame(k = c(3, 15))))
  expect_equal(sel$KNN$grid, data.frame(k = c(3, 15)))
  expect_null(sel$GLM2$grid)
})

test_that("grids: GLMNET mixes ridge and lasso, new models are sized from the data, custom models use caret's grid", {
  d <- sim_classification()
  train_data <- cbind(d$X, target = factor(ifelse(d$y == "R", "yes", "no"), levels = c("no", "yes")))

  g <- pipeML:::get_tune_grid("glmnet", train_data)
  expect_false(any(g$alpha %in% c(0, 1)))
  expect_equal(nrow(g), 60)

  expect_true(all(pipeML:::get_tune_grid("ranger", train_data)$mtry <= 3))
  expect_true(all(pipeML:::get_tune_grid("spls", train_data[, c("g1", "target")])$K == 1))
  expect_equal(nrow(pipeML:::get_tune_grid("naive_bayes", train_data)), 2)
  expect_equal(nrow(pipeML:::get_tune_grid("sda", train_data)), 6)
  skip_if_not_installed("pamr")
  th <- pipeML:::get_tune_grid("pam", train_data)$threshold
  expect_true(length(th) > 1 && all(th > 0))
  expect_identical(pipeML:::get_tune_grid("pam", train_data), pipeML:::get_tune_grid("pam", train_data))

  # custom model without a grid: caret's default grid, computed once on the data
  spec <- pipeML:::select_ml_models("KNN", custom_models = list(GLM2 = "glmnet"))$GLM2
  expect_setequal(names(pipeML:::model_grid(spec, train_data)), c("alpha", "lambda"))
})

test_that("standard path: chosen models, custom model, user grid and stacked ensemble", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification()
  train <- 1:60; test <- 61:80

  res <- suppressWarnings(train_models(features_train = d$X[train, ], target_var = d$y[train],
                       task_type = "classification", positive_class = "R", k_folds = 3, n_rep = 2,
                       methods = c("KNN", "LASSO"), custom_models = list(CART2 = "rpart"),
                       tune_grids = list(KNN = data.frame(k = c(5, 15))), stacking = TRUE))
  expect_setequal(names(res$ML_Models), c("KNN", "LASSO", "CART2", "STACK"))
  expect_setequal(unique(res$ML_Models$KNN$results$k), c(5, 15))
  expect_setequal(res$CV_metrics$model, names(res$ML_Models))

  # the out-of-fold predictions used by the ensemble (rows of $pred with the selected hyperparameters) reproduce
  # the AUROC of each resample of the base model
  m <- res$ML_Models$LASSO
  p <- dplyr::semi_join(as.data.frame(m$pred), as.data.frame(m$bestTune), by = names(m$bestTune))
  p$obs <- m$trainingData$.outcome[p$rowIndex]
  auc <- vapply(split(p, p$Resample), function(g) pipeML:::calculate_auc_roc_resample(g$obs, g$yes), numeric(1))
  expect_equal(unname(auc), m$resample$AUROC)

  stack <- res$ML_Models$STACK
  expect_s3_class(stack, "train")
  expect_equal(stack$method, "stack")
  expect_equal(nrow(stack$resample), 6)
  expect_true(all(stack$resample$AUROC >= 0 & stack$resample$AUROC <= 1))
  expect_true(all(stack$Stack_weights >= 0))
  expect_setequal(names(stack$Stack_weights), c("KNN", "LASSO", "CART2"))

  # the ensemble predicts new samples and can be explained like any other model
  pred <- compute_prediction(select_model(res, "STACK"), d$X[test, ], target_var = d$y[test])
  expect_true(pipeML:::metric_ci(pred, "AUROC")$estimate >= 0 && pipeML:::metric_ci(pred, "AUROC")$estimate <= 1)
  shap <- compute_shap_values(stack)
  expect_equal(unname(attr(shap, "baseline") + rowSums(shap)),
               unname(predict(stack, stack$trainingData[, colnames(shap)], type = "prob")[, "yes"]), tolerance = 1e-6)
})

test_that("custom folds: 3 models or fewer with tunable arguments, stacking with fixed arguments", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification()

  fold_fun <- function(data, folds, bestune = NULL, scale = 1) {
    build <- function(x, s) data.frame(f_sum = (x$g1 + x$g2) * s, f_g3 = x$g3)
    tunable <- length(scale) > 1 || !is.null(bestune$scale)
    if (!is.null(bestune)) {
      s <- if (!is.null(bestune$scale)) bestune$scale[1] else scale
      return(list(cbind(build(data, s), target = data$target), list(scale_used = s),
                  if (tunable) data.frame(scale = s) else bestune))
    }
    for (nm in names(folds)) {
      tr <- folds[[nm]]; te <- setdiff(seq_len(nrow(data)), tr)
      one <- function(s) {
        out <- list(train_data = cbind(build(data[tr, ], s), target = data$target[tr]),
                    test_data = build(data[te, ], s), rowIndex = te, fold_name = nm, obs_test = data$target[te])
        if (tunable) out$params <- data.frame(scale = s)
        out
      }
      saveRDS(if (tunable) lapply(scale, one) else one(scale), file.path("Results", paste0("fold_", nm, ".rds")))
    }
  }

  # tunable arguments with 2 models (before 2026-12-07, aggregate_results() took the wrong branch with <= 3 models);
  # stacking is skipped with a warning (the models may use different features)
  expect_warning(res <- train_models(features_train = d$X, target_var = d$y, task_type = "classification",
                     positive_class = "R", k_folds = 2, n_rep = 1, methods = c("KNN", "LASSO"),
                     custom_features = list(build = fold_fun, tunable = list(scale = c(1, 2))), stacking = TRUE),
                 "Stacking skipped")
  expect_setequal(names(res$ML_Models), c("KNN", "LASSO"))
  expect_true("scale" %in% names(res$Custom_output$Parameters))

  # fixed arguments: the ensemble is built on the custom features
  res <- suppressWarnings(train_models(features_train = d$X, target_var = d$y, task_type = "classification",
                       positive_class = "R", k_folds = 2, n_rep = 2, methods = c("KNN", "LASSO"),
                       custom_features = list(build = fold_fun, fixed = list(scale = 2)), stacking = TRUE))
  expect_true("STACK" %in% names(res$ML_Models))
  expect_setequal(setdiff(colnames(res$ML_Models$STACK$trainingData), ".outcome"), c("f_sum", "f_g3"))
})

test_that("custom folds: mtry chosen on more fold features than the final features is capped for the final fit", {
  skip_on_cran()
  skip_if_not_installed("ranger")
  skip_if_not_installed("randomForest")
  local_temp_wd()
  d <- sim_classification()

  # 3 features in every fold, 2 when built on all training samples (e.g. a selection that keeps fewer genes)
  fold_fun <- function(data, folds, bestune = NULL) {
    if (!is.null(bestune)) return(list(data[c("g1", "g2", "target")], NULL, bestune))
    for (nm in names(folds)) {
      tr <- folds[[nm]]; te <- setdiff(seq_len(nrow(data)), tr)
      saveRDS(list(train_data = data[tr, c("g1", "g2", "g3", "target")], test_data = data[te, c("g1", "g2", "g3")],
                   rowIndex = te, fold_name = nm, obs_test = data$target[te]),
              file.path("Results", paste0("fold_", nm, ".rds")))
    }
  }
  set.seed(1)
  res <- train_models(features_train = d$X, target_var = d$y, task_type = "classification", positive_class = "R",
                      k_folds = 2, n_rep = 1, methods = c("RANGER", "RF"), custom_features = fold_fun,
                      tune_grids = list(RANGER = data.frame(mtry = 3, splitrule = "gini", min.node.size = 1),
                                        RF = data.frame(mtry = 3)))
  expect_setequal(names(res$ML_Models), c("RANGER", "RF"))
  expect_equal(res$ML_Models$RANGER$finalModel$mtry, 2) # capped for the final fit
  expect_equal(res$ML_Models$RANGER$bestTune$mtry, 3)   # the value selected in cross-validation
})

test_that("the old functions and arguments still work, with a deprecation warning", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification()

  set.seed(1); expect_warning(old <- compute_features.training.ML(features_train = d$X[1:60, ], target_var = d$y[1:60],
                                                     task_type = "classification", trait.positive = "R",
                                                     k_folds = 2, n_rep = 1, methods = c("KNN", "LASSO"),
                                                     return = FALSE, search = "grid"),
                 "deprecated")
  set.seed(1); new <- train_models(features_train = d$X[1:60, ], target_var = d$y[1:60], task_type = "classification",
      positive_class = "R", k_folds = 2, n_rep = 1, methods = c("KNN", "LASSO"))
  expect_equal(old$CV_metrics, new$CV_metrics)

  # an old seed gives the result of set.seed() before the new function
  expect_warning(old_seed <- compute_features.training.ML(features_train = d$X[1:60, ], target_var = d$y[1:60],
                                                          task_type = "classification", positive_class = "R",
                                                          k_folds = 2, n_rep = 1, methods = c("KNN", "LASSO"),
                                                          seed = 1), "seed")
  expect_equal(old_seed$CV_metrics, new$CV_metrics)

  # train_and_predict(): train_models() then compute_prediction()
  coldata <- data.frame(resp = d$y, row.names = rownames(d$X))
  set.seed(1); expect_warning(tp <- train_and_predict(d$X[1:60, ], d$X[61:80, ], coldata, task_type = "classification",
                                                      trait = "resp", positive_class = "R", k_folds = 2, n_rep = 1,
                                                      methods = c("KNN", "LASSO")), "deprecated")
  expect_equal(tp$AUC$AUROC$estimate, # the old output of train_and_predict()
               pipeML:::metric_ci(compute_prediction(new, d$X[61:80, ], target_var = d$y[61:80]), "AUROC")$estimate)

  expect_error(train_models(features_train = d$X, task_type = "survival", time_var = rexp(80), event_var = rep(1, 80),
            methods = "RF"), "Unknown survival model")
})

test_that("random search: caret's random grid, drawn once with the seed; lasso keeps alpha = 1", {
  d <- sim_classification()
  train_data <- cbind(d$X, target = factor(ifelse(d$y == "R", "yes", "no"), levels = c("no", "yes")))
  reg <- pipeML:::ml_model_registry()

  set.seed(1); g1 <- pipeML:::model_grid(reg$GLMNET, train_data, search = "random", tune_length = 7)
  set.seed(1); g2 <- pipeML:::model_grid(reg$GLMNET, train_data, search = "random", tune_length = 7)
  expect_identical(g1, g2)
  expect_lte(nrow(g1), 7)
  expect_setequal(names(g1), c("alpha", "lambda"))
  expect_true(all(pipeML:::model_grid(reg$LASSO, train_data, search = "random", tune_length = 5)$alpha == 1))
  expect_true(all(pipeML:::model_grid(reg$RIDGE, train_data, search = "random", tune_length = 5)$alpha == 0))
  expect_equal(pipeML:::model_grid(reg$BAG, train_data, search = "random"), data.frame(parameter = "none"))
  # a user grid is used as it is
  expect_equal(pipeML:::model_grid(list(method = "knn", grid = data.frame(k = 3)), train_data, search = "random"),
               data.frame(k = 3))

  expect_equal(pipeML:::check_search(NULL), list(search = "grid", tune_length = 10))
  expect_equal(pipeML:::check_search(25), list(search = "random", tune_length = 25))
  expect_error(pipeML:::check_search(0), "random_search")
  expect_error(pipeML:::check_search("random"), "random_search")
})

test_that("random search end to end: same grid in all resamples and reproducible with the seed", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification()
  run <- function() suppressWarnings(train_models(features_train = d$X, target_var = d$y,
                                                  task_type = "classification", positive_class = "R", k_folds = 2,
                                                  n_rep = 1, methods = c("KNN", "GLMNET"),
                                                  random_search = 4))
  set.seed(1); a <- run(); set.seed(1); b <- run()
  expect_equal(a$ML_Models$GLMNET$results, b$ML_Models$GLMNET$results)
  expect_equal(a$CV_metrics, b$CV_metrics)
  res <- a$ML_Models$GLMNET$results
  expect_lte(nrow(dplyr::distinct(res, alpha, lambda)), 4)
  expect_false(all(res$alpha %in% c(0.25, 0.5, 0.75))) # not the fixed grid
})

test_that("custom folds: the final features are built once per combination of feature parameters", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification()

  # counts the final-mode calls; a random feature shows whether the models share the same build
  final_calls <- 0
  fold_fun <- function(data, folds, bestune = NULL, scale = 1) {
    build <- function(x, s) data.frame(f_sum = (x$g1 + x$g2) * s, f_noise = stats::rnorm(nrow(x)))
    tunable <- length(scale) > 1 || !is.null(bestune$scale)
    if (!is.null(bestune)) {
      final_calls <<- final_calls + 1
      s <- if (!is.null(bestune$scale)) bestune$scale[1] else scale
      return(list(cbind(build(data, s), target = data$target), list(scale_used = s),
                  if (tunable) data.frame(scale = s) else bestune))
    }
    for (nm in names(folds)) {
      tr <- folds[[nm]]; te <- setdiff(seq_len(nrow(data)), tr)
      one <- function(s) {
        out <- list(train_data = cbind(build(data[tr, ], s), target = data$target[tr]),
                    test_data = build(data[te, ], s), rowIndex = te, fold_name = nm, obs_test = data$target[te])
        if (tunable) out$params <- data.frame(scale = s)
        out
      }
      saveRDS(if (tunable) lapply(scale, one) else one(scale), file.path("Results", paste0("fold_", nm, ".rds")))
    }
  }
  run <- function(...) suppressWarnings(train_models(features_train = d$X, target_var = d$y,
                                                     task_type = "classification", positive_class = "R", k_folds = 2,
                                                     n_rep = 1, methods = c("KNN", "LASSO", "CART"),
                                                     custom_features = list(build = fold_fun, ...)))

  # fixed arguments: one build, the same features for every model, the same result on a rerun
  set.seed(1); res <- run(fixed = list(scale = 2))
  expect_equal(final_calls, 1)
  x <- lapply(res$ML_Models, function(m) m$trainingData$f_noise)
  expect_true(all(vapply(x, identical, logical(1), x[[1]])))
  set.seed(1); expect_equal(run(fixed = list(scale = 2))$CV_metrics, res$CV_metrics)

  # tunable arguments: one build per combination selected by the models
  final_calls <- 0
  res <- run(tunable = list(scale = c(1, 2)))
  # scale selected by each model, read from its features (f_sum = (g1 + g2) * scale)
  scales <- vapply(res$ML_Models, function(m) round(m$trainingData$f_sum[1] / (d$X$g1[1] + d$X$g2[1])), numeric(1))
  expect_equal(final_calls, length(unique(scales)))
})

test_that("calculate_scores(): Brier, log-loss and metrics at the 0.5 threshold", {
  obs <- c("yes", "yes", "no", "no")
  s <- pipeML:::calculate_scores(obs, c(0.9, 0.6, 0.4, 0.1))
  expect_equal(s$Brier, mean(c(0.1, 0.4, 0.4, 0.1)^2))
  expect_equal(s$LogLoss, -mean(log(c(0.9, 0.6, 0.6, 0.9))))
  expect_equal(c(s$BalancedAccuracy, s$F1, s$MCC), c(1, 1, 1))
  s <- pipeML:::calculate_scores(obs, c(0.9, 0.4, 0.6, 0.1)) # one false negative, one false positive
  expect_equal(c(s$BalancedAccuracy, s$F1, s$MCC), c(0.5, 0.5, 0))
  expect_true(is.finite(pipeML:::calculate_scores(obs, c(1, 0, 1, 0))$LogLoss)) # probabilities of 0 and 1
})

test_that("all metrics are computed in every resample, any of them selects the model, compute_leaderboard() compares", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification()

  res <- suppressWarnings(train_models(features_train = d$X[1:60, ], target_var = d$y[1:60],
                                       task_type = "classification", positive_class = "R", k_folds = 3, n_rep = 2,
                                       methods = c("KNN", "LASSO", "CART"), metric = "Brier"))
  metrics <- c("AUROC", "AUPRC", "Brier", "LogLoss")
  expect_true(all(metrics %in% names(res$Model$resample)))
  expect_true(all(paste0("Mean_", metrics) %in% names(res$Model$results)))
  # no metric at a decision threshold in cross-validation (only on the test set, at the model's threshold)
  expect_false(any(c("BalancedAccuracy", "F1", "MCC") %in% c(names(res$Model$resample), names(res$CV_metrics))))
  expect_setequal(res$CV_metrics$model, names(res$ML_Models))
  # the lowest Brier score is selected, and the hyperparameters minimize it
  expect_equal(res$CV_metrics$model[1], names(res$ML_Models)[vapply(res$ML_Models, identical, logical(1), res$Model)])
  expect_true(all(diff(res$CV_metrics$Mean_Brier) >= 0))
  lasso <- res$ML_Models$LASSO
  expect_equal(min(lasso$results$Mean_Brier), lasso$results$Mean_Brier[lasso$results$lambda == lasso$bestTune$lambda])
  # the Brier score of a resample is the one of its out-of-fold predictions
  p <- dplyr::semi_join(as.data.frame(lasso$pred), as.data.frame(lasso$bestTune), by = names(lasso$bestTune))
  p$obs <- lasso$trainingData$.outcome[p$rowIndex]
  brier <- vapply(split(p, p$Resample), function(g) mean((g$yes - (g$obs == "yes"))^2), numeric(1))
  expect_equal(unname(brier), lasso$resample$Brier)
  expect_error(train_models(features_train = d$X, target_var = d$y, task_type = "classification",
                            positive_class = "R", metric = "Kappa", methods = "KNN"), "not supported")
  expect_error(train_models(features_train = d$X, target_var = d$y, task_type = "classification",
                            positive_class = "R", metric = "F1", methods = "KNN"), "not supported")

  pred <- compute_prediction(res, d$X[61:80, ], target_var = d$y[61:80])
  expect_named(pred, c("Performance", "Predictions", "Threshold_metrics", "Confusion"))
  scores <- pipeML:::calculate_scores(ifelse(d$y[61:80] == "R", "yes", "no"), pred$Predictions$yes)
  expect_equal(pred$Performance$Metric, c("AUROC", "AUPRC", "Brier", "LogLoss"))
  expect_equal(pred$Performance$Estimate[3:4], c(scores$Brier, scores$LogLoss))
  expect_true(all(pred$Performance$Lower <= pred$Performance$Estimate & pred$Performance$Estimate <= pred$Performance$Upper))
  estimate <- function(m) pred$Threshold_metrics$Estimate[pred$Threshold_metrics$Metric == m]
  expect_equal(c(estimate("F1"), estimate("MCC"), estimate("BalancedAccuracy")),
               c(scores$F1, scores$MCC, scores$BalancedAccuracy))
  expect_equal(as.character(pred$Predictions$observed), ifelse(d$y[61:80] == "R", "yes", "no"))

  # leaderboard: the selected model first, differences with it, chance level from the out-of-fold predictions
  lb <- compute_leaderboard(res, metric = "Brier")
  expect_equal(lb$Model[1], res$CV_metrics$model[1])
  expect_true(is.na(lb$Difference_pvalue[lb$Model == lb$Model[1]]))
  expect_equal(lb$Mean_Brier, unname(vapply(res$ML_Models[lb$Model], function(m) mean(m$resample$Brier), numeric(1))))
  expect_named(lb, c("Model", "Mean_Brier", "SD_Brier", "Difference_pvalue", "Chance_pvalue"))
  expect_true(all(lb$Chance_pvalue > 0 & lb$Chance_pvalue <= 1))
  expect_identical({set.seed(1); compute_leaderboard(res)}, {set.seed(1); compute_leaderboard(res)})
})

test_that("compute_leaderboard() uses the selected feature parameters with tunable fold arguments", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification()
  fold_fun <- function(data, folds, bestune = NULL, scale = 1) {
    build <- function(x, s) data.frame(f_sum = (x$g1 + x$g2) * s + if (s > 1) stats::rnorm(nrow(x), sd = 3) else 0,
                                       f_g3 = x$g3)
    if (!is.null(bestune)) {
      s <- bestune$scale[1]
      return(list(cbind(build(data, s), target = data$target), list(), data.frame(scale = s)))
    }
    for (nm in names(folds)) {
      tr <- folds[[nm]]; te <- setdiff(seq_len(nrow(data)), tr)
      saveRDS(lapply(scale, function(s) list(train_data = cbind(build(data[tr, ], s), target = data$target[tr]),
                                             test_data = build(data[te, ], s), rowIndex = te, fold_name = nm,
                                             obs_test = data$target[te], params = data.frame(scale = s))),
              file.path("Results", paste0("fold_", nm, ".rds")))
    }
  }
  res <- suppressWarnings(train_models(features_train = d$X, target_var = d$y, task_type = "classification",
                                       positive_class = "R", k_folds = 2, n_rep = 1, methods = c("KNN", "LASSO"),
                                       custom_features = list(build = fold_fun, tunable = list(scale = c(1, 2)))))
  expect_true(all(vapply(res$ML_Models, function(m) !is.null(m$Feature_parameters), logical(1))))
  lb <- compute_leaderboard(res)
  expect_equal(nrow(lb), 2)
  expect_true(all(lb$Chance_pvalue < 0.05)) # the out-of-fold rows of the selected feature parameters carry the signal
})

test_that("calibrate = TRUE: Platt scaling of the out-of-fold probabilities, same ranking", {
  skip_on_cran()
  skip_if_not_installed("kernlab")
  local_temp_wd()
  d <- sim_classification()
  train <- 1:60; test <- 61:80
  fit <- function(calibrate) suppressWarnings(train_models(features_train = d$X[train, ], target_var = d$y[train],
                                                           task_type = "classification", positive_class = "R",
                                                           k_folds = 3, n_rep = 2, methods = "SVM_radial",
                                                           calibrate = calibrate))
  set.seed(1); res0 <- fit(FALSE)
  set.seed(1); res1 <- fit(TRUE)
  expect_null(res0$Model$Calibration)
  cal <- res1$Model$Calibration
  expect_named(cal, c("a", "b"))
  expect_gt(cal[["b"]], 0)

  # logistic regression of Platt's targets on the log-odds of the out-of-fold predictions of the selected configuration
  oof <- dplyr::semi_join(res1$Model$pred, res1$Model$bestTune, by = names(res1$Model$bestTune))
  pos <- res1$Model$trainingData$.outcome[oof$rowIndex] == "yes"
  target <- ifelse(pos, (sum(pos) + 1) / (sum(pos) + 2), 1 / (sum(!pos) + 2))
  expect_equal(unname(cal), unname(coef(glm(target ~ qlogis(oof$yes), family = quasibinomial()))))

  # test set: calibrated probabilities, same AUROC; predict() gives the same probabilities
  p0 <- compute_prediction(res0, d$X[test, ], target_var = d$y[test])
  p1 <- compute_prediction(res1, d$X[test, ], target_var = d$y[test])
  expect_equal(p1$Predictions$yes, plogis(cal[["a"]] + cal[["b"]] * qlogis(p0$Predictions$yes)))
  expect_equal(pipeML:::metric_ci(p1, "AUROC")$estimate, pipeML:::metric_ci(p0, "AUROC")$estimate)
  expect_equal(unname(predict(res1, d$X[test, ])), p1$Predictions$yes)

  expect_error(train_models(d$X, task_type = "survival", time_var = rep(1, 80), event_var = rep(1, 80),
                            calibrate = TRUE), "only available for classification")
})

test_that("SPLSDA trains with a feature constant in the training samples (spls::spls() rejects such columns)", {
  skip_on_cran()
  skip_if_not_installed("spls")
  local_temp_wd()
  d <- sim_classification(n = 60)
  X <- d$X
  X$const <- 0
  set.seed(1)
  res <- suppressWarnings(train_models(features_train = X, target_var = d$y, task_type = "classification",
                                       positive_class = "R", methods = "SPLSDA", k_folds = 3, n_rep = 1))
  expect_equal(res$Model$method, "spls")
  expect_false("const" %in% res$Model$finalModel$pipeml_columns)
  expect_length(predict(res, X), 60)
})

test_that("train_models(): model names in any case, scaling and feature selection inside the folds", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification(n = 80)
  X <- cbind(d$X, noise = matrix(rnorm(80 * 25), 80, dimnames = list(NULL, paste0("n", 1:25))))
  set.seed(1)
  res <- suppressWarnings(train_models(X[1:60, ], task_type = "classification", target_var = d$y[1:60],
                                       positive_class = "R", methods = c("lasso", "Knn"), k_folds = 2, n_rep = 1,
                                       tune_grids = list(knn = data.frame(k = c(3, 5))),
                                       scaling = "pooled", feature_selection = "auc"))
  expect_setequal(names(res$ML_Models), c("LASSO", "KNN"))
  expect_equal(res$ML_Models$KNN$results$k, c(3, 5))
  expect_length(res$Custom_output$Selected_features, 20) # "auc" keeps 20 features
  expect_false(is.null(res$Custom_output$Scaling))
  utils::capture.output(pred <- pipeML:::evaluate_test_set(res, X[61:80, ], d$y[61:80], n_perm = 0))
  expect_equal(nrow(pred$Predictions), 20)
  expect_error(train_models(X, task_type = "classification", target_var = d$y, positive_class = "R",
                            scaling = "within_cohort"), "batch_var")
  expect_error(train_models(X, task_type = "classification", target_var = d$y, positive_class = "R",
                            methods = "lasso2"), "Available models")
})

test_that("a model that cannot be fitted in a custom fold is excluded instead of stopping the run", {
  d <- sim_classification()
  obs <- factor(d$y[61:80], levels = c("NR", "R"))
  fold <- list(train_data = cbind(d$X[1:60, ], target = factor(d$y[1:60], levels = c("NR", "R"))),
               test_data = d$X[61:80, ], obs_test = obs, rowIndex = 61:80, fold_name = "Fold1.Rep1")
  # a grid with a wrong column: caret stops while fitting glmnet
  expect_warning(out <- pipeML:::compute_custom_k_fold_CV(fold, "glmnet", data.frame(wrong = 1)),
                 "could not be fitted in Fold1.Rep1")
  expect_equal(nrow(out[[1]]), 20)
  expect_true(all(is.na(out[[1]]$R)) && all(is.na(out[[1]]$pred)))
})

test_that("random models give the same CV and final fit with and without a fold construction function", {
  d <- sim_classification(n = 80)
  ident <- fold_features(fit = function(x) list(features = x), project = function(fitted, x) x)
  fit <- function(custom) {
    set.seed(123)
    suppressWarnings(train_models(d$X, task_type = "classification", target_var = d$y, positive_class = "R",
                                  methods = c("RF", "BAG", "XGboost"), k_folds = 2, n_rep = 1, custom_features = custom,
                                  # one nrounds: with xgboost >= 3 the first rounds of a longer fit differ from a shorter
                                  # fit with the same seed, so caret's submodels (fewer rounds predicted from the longest
                                  # fit) cannot match the separate fits of the fold function path
                                  tune_grids = list(XGboost = expand.grid(nrounds = 50, max_depth = c(2, 4), eta = c(0.1, 0.3),
                                                                          gamma = 0, colsample_bytree = 0.8,
                                                                          min_child_weight = 1, subsample = 0.8))))
  }
  utils::capture.output(a <- fit(NULL), b <- fit(ident))
  for (m in names(a$ML_Models)) {
    expect_equal(a$ML_Models[[m]]$results$Mean_AUROC, b$ML_Models[[m]]$results$Mean_AUROC)
    expect_equal(predict(a$ML_Models[[m]], d$X, type = "prob"), predict(b$ML_Models[[m]], d$X, type = "prob"))
  }
})

test_that("a model without class probabilities in every fold is excluded instead of stopping the run", {
  pred <- data.frame(obs = factor(c("no", "yes", "no", "yes")), pred = factor(c("no", "yes", "no", "yes")),
                     no = NA_real_, yes = NA_real_, rowIndex = 1:4, C = 1, Resample = rep(c("F1", "F2"), each = 2))
  expect_warning(out <- pipeML:::cv_metrics_or_null(list(Prediction_folds = pred), "AUROC", "C", "SVM_radial"),
                 "SVM_radial is excluded")
  expect_null(out)
})
