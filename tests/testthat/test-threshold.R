# Decision threshold chosen on the out-of-fold predictions (train_models(threshold = )), metrics at that threshold

test_that("fit_threshold(): Youden, sensitivity and specificity rules on the out-of-fold predictions", {
  # out-of-fold predictions of the selected configuration only (k = 1), with the outcome from trainingData
  pred <- data.frame(k = c(rep(1, 8), rep(2, 8)), rowIndex = rep(1:8, 2),
                     yes = c(0.1, 0.2, 0.3, 0.6, 0.4, 0.7, 0.8, 0.9, rep(0.5, 8)))
  model <- structure(list(bestTune = data.frame(k = 1), pred = pred,
                          trainingData = data.frame(.outcome = c("no", "no", "no", "no", "yes", "yes", "yes", "yes"))),
                     class = "train")
  expect_equal(fit_threshold(model, 0.3), 0.3)
  expect_equal(fit_threshold(model, "youden"), 0.35)                     # 0.4 to 0.9 positive: sensitivity 1, specificity 0.75
  expect_equal(fit_threshold(model, c(sensitivity = 1)), 0.35)    # highest threshold keeping every positive
  expect_equal(fit_threshold(model, c(specificity = 1)), 0.65)    # lowest threshold excluding every negative
  expect_equal(fit_threshold(model, c(sensitivity = 0.75)), 0.65)
  # on the calibrated probabilities if the model has a calibration curve (here the identity)
  model$Calibration <- c(a = 0, b = 1)
  expect_equal(fit_threshold(model, "youden"), 0.35)

  expect_error(check_threshold("best", "classification"), "threshold")
  expect_error(check_threshold(1.2, "classification"), "threshold")
  expect_error(check_threshold(c(sensitivity = 2), "classification"), "threshold")
  expect_error(check_threshold("sensitivity", "classification"), "threshold")
  expect_error(check_threshold("youden", "survival"), "survival")
  expect_null(check_threshold("logrank", "survival"))
  expect_null(check_threshold(0.5, "survival"))
})

test_that("threshold_metrics(): rates from the confusion counts, bootstrap intervals around them", {
  set.seed(1)
  out <- threshold_metrics(data.frame(Threshold = 0.4, TP = 8, FN = 2, TN = 15, FP = 5))
  est <- stats::setNames(out$Estimate, out$Metric)
  expect_equal(unname(est[c("Sensitivity", "Specificity", "PPV", "NPV", "BalancedAccuracy")]),
               c(0.8, 0.75, 8 / 13, 15 / 17, 0.775))
  expect_true(all(out$Lower <= out$Estimate & out$Estimate <= out$Upper))
  expect_equal(unique(out$Threshold), 0.4)
  # nothing predicted as positive: PPV is NA
  none <- threshold_metrics(data.frame(Threshold = 0.99, TP = 0, FN = 10, TN = 20, FP = 0))
  expect_true(is.na(none$Estimate[none$Metric == "PPV"]))
})

test_that("train_models(threshold = 'youden'): threshold stored, applied by compute_prediction(), re-chosen by select_model()", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification(n = 100)
  train <- 1:70; test <- 71:100
  set.seed(1)
  res <- suppressWarnings(train_models(features_train = d$X[train, ], target_var = d$y[train],
                                       task_type = "classification", positive_class = "R",
                                       methods = c("LASSO", "KNN"), k_folds = 3, n_rep = 2, threshold = "youden"))
  expect_equal(res$Model$Threshold, fit_threshold(res$ML_Models[[selected_model_name(res)]], "youden"))
  pred <- suppressWarnings(compute_prediction(res, d$X[test, ], d$y[test]))
  positive <- pred$Predictions$yes >= res$Model$Threshold
  expect_equal(pred$Confusion$TP, sum(positive & d$y[test] == "R"))
  expect_equal(pred$Confusion$FP, sum(positive & d$y[test] != "R"))
  expect_equal(pred$Threshold_metrics$Estimate[pred$Threshold_metrics$Metric == "F1"],
               2 * pred$Confusion$TP / (2 * pred$Confusion$TP + pred$Confusion$FP + pred$Confusion$FN))
  expect_equal(pred$Predictions$group == "yes", positive)
  # select_model(): the other model gets its own threshold, chosen by the same rule
  other <- setdiff(names(res$ML_Models), selected_model_name(res))
  expect_equal(select_model(res, other)$Model$Threshold, fit_threshold(res$ML_Models[[other]], "youden"))
  expect_true(is.na(compute_leaderboard(res)$Difference_pvalue[1])) # the selected model is still found

  # default 0.5: nothing stored, metrics at 0.5
  set.seed(1)
  res05 <- suppressWarnings(train_models(features_train = d$X[train, ], target_var = d$y[train],
                                         task_type = "classification", positive_class = "R",
                                         methods = "LASSO", k_folds = 3, n_rep = 1))
  expect_null(res05$Model$Threshold)
  expect_equal(suppressWarnings(compute_prediction(res05, d$X[test, ], d$y[test]))$Confusion$Threshold, 0.5)
})

test_that("compute_lodo(threshold = ): threshold of each held-out cohort's model, pooled counts", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  set.seed(1)
  n <- 30
  cohort <- rep(c("A", "B", "C"), each = n)
  y <- ifelse(rep(c(TRUE, FALSE), length.out = 3 * n), "R", "NR")
  X <- data.frame(f1 = rnorm(3 * n) + 2 * (y == "R"), f2 = rnorm(3 * n), f3 = rnorm(3 * n))
  out <- suppressMessages(suppressWarnings(compute_lodo(X, target_var = y, positive_class = "R", cohort = cohort,
                                                         scaling = "none", methods = "LASSO", k_folds = 2, n_rep = 1,
                                                         threshold = "youden")))
  expect_equal(out$Performance$Threshold, vapply(out$Models, function(m) m$Model$Threshold, numeric(1)), ignore_attr = TRUE)
  confusion <- do.call(rbind, lapply(out$Predictions, `[[`, "Confusion"))
  expect_equal(unique(out$Pooled_metrics$Model), "LASSO") # one block of rows per model
  pooled <- stats::setNames(out$Pooled_metrics$Estimate, out$Pooled_metrics$Metric)
  expect_equal(unname(pooled["Sensitivity"]), sum(confusion$TP) / sum(confusion$TP + confusion$FN))
  expect_equal(unname(pooled["Specificity"]), sum(confusion$TN) / sum(confusion$TN + confusion$FP))
})
