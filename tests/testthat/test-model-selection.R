# select_model(), compute_prediction_models(), plot_classification_performance() and compute_lodo()

test_that("select_model() and compute_prediction_models(): every model predicts the test samples as compute_prediction()", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification(n = 100)
  train <- 1:70; test <- 71:100
  set.seed(1)
  res <- suppressWarnings(train_models(features_train = d$X[train, ], target_var = d$y[train],
                                       task_type = "classification", positive_class = "R",
                                       methods = c("LASSO", "KNN", "CART"), k_folds = 3, n_rep = 1, calibrate = TRUE))
  selected <- pipeML:::selected_model_name(res)
  other <- setdiff(names(res$ML_Models), selected)[1]

  res2 <- select_model(res, other)
  expect_equal(pipeML:::selected_model_name(res2), other)
  expect_equal(res2$Model$method, res$ML_Models[[other]]$method)
  expect_equal(res2$Model$Calibration, suppressWarnings(pipeML:::fit_calibration(res$ML_Models[[other]])))
  expect_output(print(res2), other)
  expect_equal(compute_leaderboard(res2)$Model[is.na(compute_leaderboard(res2)$Difference_pvalue)], other)
  expect_error(select_model(res, "RF"), "trained models")

  pm <- suppressWarnings(compute_prediction_models(res, d$X[test, ], d$y[test]))
  expect_equal(pm$Summary$Model, res$CV_metrics$model)
  expect_equal(pm$Summary$Selected, pm$Summary$Model == selected)
  expect_true(all(pm$Summary$Chance_pvalue > 0 & pm$Summary$Chance_pvalue <= 1))
  expect_false(anyNA(pm$Predictions[[1]]$Performance$Chance_pvalue)) # p-value of each model too
  # same probabilities as compute_prediction() with that model (calibrated)
  p_other <- suppressWarnings(compute_prediction(res2, d$X[test, ], target_var = d$y[test]))
  expect_equal(pm$Predictions[[other]]$Predictions, p_other$Predictions)
  expect_equal(pm$Summary$Test_AUROC[pm$Summary$Model == other], pipeML:::metric_ci(p_other, "AUROC")$estimate)

  one <- plot_classification_performance(pm, models = other)
  several <- plot_classification_performance(pm)
  expect_s3_class(several$ROC, "ggplot")
  expect_length(unique(several$ROC$data$color), 3)
  expect_length(unique(one$PRC$data$color), 1)
  expect_error(plot_classification_performance(res), "compute_prediction_models")
  expect_error(plot_survival_performance(pm), "plot_classification_performance")
})

test_that("compute_lodo(): every model predicts every held-out cohort; select_model() picks one", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  set.seed(1)
  n <- 30
  cohort <- rep(c("A", "B", "C"), each = n)
  y <- ifelse(rep(c(TRUE, FALSE), length.out = 3 * n), "R", "NR")
  X <- data.frame(f1 = rnorm(3 * n) + 2 * (y == "R"), f2 = rnorm(3 * n), f3 = rnorm(3 * n))
  run <- function(...) suppressMessages(suppressWarnings(compute_lodo(X, target_var = y, positive_class = "R", cohort = cohort,
                                                                       scaling = "none", methods = c("KNN", "LASSO"),
                                                                       k_folds = 2, n_rep = 1, ...)))
  out <- run()
  expect_equal(nrow(out$Performance), 6)
  expect_equal(sort(unique(out$Performance$Model)), c("KNN", "LASSO"))
  expect_equal(sum(out$Performance$Selected), 3) # one model selected per cohort
  expect_true(all(out$Performance$Chance_pvalue > 0 & out$Performance$Chance_pvalue <= 1))
  # same columns as compute_prediction_models()$Summary, with the cohort first
  pm <- suppressWarnings(compute_prediction_models(out$Models$A, X[cohort == "A", ], y[cohort == "A"]))
  expect_identical(names(out$Performance), c("Cohort", names(pm$Summary)))
  sel <- out$Performance[out$Performance$Selected, ]
  for (co in c("A", "B", "C")) {
    expect_identical(out$Predictions[[co]], out$Model_predictions[[co]][[sel$Model[sel$Cohort == co]]])
  }

  knn <- select_model(out, "KNN")
  expect_equal(knn$Performance$Selected, knn$Performance$Model == "KNN")
  expect_identical(knn$Predictions$B, out$Model_predictions$B$KNN)
  expect_equal(pipeML:::selected_model_name(knn$Models$A), "KNN")

  expect_length(unique(plot_classification_performance(out, cohort = "B")$ROC$data$color), 2)
  expect_length(unique(plot_classification_performance(out, models = "LASSO")$ROC$data$color), 3)
  expect_error(plot_classification_performance(out, models = c("KNN", "LASSO")), "cohort")
  expect_equal(select_model(out, "knn")$Performance$Selected, knn$Performance$Selected) # any case
})
