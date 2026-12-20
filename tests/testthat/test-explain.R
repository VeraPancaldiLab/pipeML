# Explanations of the final model beyond SHAP values (added 2026-12-07): SHAP summary plot, permutation importance,
# partial dependence

test_that("permutation importance, partial dependence and SHAP summary plot (classification)", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification()
  res <- suppressWarnings(train_models(features_train = d$X[1:60, ], target_var = d$y[1:60],
                                       task_type = "classification", positive_class = "R", k_folds = 2, n_rep = 1,
                                       methods = "LASSO"))

  # g1 and g2 drive the response, g3 is noise
  set.seed(1); imp <- compute_permutation_importance(res$Model, test_data = d$X[61:80, ], target_var = d$y[61:80],
                                        n_rep = 5)
  expect_setequal(imp$Feature[1:2], c("g1", "g2"))
  expect_equal(attr(imp, "baseline"),
               pipeML:::metric_ci(compute_prediction(res, d$X[61:80, ], target_var = d$y[61:80]), "AUROC")$estimate)
  set.seed(1); expect_identical(imp, compute_permutation_importance(res$Model, test_data = d$X[61:80, ], target_var = d$y[61:80],
                                                       n_rep = 5))
  expect_equal(nrow(compute_permutation_importance(res$Model, n_rep = 2)), 3) # training samples
  expect_error(compute_permutation_importance(res$Model, test_data = d$X[61:80, "g1", drop = FALSE],
                                              target_var = d$y[61:80]), "missing")

  pd <- plot_partial_dependence(res$Model, c("g1", "g3"), grid_size = 10)
  expect_s3_class(pd, "ggplot")
  g1 <- pd$data[pd$data$feature == "g1", ]
  expect_true(all(diff(g1$prediction) > 0)) # the probability of R increases with g1
  expect_error(plot_partial_dependence(res$Model, "unknown"), "not used by the model")

  shap <- compute_shap_values(res$Model)
  pred <- predict(res$Model, newdata = res$Model$trainingData[, colnames(shap)], type = "prob")$yes
  expect_equal(unname(attr(shap, "baseline") + rowSums(shap)), pred, tolerance = 1e-6)
  expect_equal(attr(shap, "features"), res$Model$trainingData[, colnames(shap)], ignore_attr = TRUE)
  p <- plot_shap_summary(shap, top_n = 2)
  expect_s3_class(p, "ggplot")
  expect_equal(levels(p$data$feature), rev(names(sort(colMeans(abs(shap)), decreasing = TRUE))[1:2]))
  expect_error(plot_shap_summary(as.data.frame(as.matrix(shap))), "compute_shap_values")
  # Bar: mean absolute SHAP values; waterfall: from the baseline to the prediction of the sample; dependence
  bar <- plot_shap_summary(shap, type = "bar")
  expect_equal(bar$data$importance, unname(sort(colMeans(abs(shap)), decreasing = TRUE)))
  wf <- plot_shap_summary(shap, type = "waterfall", sample = 2, top_n = 1)
  expect_equal(wf$data$start[1], attr(shap, "baseline"))
  expect_equal(wf$data$end[nrow(wf$data)], pred[2], tolerance = 1e-6)
  expect_error(plot_shap_summary(shap, type = "waterfall", sample = "unknown"), "row name")
  dep <- plot_shap_summary(shap, type = "dependence", feature = "g1")
  expect_equal(dep$data$shap, shap$g1)
  expect_error(plot_shap_summary(shap, type = "dependence", feature = "unknown"), "one feature")
})

test_that("permutation importance and partial dependence (survival)", {
  skip_on_cran()
  skip_on_ci()
  local_temp_wd()
  s <- sim_survival()
  res <- suppressWarnings(train_models(s$X, task_type = "survival", time_var = s$time, event_var = s$event,
                                       k_folds = 2, n_rep = 1))
  imp <- compute_permutation_importance(res$Model, n_rep = 2)
  expect_equal(nrow(imp), 3)
  expect_true(attr(imp, "baseline") > 0.5)
  expect_s3_class(plot_partial_dependence(res$Model, "g1", grid_size = 5), "ggplot")
})
