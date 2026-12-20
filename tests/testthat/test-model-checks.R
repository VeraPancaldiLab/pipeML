# Baselines (train_models(baselines = )) and shuffled training labels (train_models(shuffle_labels = TRUE))

quiet <- function(expr) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(expr))
  out
}

test_that("baselines get the same folds and do not change the main model", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification(n = 90)
  train <- 1:60
  clinical <- data.frame(stage = rep(c("I", "II", "III"), 30), age = seq(40, 80, length.out = 90),
                         row.names = rownames(d$X))
  args <- list(features_train = d$X[train, ], task_type = "classification", target_var = d$y[train],
               positive_class = "R", methods = c("LASSO", "CART"), k_folds = 3, n_rep = 2)
  set.seed(1)
  res0 <- quiet(do.call(train_models, args))
  set.seed(1)
  res <- quiet(do.call(train_models, c(args, list(baselines = list(g1 = "g1", clinical = clinical[train, ])))))
  expect_equal(res$CV_metrics, res0$CV_metrics)
  expect_named(res$Baselines, c("g1", "clinical"))
  folds <- function(m) lapply(split(m$pred$rowIndex, m$pred$Resample), function(x) sort(unique(x)))
  expect_identical(folds(res$Baselines$g1$Model), folds(res$Model))
  expect_identical(folds(res$Baselines$clinical$Model), folds(res$Model))
  # The data-frame baseline is not used by the main model, and its columns are ignored in the test data
  expect_setequal(res$Model$coefnames, c("g1", "g2", "g3"))
  test <- cbind(d$X[-train, ], clinical[-train, ])
  expect_equal(predict(res, test), predict(res0, d$X[-train, ]))

  set.seed(2)
  pred <- quiet(compute_prediction(res, test, target_var = d$y[-train]))
  set.seed(2)
  pred0 <- quiet(compute_prediction(res0, d$X[-train, ], target_var = d$y[-train]))
  expect_equal(pred$Performance, pred0$Performance)
  comparison <- pred$Baseline_comparison
  expect_equal(comparison$Model, c("Main", "g1", "clinical"))
  expect_equal(comparison$Estimate[1], pred$Performance$Estimate[1])
  expect_equal(comparison$Difference[-1], comparison$Estimate[1] - comparison$Estimate[-1])
  expect_true(all(comparison$Difference_pvalue[-1] > 0 & comparison$Difference_pvalue[-1] <= 1))
  expect_true(is.na(comparison$Difference[1]))
  plots <- plot_baselines(pred)
  expect_named(plots, c("AUROC", "ROC"))
  expect_s3_class(plots$ROC, "ggplot")
  # ROC curves: one per model on the grid, the band around the curve, the AUROC of the curve close to the estimate
  roc <- attr(comparison, "roc")
  expect_equal(unique(roc$Model), c("Main", "g1", "clinical"))
  expect_true(all(roc$lower <= roc$tpr + 1e-9 & roc$tpr <= roc$upper + 1e-9))
  main <- roc[roc$Model == "Main", ]
  expect_equal(sum(diff(main$fpr) * (head(main$tpr, -1) + tail(main$tpr, -1)) / 2), comparison$Estimate[1],
               tolerance = 0.01)
  expect_error(quiet(compute_prediction(res, d$X[-train, ], target_var = d$y[-train])), "not found in the test data")
  expect_error(train_models(d$X, "classification", target_var = d$y, positive_class = "R",
                            baselines = list(a = "unknown")), "not found")
})

test_that("compute_lodo compares the baselines per cohort and pooled", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification(n = 120)
  X <- cbind(d$X, stage = rep(c("I", "II"), 60))
  cohort <- rep(c("A", "B", "C"), length.out = 120)
  set.seed(3)
  lodo <- quiet(compute_lodo(X, target_var = d$y, positive_class = "R", cohort = cohort, covariates = "stage",
                             methods = "LASSO", k_folds = 3, n_rep = 1,
                             baselines = list(g1 = c("g1", "stage"))))
  comparison <- lodo$Baseline_comparison
  expect_equal(unique(comparison$Cohort), c("A", "B", "C", "Pooled"))
  pooled <- comparison[comparison$Cohort == "Pooled", ]
  expect_equal(pooled$Estimate, as.numeric(tapply(comparison$Estimate[comparison$Cohort != "Pooled"],
                                                  comparison$Model[comparison$Cohort != "Pooled"], mean)[pooled$Model]))
  plots <- plot_baselines(lodo)
  expect_named(plots, c("AUROC", "ROC"))
  expect_setequal(unique(attr(comparison, "roc")$Cohort), c("A", "B", "C"))
  expect_error(compute_lodo(X, target_var = d$y, positive_class = "R", cohort = cohort, shuffle_labels = TRUE),
               "not available")
})

test_that("shuffle_labels retrains on shuffled labels, within cohorts", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification(n = 90)
  train <- 1:60
  cohort <- rep(c("A", "B"), 30)
  args <- list(features_train = d$X[train, ], task_type = "classification", target_var = d$y[train],
               positive_class = "R", methods = c("LASSO", "CART"), k_folds = 3, n_rep = 1, batch_var = cohort)
  set.seed(1)
  res0 <- quiet(do.call(train_models, args))
  set.seed(1)
  res <- quiet(do.call(train_models, c(args, list(shuffle_labels = TRUE, n_shuffles = 3))))
  # The shuffles come after the training: the model is the same as without them
  expect_equal(res$CV_metrics, res0$CV_metrics)
  shuffled <- res$Label_shuffle
  expect_equal(shuffled$Summary$Metric, "CV_AUROC")
  expect_equal(nrow(shuffled$Null_distribution), 3)
  expect_length(shuffled$Models, 3)
  expect_equal(shuffled$Summary$Observed, res$CV_metrics$Mean_AUROC[1])
  expect_true(all(shuffled$Summary$Pvalue >= 1 / 4))
  expect_named(plot_baselines(res), "Shuffle")
  set.seed(2)
  pred <- quiet(compute_prediction(res, d$X[-train, ], target_var = d$y[-train]))
  expect_equal(pred$Label_shuffle$Summary$Metric, c("CV_AUROC", "Test_AUROC"))
  expect_equal(pred$Label_shuffle$Summary$Observed[2], pred$Performance$Estimate[1])
  expect_equal(pred$Label_shuffle$Null_distribution$CV_AUROC, shuffled$Null_distribution$CV_AUROC)
  expect_true(all(!is.na(pred$Label_shuffle$Null_distribution$Test_AUROC)))
  expect_s3_class(plot_baselines(pred)$Shuffle, "ggplot")
  expect_error(plot_baselines(res0), "shuffle_labels")
  # compute_label_shuffle() after training gives what train_models(shuffle_labels = TRUE) gives
  set.seed(1)
  res1 <- quiet(do.call(train_models, args))
  res1 <- quiet(compute_label_shuffle(res1, args$features_train, n_shuffles = 3))
  expect_equal(res1$Label_shuffle$Summary, shuffled$Summary)
  expect_equal(res1$Label_shuffle$Null_distribution, shuffled$Null_distribution)
  expect_error(compute_label_shuffle(res$Model, args$features_train), "output of train_models")
  expect_error(compute_label_shuffle(res0, args$features_train, n_shuffles = 0), "positive integer")
})

test_that("survival baselines compare C-indexes", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_survival(n = 90)
  train <- 1:60
  set.seed(1)
  res <- quiet(train_models(d$X[train, ], "survival", time_var = d$time[train], event_var = d$event[train],
                            methods = "cox_ph_survival", k_folds = 3, n_rep = 1, baselines = list(g3 = "g3")))
  set.seed(2)
  pred <- quiet(compute_prediction(res, d$X[-train, ], time_var = d$time[-train], event_var = d$event[-train]))
  expect_equal(pred$Baseline_comparison$Metric, c("CINDEX", "CINDEX"))
  expect_equal(pred$Baseline_comparison$Model, c("Main", "g3"))
  expect_equal(pred$Baseline_comparison$Estimate[1], pred$Performance$Estimate[1], tolerance = 0.01)
  # risk groups of the main model: those of compute_prediction()
  groups <- attr(pred$Baseline_comparison, "risk_groups")
  expect_equal(groups$group[groups$Model == "Main"], as.character(pred$Predictions$group))
  plots <- plot_baselines(pred)
  expect_named(plots, c("CINDEX", "KM"))
  expect_s3_class(plots$KM, "ggplot")
  # Survival shuffles: C-index
  set.seed(1)
  res_s <- quiet(train_models(d$X[train, ], "survival", time_var = d$time[train], event_var = d$event[train],
                              methods = "cox_ph_survival", k_folds = 3, n_rep = 1, shuffle_labels = TRUE,
                              n_shuffles = 2))
  pred_s <- quiet(compute_prediction(res_s, d$X[-train, ], time_var = d$time[-train], event_var = d$event[-train]))
  expect_equal(pred_s$Label_shuffle$Summary$Metric, c("CV_CINDEX", "Test_CINDEX"))
  expect_equal(pred_s$Label_shuffle$Summary$Observed[2], pred_s$Performance$Estimate[1], tolerance = 0.01)
})
