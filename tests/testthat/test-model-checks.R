# Baselines (train_models(baselines = )) and shuffled training labels (compute_label_shuffle())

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
  expect_s3_class(plot_baselines(pred), "ggplot")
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
  expect_s3_class(plot_baselines(lodo), "ggplot")
})

test_that("compute_label_shuffle retrains on shuffled labels, within cohorts", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification(n = 90)
  train <- 1:60
  cohort <- rep(c("A", "B"), 30)
  set.seed(1)
  res <- quiet(train_models(d$X[train, ], "classification", target_var = d$y[train], positive_class = "R",
                            methods = c("LASSO", "CART"), k_folds = 3, n_rep = 1, batch_var = cohort))
  expect_identical(attr(res, "arguments")$batch_var, cohort)
  set.seed(2)
  # The internal body of compute_label_shuffle(), with 3 shuffles instead of 100
  shuffled <- suppressMessages(label_shuffle(res, d$X[train, ], d$X[-train, ], target_var = d$y[-train],
                                             time_var = NULL, event_var = NULL, n_shuffles = 3))
  expect_equal(shuffled$Summary$Metric, c("CV_AUROC", "Test_AUROC"))
  expect_equal(nrow(shuffled$Null_distribution), 3)
  expect_equal(shuffled$Summary$Observed[1], res$CV_metrics$Mean_AUROC[1])
  expect_true(all(shuffled$Summary$Pvalue >= 1 / 4))
  expect_s3_class(plot_label_shuffle(shuffled), "ggplot")
  # Without test data: cross-validation only
  set.seed(2)
  cv_only <- suppressMessages(label_shuffle(res, d$X[train, ], NULL, NULL, NULL, NULL, n_shuffles = 2))
  expect_equal(cv_only$Summary$Metric, "CV_AUROC")
  expect_error(compute_label_shuffle(res, d$X), "training features")
  expect_false("n_shuffles" %in% names(formals(compute_label_shuffle)))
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
})
