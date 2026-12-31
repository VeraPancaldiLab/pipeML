# Helpers of R/lodo.R: scaling, feature selection, permutation chance level, near-constant predictions

make_cohorts <- function() {
  set.seed(1)
  n <- 30
  cohort <- rep(c("A", "B", "C"), each = n)
  y <- rep(c(TRUE, FALSE), length.out = 3 * n)
  X <- matrix(rnorm(3 * n * 5), ncol = 5, dimnames = list(NULL, paste0("f", 1:5)))
  X[, 1] <- X[, 1] + 2 * y                    # informative feature
  X <- X + rep(c(0, 5, 10), each = n)         # cohort shift
  list(X = as.data.frame(X), y = y, cohort = cohort)
}

test_that("pooled scaling uses the training mean and SD", {
  d <- make_cohorts()
  train <- d$cohort != "C"
  sc <- compute_scaling(d$X[train, ], "pooled")
  Z <- apply_scaling(d$X, sc)
  expect_equal(unname(colMeans(Z[train, ])), rep(0, 5), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(mean(Z$f2[!train]), 0))) # held-out cohort keeps its shift
})

test_that("within-cohort scaling centres every cohort, including one not seen in training", {
  d <- make_cohorts()
  train <- d$cohort != "C"
  sc <- compute_scaling(d$X[train, ], "within_cohort", d$cohort[train])
  Z <- apply_scaling(d$X, sc, d$cohort)
  expect_equal(as.numeric(tapply(Z$f2, d$cohort, mean)), rep(0, 3), tolerance = 1e-12)
  expect_error(apply_scaling(d$X, sc), "cohort")
})

test_that("ComBat: equal to sva::ComBat() on the training samples, a new cohort corrected from its own features", {
  d <- make_cohorts()
  X <- d$X
  X$f2 <- X$f2 * rep(c(1, 3, 0.5), each = 30) # cohort differences of scale too
  train <- d$cohort != "C"
  sc <- compute_scaling(X[train, ], "combat", d$cohort[train])
  Z <- apply_scaling(X, sc, d$cohort)
  if (requireNamespace("sva", quietly = TRUE)) {
    ref <- suppressMessages(sva::ComBat(t(as.matrix(X[train, ])), batch = d$cohort[train]))
    expected <- sweep(sweep(t(ref), 2, sc$pooled$center, "-"), 2, sc$pooled$scale, "/")
    expect_equal(as.matrix(Z[train, ]), expected, ignore_attr = TRUE, tolerance = 1e-6)
  }
  # the cohort shift is removed, also in the cohort not seen in training
  expect_true(all(abs(tapply(Z$f2, d$cohort, mean)) < 0.3))
  expect_equal(as.matrix(apply_scaling(X[!train, ], sc, d$cohort[!train])), as.matrix(Z[!train, ]), ignore_attr = TRUE)
})

test_that("feature selection keeps the informative feature", {
  d <- make_cohorts()
  target <- ifelse(d$y, "yes", "no")
  expect_equal(select_features(d$X, target, "auc", n_features = 3)[1], "f1")
  # fewer than 2 features: the 2 with the largest univariate effect are kept
  expect_warning(sel <- select_features(d$X, target, "auc", n_features = 1), "fewer than 2")
  expect_length(sel, 2)
})

test_that("permutation chance level separates signal from noise", {
  d <- make_cohorts()
  signal <- d$X$f1 - rep(c(0, 5, 10), each = 30) # cohort shift removed
  set.seed(1); res <- compute_permutation_chance(cbind(signal = signal, noise = d$X$f3), d$y, n_perm = 200)
  expect_lt(res$p_value[res$Model == "signal"], 0.05)
  expect_gt(res$p_value[res$Model == "noise"], 0.05)
  expect_true(all(res$p_adjusted >= res$p_value))
  expect_equal(res$AUROC, unname(c(auroc_rank(signal, d$y), auroc_rank(d$X$f3, d$y))))

  # deprecated name and seed: same result as set.seed() before the new function
  expect_warning(old <- compute_permutation_auroc(cbind(signal = signal, noise = d$X$f3), d$y, n_perm = 200, seed = 1),
                 "deprecated")
  expect_equal(old, res)

  # survival: C-index of risk scores (higher = higher risk)
  set.seed(2)
  risk <- rnorm(60)
  time <- stats::rexp(60, exp(risk))
  res_s <- compute_permutation_chance(cbind(risk = risk), survival::Surv(time, rep(1, 60)), n_perm = 100)
  expect_named(res_s, c("Model", "CINDEX", "Chance_lower", "Chance_upper", "p_value", "p_adjusted"))
  expect_gt(res_s$CINDEX, 0.6)
  expect_lt(res_s$p_value, 0.05)
})

test_that("near-constant predictions give a warning", {
  expect_warning(check_constant_predictions(rep(0.4, 10)), "Near-constant")
  expect_warning(check_constant_predictions(seq(0, 1, length.out = 10)), NA)
  expect_warning(check_constant_predictions(rep(0.4, 10), sd_thr = NA), NA)
})

test_that("compute_lodo(): one held-out prediction per cohort, everything learned on the other cohorts", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- make_cohorts()
  y <- ifelse(d$y, "R", "NR")
  run <- function(...) suppressWarnings(compute_lodo(d$X, target_var = y, positive_class = "R", cohort = d$cohort,
                                                     methods = c("KNN", "LASSO"), k_folds = 2, n_rep = 1, ...))

  # within-cohort scaling: the features of make_cohorts() are shifted by cohort
  out <- run(scaling = "within_cohort")
  expect_equal(out$Performance$Cohort, rep(c("A", "B", "C"), each = 2)) # every model predicts every cohort
  expect_equal(sum(out$Performance$Selected), 3)
  expect_true(all(out$Performance$Test_AUROC >= 0 & out$Performance$Test_AUROC <= 1))
  expect_true(all(out$Performance$Test_AUROC_lower <= out$Performance$Test_AUROC & out$Performance$Test_AUROC <= out$Performance$Test_AUROC_upper))
  expect_false(any(c("Chance_lower", "Chance_upper") %in% names(out$Performance)))
  expect_named(out$Predictions, c("A", "B", "C"))
  expect_equal(nrow(out$Predictions$A$Predictions), sum(d$cohort == "A"))
  # each model was trained without its held-out cohort (scaling learned on the other two)
  expect_equal(nrow(out$Models$A$Model$trainingData), sum(d$cohort != "A"))
  expect_setequal(names(out$Models$A$Custom_output$Scaling$per_cohort), c("B", "C"))
  # the informative feature, shifted by cohort, is predictive once each cohort is scaled
  expect_true(mean(out$Performance$Test_AUROC[out$Performance$Selected]) > 0.7)

  # ComBat learned on the training cohorts, the held-out cohort corrected from its own features
  out <- run(scaling = "combat")
  expect_setequal(names(out$Models$A$Custom_output$Scaling$per_cohort), c("B", "C"))
  expect_true(mean(out$Performance$Test_AUROC[out$Performance$Selected]) > 0.7)

  # no processing (plain pipeML path)
  out <- run(scaling = "none")
  expect_named(out$Models, c("A", "B", "C"))
  expect_length(list.files(), 0) # nothing written to the working directory
})

test_that("compute_lodo(save_dir): each held-out cohort saved, a stopped run continues with the same results", {
  skip_on_cran()
  local_temp_wd()
  d <- make_cohorts()
  y <- ifelse(d$y, "R", "NR")
  run <- function() suppressWarnings(compute_lodo(d$X, target_var = y, positive_class = "R", cohort = d$cohort,
                                                  methods = "KNN", k_folds = 2, n_rep = 1, save_dir = "lodo"))
  set.seed(1)
  full <- run()
  expect_setequal(list.files("lodo"), c("A.rds", "B.rds", "C.rds"))
  expect_null(full$Models) # the models are in the files only
  expect_s3_class(readRDS("lodo/A.rds")$Model, "pipeml_fit")
  unlink("lodo/B.rds") # as if the run had stopped during cohort B
  set.seed(1)
  expect_message(resumed <- run(), "Held-out cohort: A (read from", fixed = TRUE)
  expect_equal(resumed$Performance, full$Performance)
  expect_equal(resumed$Pooled_metrics, full$Pooled_metrics)
})

test_that("compute_lodo() with custom features: their test function and cohort_arg", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- make_cohorts()
  y <- ifelse(d$y, "R", "NR")
  # the feature is the first feature centred within each training cohort; the cohort of the training samples comes
  # through `batch`
  fold_fun <- function(data, folds, bestune = NULL, batch) {
    stopifnot(length(batch) == nrow(data))
    build <- function(x, b) data.frame(f1c = x$f1 - stats::ave(x$f1, b), f2 = x$f2)
    if (!is.null(bestune)) return(list(cbind(build(data, batch), target = data$target), list(n = nrow(data)), bestune))
    for (nm in names(folds)) {
      tr <- folds[[nm]]; te <- setdiff(seq_len(nrow(data)), tr)
      saveRDS(list(train_data = cbind(build(data[tr, ], batch[tr]), target = data$target[tr]),
                   test_data = build(data[te, ], batch[te]), rowIndex = te, fold_name = nm, obs_test = data$target[te]),
              file.path("Results", paste0("fold_", nm, ".rds")))
    }
  }
  test_fun <- function(custom_output, test_data) data.frame(f1c = test_data$f1 - mean(test_data$f1), f2 = test_data$f2)

  expect_error(compute_lodo(d$X, target_var = y, positive_class = "R", cohort = d$cohort, custom_features = fold_fun),
               "`test` function")
  out <- suppressWarnings(compute_lodo(d$X, target_var = y, positive_class = "R", cohort = d$cohort,
                                       custom_features = list(build = fold_fun, test = test_fun, cohort_arg = "batch"),
                                       scaling = "none",
                                       methods = c("KNN", "LASSO"), k_folds = 2, n_rep = 1))
  expect_equal(unique(out$Performance$Cohort), c("A", "B", "C"))
  expect_equal(out$Models$A$Custom_output$n, sum(d$cohort != "A"))
  expect_true(all(out$Performance$Test_AUROC[out$Performance$Selected] > 0.7))
})

test_that("compute_prediction() returns the chance level of the test AUROC and C-index", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification(n = 100)
  set.seed(1)
  res <- train_models(d$X[1:70, ], task_type = "classification", target_var = d$y[1:70], positive_class = "R", methods = "LASSO",
                      k_folds = 3, n_rep = 1)
  utils::capture.output(pred <- compute_prediction(res, d$X[71:100, ], d$y[71:100]))
  # chance level of every metric, next to its baseline (the AUROC p-value is that of compute_permutation_chance())
  expect_named(pred$Performance, c("Metric", "Estimate", "Lower", "Upper", "Baseline", "Chance_pvalue"))
  expect_true(all(pred$Performance$Chance_pvalue < 0.05))
  set.seed(3); utils::capture.output(c1 <- compute_prediction(res, d$X[71:100, ], d$y[71:100]))
  set.seed(3); utils::capture.output(c0 <- pipeML:::evaluate_test_set(res, d$X[71:100, ], d$y[71:100], n_perm = 0))
  auroc_p <- pipeML:::compute_permutation_chance(cbind(m = c0$Predictions$yes), d$y[71:100] == "R")$p_value
  expect_equal(c1$Performance$Chance_pvalue[1], auroc_p)
  # the points of the curves and their bands are attributes, not elements
  expect_false(any(c("Metrics", "Curve_bands") %in% names(pred)))
  expect_named(attr(pred, "curve_bands"), c("ROC", "PRC"))
  expect_s3_class(attr(pred, "metrics"), "data.frame")
  # the bootstrap intervals are drawn before the permutations: unchanged with n_perm = 0
  set.seed(2); utils::capture.output(a <- pipeML:::evaluate_test_set(res, d$X[71:100, ], d$y[71:100], n_perm = 0))
  set.seed(2); utils::capture.output(b <- compute_prediction(res, d$X[71:100, ], d$y[71:100]))
  expect_true(all(is.na(a$Performance$Chance_pvalue[1:2]))) # AUROC, AUPRC: shuffles; Brier, LogLoss: bootstrap
  expect_false(anyNA(a$Performance$Chance_pvalue[3:4]))
  expect_equal(a$Performance[1:5], b$Performance[1:5])
  expect_equal(a$Threshold_metrics, b$Threshold_metrics)

  skip_if_not_installed("censored")
  skip_if_not_installed("glmnet")
  s <- sim_survival(n = 100)
  set.seed(1)
  res_s <- suppressWarnings(train_models(s$X[1:70, ], task_type = "survival", time_var = s$time[1:70],
                                         event_var = s$event[1:70], methods = "proportional_hazards_glmnet",
                                         k_folds = 3, n_rep = 1))
  utils::capture.output(pred_s <- compute_prediction(res_s, s$X[71:100, ], time_var = s$time[71:100],
                                                     event_var = s$event[71:100], eval_times = 1))
  expect_equal(pred_s$Performance$Metric, c("CINDEX", "IBS"))
  expect_true(all(pred_s$Performance$Chance_pvalue > 0 & pred_s$Performance$Chance_pvalue <= 1))
})
