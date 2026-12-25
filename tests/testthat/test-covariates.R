# Clinical covariates and median imputation (R/covariates.R, with_fold_processing())

test_that("encode_covariates(): numeric kept, k - 1 dummies with the first level as reference", {
  cov <- data.frame(age = c(50, 60, 70), stage = factor(c("II", "I", "III"), levels = c("I", "II", "III")),
                    sex = c("M", "F", "M"), row.names = c("a", "b", "c"))
  enc <- encode_covariates(cov)
  expect_equal(colnames(enc$data), c("age", "stage_II", "stage_III", "sex_M"))
  expect_equal(rownames(enc$data), c("a", "b", "c"))
  expect_equal(enc$data$stage_II, c(1, 0, 0))
  expect_equal(enc$data$stage_III, c(0, 0, 1))
  expect_equal(enc$data$sex_M, c(1, 0, 1))
  # new samples use the training levels
  new <- encode_covariates(data.frame(age = 40, stage = "III", sex = "F"), enc$levels)$data
  expect_equal(unlist(new), c(age = 40, stage_II = 0, stage_III = 1, sex_M = 0))
  expect_error(encode_covariates(data.frame(age = 40, stage = "IV", sex = "F"), enc$levels), "not seen")
  expect_error(encode_covariates(data.frame(sex = c("M", NA))), "missing values")
})

test_that("with_fold_processing(): medians learned on the training rows of each fold, covariates not given to fold_fun", {
  local_temp_wd()
  set.seed(1)
  data <- data.frame(g1 = rnorm(20), g2 = rnorm(20), age = rnorm(20, 60, 10), target = rep(c("yes", "no"), 10))
  data$g1[c(1, 12)] <- NA
  data$age[2] <- NA
  folds <- list(Fold1 = 1:10, Fold2 = 11:20)
  seen <- NULL
  fold_fun <- function(data, folds = NULL, bestune = NULL) {
    seen <<- colnames(data)
    prepare_identity_folds(data, folds, bestune)
  }
  wrapper <- with_fold_processing(fold_fun, scaling = "none", impute = "median", covariates = "age")
  wrapper(data, folds)
  expect_equal(seen, c("g1", "g2", "target"))
  f1 <- readRDS("Results/fold_Fold1.rds")
  expect_equal(f1$test_data["12", "g1"], stats::median(data$g1[1:10], na.rm = TRUE))
  expect_equal(f1$train_data["1", "g1"], stats::median(data$g1[1:10], na.rm = TRUE))
  expect_equal(f1$train_data["2", "age"], stats::median(data$age[1:10], na.rm = TRUE))
  expect_equal(colnames(f1$test_data), c("g1", "g2", "age"))
  final <- wrapper(data, bestune = data.frame(k = 1))
  expect_false(anyNA(final[[1]]))
  expect_equal(final[[2]]$Imputation[["g1"]], stats::median(data$g1, na.rm = TRUE))
  expect_equal(final[[2]]$Covariates, "age")
})

test_that("train_models() with covariates and median imputation: training, predict() and compute_prediction()", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification(n = 100)
  X <- d$X
  set.seed(2)
  X$stage <- factor(sample(c("I", "II", "III"), 100, TRUE), levels = c("I", "II", "III"))
  X$age <- 1                 # constant covariate
  X$g1[c(3, 50)] <- NA
  tr <- 1:70; te <- 71:100

  expect_error(train_models(X[tr, ], d$y[tr], task_type = "classification", positive_class = "R", methods = "LASSO",
                            k_folds = 3, n_rep = 1, covariates = c("stage", "age")), "impute")
  expect_error(train_models(X[tr, ], d$y[tr], task_type = "classification", positive_class = "R", methods = "LASSO",
                            covariates = "grade", impute = "median"), "not found")
  res <- suppressWarnings(train_models(X[tr, ], d$y[tr], task_type = "classification", positive_class = "R",
                                       methods = c("LASSO", "KNN"), k_folds = 3, n_rep = 1,
                                       covariates = c("stage", "age"), impute = "median"))
  expect_true(all(c("stage_II", "stage_III", "age") %in% colnames(res$Model$trainingData)))
  expect_false(anyNA(res$Model$trainingData))
  p <- predict(res, X[te, ])
  expect_length(p, 30)
  expect_false(anyNA(p))
  pred <- suppressWarnings(compute_prediction(res, X[te, ], d$y[te]))
  expect_equal(pred$Predictions$yes, unname(p))
  bad <- X[te, ]
  bad$stage <- as.character(bad$stage)
  bad$stage[1] <- "IV"
  expect_error(predict(res, bad), "not seen")

  # LASSO does not penalize the covariates: a noise covariate keeps a non-zero coefficient, as both stage dummies
  X$noise <- stats::rnorm(100)
  lasso <- suppressWarnings(train_models(X[tr, ], d$y[tr], task_type = "classification", positive_class = "R",
                                         methods = "LASSO", k_folds = 3, n_rep = 1, impute = "median",
                                         covariates = c("stage", "noise"),
                                         tune_grids = list(LASSO = data.frame(alpha = 1, lambda = 0.5))))
  coefs <- as.matrix(stats::coef(lasso$Model$finalModel, s = 0.5))[, 1]
  expect_true(all(coefs[c("stage_II", "stage_III", "noise")] != 0))
  expect_true(all(coefs[c("g1", "g2", "g3")] == 0))   # penalized features shrunk to 0 at this lambda
})

test_that("compute_lodo() with covariates: kept in every model and added to the held-out cohort", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  set.seed(1)
  n <- 30
  cohort <- rep(c("A", "B", "C"), each = n)
  y <- ifelse(rep(c(TRUE, FALSE), length.out = 3 * n), "R", "NR")
  X <- data.frame(f1 = rnorm(3 * n) + 2 * (y == "R"), f2 = rnorm(3 * n), sex = sample(c("F", "M"), 3 * n, TRUE))
  X$f2[5] <- NA
  out <- suppressWarnings(compute_lodo(X, target_var = y, positive_class = "R", cohort = cohort, scaling = "none",
                                       covariates = "sex", impute = "median", methods = c("KNN", "LASSO"),
                                       k_folds = 2, n_rep = 1))
  expect_equal(unique(out$Performance$Cohort), c("A", "B", "C"))
  expect_true(all(out$Performance$Test_AUROC[out$Performance$Selected] > 0.7))
  expect_true(all(vapply(out$Models, function(m) "sex_M" %in% colnames(m$Model$trainingData), logical(1))))
})

test_that("survival with covariates, imputation and leave-one-cohort-out: covariates kept and not penalized", {
  skip_on_cran()
  skip_if_not_installed("censored")
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_survival(n = 90)
  X <- d$X
  set.seed(3)
  X$sex <- sample(c("F", "M"), 90, TRUE)
  X$g2[4] <- NA
  cohort <- rep(c("A", "B", "C"), each = 30)
  res <- suppressWarnings(train_models(X, task_type = "survival", time_var = d$time, event_var = d$event,
                                       methods = c("cox_ph_survival", "proportional_hazards_glmnet"),
                                       batch_var = cohort, inner_cv = "leave_one_cohort_out",
                                       covariates = "sex", impute = "median", random_search = 2))
  expect_true("sex_M" %in% colnames(res$Model$trainingData))
  expect_false(anyNA(res$Model$trainingData))
  expect_setequal(unique(res$Model$pred$Resample), c("Out_A", "Out_B", "Out_C"))
  expect_lte(nrow(res$ML_Models$proportional_hazards_glmnet$results), 2)
  expect_length(predict(res, X[1:5, ]), 5)
})

test_that("independent_features skip the fold function and are used as ordinary features", {
  skip_on_cran()
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_classification(n = 100)
  X <- d$X
  set.seed(4)
  X$pdl1 <- X$g1 + rnorm(100, sd = 0.5)
  tr <- 1:70; te <- 71:100
  seen <- character()
  pcs <- fold_features(
    fit = function(x) {
      seen <<- union(seen, colnames(x))
      pca <- stats::prcomp(x)
      list(features = pca$x[, 1:2, drop = FALSE], pca = pca)
    },
    project = function(fitted, x) stats::predict(fitted$pca, as.matrix(x[, rownames(fitted$pca$rotation)]))[, 1:2, drop = FALSE])
  train <- function(...) train_models(X[tr, ], task_type = "classification", target_var = d$y[tr],
                                      positive_class = "R", methods = "LASSO", k_folds = 3, n_rep = 1, ...)

  expect_error(train(independent_features = "pdl1"), "needs `custom_features`")
  expect_error(train(custom_features = pcs, independent_features = "cd8"), "not found")
  expect_error(train(custom_features = pcs, independent_features = "pdl1", covariates = "pdl1"), "both")
  res <- suppressWarnings(train(custom_features = pcs, independent_features = "pdl1"))
  expect_setequal(seen, c("g1", "g2", "g3"))
  expect_setequal(colnames(res$Model$trainingData), c("PC1", "PC2", "pdl1", ".outcome"))
  p <- predict(res, X[te, ])
  expect_length(p, 30)
  pred <- suppressWarnings(compute_prediction(res, X[te, ], d$y[te]))
  expect_equal(pred$Predictions$yes, unname(p))
  expect_error(predict(res, X[te, c("g1", "g2", "g3")]), "Independent features not found")
  # no custom features or covariates in the baselines, and the same in the shuffles
  res_b <- suppressWarnings(train(custom_features = pcs, independent_features = "pdl1", baselines = list(pdl1 = "pdl1")))
  expect_true("pdl1" %in% names(res_b$Baselines))

  # compute_lodo(): set aside in every split, within-cohort scaling by default
  cohort <- rep(c("A", "B", "C"), length.out = 100)
  seen <- character()
  out <- suppressWarnings(compute_lodo(X, target_var = d$y, positive_class = "R", cohort = cohort,
                                       custom_features = pcs, independent_features = "pdl1", methods = "LASSO",
                                       k_folds = 2, n_rep = 1))
  expect_setequal(seen, c("g1", "g2", "g3"))
  expect_true(all(vapply(out$Models, function(m) "pdl1" %in% colnames(m$Model$trainingData), logical(1))))
  expect_equal(unique(out$Performance$Cohort), c("A", "B", "C"))
  expect_error(compute_lodo(X, target_var = d$y, positive_class = "R", cohort = cohort, independent_features = "pdl1"),
               "needs `custom_features`")
})
