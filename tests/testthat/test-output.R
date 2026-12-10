# Files written by pipeML (only when asked, since 2026-12-07) and test features built from the raw features

# Fold construction function used below: two features built from the raw ones; `out_dir` (if given) is where the
# fold files are written instead of the relative Results/ (to simulate workers started in another directory)
toy_fold_fun <- function(data, folds, bestune = NULL, scale = 1, out_dir = NULL) {
  build <- function(x) data.frame(f_sum = (x$g1 + x$g2) * scale, f_g3 = x$g3, row.names = rownames(x))
  if (!is.null(bestune)) return(list(cbind(build(data), target = data$target), list(scale = scale), bestune))
  dir <- if (is.null(out_dir)) "Results" else out_dir
  for (nm in names(folds)) {
    tr <- folds[[nm]]; te <- setdiff(seq_len(nrow(data)), tr)
    saveRDS(list(train_data = cbind(build(data[tr, ]), target = data$target[tr]), test_data = build(data[te, ]),
                 rowIndex = te, fold_name = nm, obs_test = data$target[te]),
            file.path(dir, paste0("fold_", nm, ".rds")))
  }
}
# Builds the same features for new samples from their raw features (the custom output holds the scale)
toy_test_fun <- function(custom_output, test_data) {
  data.frame(f_sum = (test_data$g1 + test_data$g2) * custom_output$scale, f_g3 = test_data$g3,
             row.names = rownames(test_data))
}

test_that("nothing is written to the working directory unless plots are asked for, and then in output_dir", {
  skip_on_cran()
  wd <- local_temp_wd()
  d <- sim_classification()

  res <- suppressWarnings(train_models(features_train = d$X, target_var = d$y, task_type = "classification",
                                       positive_class = "R", k_folds = 2, n_rep = 1, methods = c("KNN", "LASSO"),
                                       custom_features = list(build = toy_fold_fun, fixed = list(scale = 2))))
  expect_length(list.files(wd, all.files = TRUE, no.. = TRUE), 0)
  expect_length(unique(res$Model$pred$Resample), 2)

  res <- suppressWarnings(train_models(features_train = d$X, target_var = d$y, task_type = "classification",
                                       positive_class = "R", k_folds = 2, n_rep = 1, methods = c("KNN", "LASSO"),
                                       output_dir = "my_plots"))
  expect_setequal(list.files(wd), "my_plots")
  expect_setequal(list.files("my_plots"), c("AUROC_CV_methods.pdf", "AUPRC_CV_methods.pdf"))
})

test_that("fold files written to Results/ of the working directory are still used, with a warning", {
  skip_on_cran()
  wd <- local_temp_wd()
  dir.create("Results")
  d <- sim_classification()

  # absolute path of the working directory's Results/, as parallel workers started before the call would write
  expect_warning(res <- train_models(features_train = d$X, target_var = d$y, task_type = "classification",
                                     positive_class = "R", k_folds = 2, n_rep = 1, methods = c("KNN", "LASSO"),
                                     custom_features = list(build = toy_fold_fun,
                                                            fixed = list(out_dir = file.path(wd, "Results")))),
                 "fold files to Results/ in the working directory")
  expect_length(unique(res$Model$pred$Resample), 2)
  expect_length(list.files("Results"), 0) # used and removed
})

test_that("custom_features$test: compute_prediction() builds the test features from the raw features", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification()
  train <- 1:60; test <- 61:80

  expect_error(train_models(features_train = d$X, target_var = d$y, task_type = "classification",
                            positive_class = "R", custom_features = list(test = toy_test_fun)), "custom_features\\$build")

  set.seed(1); res <- suppressWarnings(train_models(features_train = d$X[train, ], target_var = d$y[train],
                                       task_type = "classification", positive_class = "R", k_folds = 2, n_rep = 1,
                                       methods = c("KNN", "LASSO"),
                                       custom_features = list(build = toy_fold_fun, test = toy_test_fun,
                                                              fixed = list(scale = 2))))
  expect_identical(res$Model$Test_features$fun, toy_test_fun)
  expect_equal(res$Model$Test_features$custom_output, res$Custom_output)

  # raw features in, same result as building them by hand
  set.seed(2); p_raw <- compute_prediction(res, d$X[test, ], target_var = d$y[test])
  built <- toy_test_fun(res$Custom_output, d$X[test, ])
  res_built <- res
  res_built$Model$Test_features <- NULL # features given already built
  set.seed(2); p_built <- compute_prediction(res_built, built, target_var = d$y[test])
  expect_equal(p_raw$Predictions, p_built$Predictions)
  expect_equal(p_raw$Performance, p_built$Performance)

  # deprecated one-step train_and_predict(), with the raw test features
  coldata <- data.frame(response = d$y, row.names = rownames(d$X))
  set.seed(1); res2 <- suppressWarnings(train_and_predict(features_train = d$X[train, ], features_test = d$X[test, ],
                                             coldata = coldata, task_type = "classification", trait = "response",
                                             positive_class = "R", k_folds = 2, n_rep = 1,
                                             methods = c("KNN", "LASSO"), fold_construction_fun = toy_fold_fun,
                                             fold_construction_args_fixed = list(scale = 2),
                                             test_construction_fun = toy_test_fun))
  # same estimates (the bootstrap intervals use other random numbers)
  expect_equal(lapply(res2$AUC, `[[`, "estimate"),
               list(AUROC = pipeML:::metric_ci(p_raw, "AUROC")$estimate, AUPRC = pipeML:::metric_ci(p_raw, "AUPRC")$estimate))
})

test_that("pipeml_fit methods: print, summary, predict, autoplot", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification()
  train <- 1:60; test <- 61:80
  res <- suppressWarnings(train_models(features_train = d$X[train, ], target_var = d$y[train],
                                       task_type = "classification", positive_class = "R", k_folds = 2, n_rep = 2,
                                       methods = c("KNN", "LASSO"), metric = "AUPRC"))
  expect_s3_class(res, "pipeml_fit")
  expect_true(identical(res$ML_Models[[selected_model_name(res)]], res$Model))
  out <- capture.output(print(res))
  expect_match(out[2], paste("Selected model:", selected_model_name(res)))
  expect_match(out[3], "Cross-validation AUPRC \\(mean over 4 resamples\\)")
  expect_equal(summary(res), as.data.frame(res$CV_metrics))

  p <- predict(res, d$X[test, ])
  expect_equal(unname(p), predict(res$Model, d$X[test, ], type = "prob")$yes)
  expect_equal(names(p), rownames(d$X)[test])
  expect_error(compute_prediction(res$Model, d$X[test, ], target_var = d$y[test]), "output of train_models")
  expect_s3_class(ggplot2::autoplot(res), "ggplot")
  expect_s3_class(ggplot2::autoplot(res, metric = "AUROC"), "ggplot")

  # with test_construction_fun: predict() builds the features; compute_leaderboard() finds the selected model
  res2 <- suppressWarnings(train_models(features_train = d$X[train, ], target_var = d$y[train],
                                        task_type = "classification", positive_class = "R", k_folds = 2, n_rep = 1,
                                        methods = c("KNN", "LASSO"),
                                        custom_features = list(build = toy_fold_fun, test = toy_test_fun,
                                                               fixed = list(scale = 2))))
  expect_equal(unname(predict(res2, d$X[test, ])),
               predict(res2$Model, toy_test_fun(res2$Custom_output, d$X[test, ]), type = "prob")$yes)
  lb <- compute_leaderboard(res2)
  expect_equal(sum(is.na(lb$Difference_pvalue)), 1) # the selected model only
})
