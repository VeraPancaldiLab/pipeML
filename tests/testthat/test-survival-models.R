# Survival: model choice, grids, mean fold summary, stacking, threshold, leaderboard, all models on the test set,
# select_model() and compute_lodo() (added in pipeML 0.99.0)

surv_models <- c("cox_ph_survival", "proportional_hazards_glmnet")

test_that("select_survival_models() and survival_grid(): chosen models, user grids, random search", {
  expect_equal(pipeML:::select_survival_models(surv_models, NULL), surv_models)
  expect_error(pipeML:::select_survival_models("RF", NULL), "Unknown survival model")
  X <- data.frame(g1 = rnorm(40), g2 = rnorm(40))
  user <- data.frame(penalty = c(0.01, 0.1), mixture = 1)
  expect_equal(pipeML:::survival_grid("proportional_hazards_glmnet", X, v = 3,
                                      tune_grids = list(proportional_hazards_glmnet = user)), user)
  # a user grid is used as it is also with random search
  expect_equal(pipeML:::survival_grid("proportional_hazards_glmnet", X, v = 3, search = "random", tune_length = 7,
                                      tune_grids = list(proportional_hazards_glmnet = user)), user)
  set.seed(1)
  g <- pipeML:::survival_grid("proportional_hazards_glmnet", X, v = 3, search = "random", tune_length = 7)
  expect_equal(nrow(g), 7)
  expect_null(pipeML:::survival_grid("cox_ph_survival", X, v = 3))
})

test_that("survival: mean summary, user grid, stacking, logrank threshold, leaderboard, all models, select_model()", {
  skip_on_cran()
  skip_if_not_installed("censored")
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_survival(n = 100)
  train <- 1:70; test <- 71:100
  grid <- data.frame(penalty = c(0.01, 0.1), mixture = 1)
  set.seed(1)
  res <- suppressWarnings(train_models(d$X[train, ], task_type = "survival", time_var = d$time[train],
                                       event_var = d$event[train], methods = surv_models, k_folds = 3, n_rep = 2,
                                       stacking = TRUE, threshold = "logrank",
                                       tune_grids = list(proportional_hazards_glmnet = grid)))
  expect_s3_class(res, "pipeml_fit")
  expect_setequal(names(res$ML_Models), c(surv_models, "STACK"))
  expect_true(all(c("Mean_CINDEX", "SD_CINDEX") %in% names(res$ML_Models$proportional_hazards_glmnet$results)))
  expect_equal(nrow(res$ML_Models$proportional_hazards_glmnet$results), 2)
  expect_true(all(res$ML_Models$STACK$Stack_weights >= 0))
  expect_true(all(c("Mean_CINDEX", "SD_CINDEX") %in% names(summary(res))))

  # the threshold is a percentile of the final model's risk scores on the training samples
  risk <- predict(res, d$X[train, ])
  expect_true(mean(risk >= res$Model$Threshold) > 0.05 && mean(risk >= res$Model$Threshold) < 0.95)
  pred <- suppressWarnings(compute_prediction(res, d$X[test, ], time_var = d$time[test], event_var = d$event[test],
                                              eval_times = 1))
  expect_equal(pred$Threshold_metrics$Threshold, res$Model$Threshold)
  expect_equal(pred$Threshold_metrics$N_low + pred$Threshold_metrics$N_high, length(test))
  expect_equal(pred$Predictions$group == "High risk", pred$Predictions$risk >= res$Model$Threshold)
  expect_true(pipeML:::metric_ci(pred, "CINDEX")$estimate > 0.5)

  lb <- compute_leaderboard(res)
  expect_equal(lb$Model[1], pipeML:::selected_model_name(res))
  expect_true(all(c("Mean_CINDEX", "SD_CINDEX", "Difference_pvalue", "Chance_pvalue") %in% names(lb)))

  pm <- suppressWarnings(compute_prediction_models(res, d$X[test, ], time_var = d$time[test],
                                                   event_var = d$event[test]))
  expect_setequal(pm$Summary$Model, names(res$ML_Models))
  expect_true(all(pm$Summary$Chance_pvalue > 0 & pm$Summary$Chance_pvalue <= 1))
  plots <- suppressWarnings(plot_survival_performance(pm, models = c("STACK", "cox_ph_survival")))
  expect_named(plots$KM, c("STACK", "cox_ph_survival"))
  expect_setequal(unique(plots$AUC$data$Curve), c("STACK", "cox_ph_survival"))

  stack <- select_model(res, "STACK")
  expect_equal(pipeML:::selected_model_name(stack), "STACK")
  expect_length(predict(stack, d$X[test, ]), length(test))
  shap <- compute_shap_values(stack)
  expect_equal(unname(attr(shap, "baseline") + rowSums(shap)), unname(predict(stack, d$X[train, ])),
               tolerance = 1e-6)
  expect_error(train_models(d$X, task_type = "survival", time_var = d$time, event_var = d$event,
                            threshold = "youden"), "survival")
})

test_that("survival compute_lodo(): one prediction per held-out cohort, all models", {
  skip_on_cran()
  skip_if_not_installed("censored")
  skip_if_not_installed("glmnet")
  local_temp_wd()
  d <- sim_survival(n = 90)
  cohort <- rep(c("A", "B", "C"), each = 30)
  set.seed(1)
  out <- suppressMessages(suppressWarnings(compute_lodo(d$X, time_var = d$time, event_var = d$event, cohort = cohort,
                                                         methods = surv_models, k_folds = 2, n_rep = 1)))
  expect_equal(nrow(out$Performance), 6)
  expect_equal(sum(out$Performance$Selected), 3)
  expect_true(all(c("Test_CINDEX", "Test_CINDEX_lower", "Test_CINDEX_upper", "CV_CINDEX") %in% names(out$Performance)))
  expect_true(all(out$Performance$Chance_pvalue > 0 & out$Performance$Chance_pvalue <= 1))
  expect_true(all(c("HR", "Logrank_pvalue") %in% names(out$Pooled_metrics)))
})
