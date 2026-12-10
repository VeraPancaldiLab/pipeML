# Time-dependent AUC, Brier score and integrated Brier score of survival predictions (compute_time_dependent_metrics())

fit_cox <- function(train) {
  ensure_censored()
  wf <- workflows::workflow() %>%
    workflows::add_model(parsnip::proportional_hazards(engine = "survival")) %>%
    workflows::add_formula(survival::Surv(time, event) ~ .)
  parsnip::fit(wf, data = train)
}

lung_split <- function() {
  d <- pipeML::data_example_survival
  d$event <- d$status
  d <- d[, c("age", "sex", "ph.ecog", "ph.karno", "time", "event")]
  list(train = d[1:110, ], test = d[111:nrow(d), ])
}

test_that("compute_time_dependent_metrics(): yardstick values, default times, bootstrap intervals and reference", {
  skip_if_not_installed("censored")
  s <- lung_split()
  fit <- fit_cox(s$train)
  set.seed(1)
  out <- compute_time_dependent_metrics(fit, s$test, s$train, n_boot = 50)
  expect_equal(out$time_metrics$eval_time,
               unname(stats::quantile(s$train$time[s$train$event == 1], c(0.25, 0.5, 0.75))))
  # same values as yardstick on the predictions at those times
  pred <- stats::predict(fit, s$test, type = "survival", eval_time = out$time_metrics$eval_time)
  pred$surv <- survival::Surv(s$test$time, s$test$event)
  pred <- parsnip::.censoring_weights_graf(fit, pred)
  expect_equal(out$time_metrics$auc, yardstick::roc_auc_survival(pred, truth = surv, .pred)$.estimate)
  expect_equal(out$time_metrics$brier, yardstick::brier_survival(pred, truth = surv, .pred)$.estimate)
  expect_true(all(out$time_metrics$auc_lower <= out$time_metrics$auc & out$time_metrics$auc <= out$time_metrics$auc_upper))
  expect_true(out$ibs_lower <= out$ibs && out$ibs <= out$ibs_upper)
  expect_true(out$ibs > 0 && out$ibs < out$ibs_reference + 0.05)
  # given times; the reference (Kaplan-Meier of the training samples) does not depend on the model
  out2 <- compute_time_dependent_metrics(fit, s$test, s$train, eval_times = c(365, 180), n_boot = 10)
  expect_equal(out2$time_metrics$eval_time, c(180, 365))
  expect_equal(compute_time_dependent_metrics(fit_cox(s$train[, c("age", "time", "event")]), s$test, s$train,
                                              eval_times = c(180, 365), n_boot = 10)$ibs_reference,
               out2$ibs_reference)
})

test_that("compute_prediction() (survival) returns the time-dependent metrics", {
  skip_if_not_installed("censored")
  local_temp_wd()
  s <- lung_split()
  model <- list(finalModel = fit_cox(s$train), trainingData = s$train)
  res <- structure(list(Model = model), class = c("pipeml_fit", "list"), task_type = "survival")
  set.seed(1)
  pred <- suppressWarnings(compute_prediction(res, s$test[, 1:4], time_var = s$test$time,
                                              event_var = s$test$event, eval_times = c(180, 365)))
  expect_named(pred, c("Performance", "Predictions", "Threshold_metrics", "Time_metrics"))
  expect_equal(pred$Time_metrics$Time, c(180, 365))
  expect_equal(pred$Performance$Metric, c("CINDEX", "IBS"))
  expect_equal(pred$Performance$Baseline[1], 0.5)
  expect_named(pred$Predictions, c("risk", "group", "time", "event"))
  expect_equal(rownames(pred$Predictions), rownames(s$test))

  # plot_survival_performance(): Kaplan-Meier curves of the groups of compute_prediction() and time-dependent AUC
  plots <- plot_survival_performance(pred, output_dir = "plots")
  expect_s3_class(plots$KM, "km_plot")
  expect_s3_class(plots$AUC, "ggplot")
  expect_true(all(file.exists(file.path("plots", c("Survival_KM.pdf", "Time_AUC.pdf")))))
  expect_s3_class(plot_survival_performance(pred, n_groups = 3)$KM, "km_plot")
  expect_error(plot_classification_performance(pred), "plot_survival_performance")
})
