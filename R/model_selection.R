# Choice of the model used for prediction among the models trained by train_models(), and the predictions and curves
# of several models on test data or held-out cohorts (added 2026-12-09; survival since pipeML 0.0.3)

#' Use another of the trained models
#'
#' \code{train_models()} selects the model with the best cross-validation performance. Several models often perform
#' similarly, and \code{select_model()} makes another of them (\code{names(res$ML_Models)}) the selected one: it
#' becomes \code{res$Model}, with the function building the features of new samples (custom features, covariates,
#' imputation, scaling) and, if \code{calibrate} or \code{threshold} were used, its own calibration curve and decision
#' threshold, so \code{compute_prediction()}, \code{predict()}, \code{compute_shap_values()} and the other functions
#' use it. With the output of \code{compute_lodo()}, the model is used for every held-out cohort: its
#' predictions become \code{$Predictions}, and \code{$Performance$Selected} marks its rows.
#'
#' @section Choosing a model from its test performance:
#' The performance on test data (or on held-out cohorts) is an unbiased estimate only for a model chosen before
#' looking at it, for example by cross-validation. If the model is chosen because it predicts the test samples best,
#' its test performance is optimistic, as the cross-validation performance of the best of many models is: the test
#' set has then been used for model selection. Report it with the performance of all the models
#' (\code{compute_prediction_models()}), use \code{Chance_pvalue}, which accounts for having compared all the
#' models, and confirm the chosen model on other data. In \code{compute_lodo()}, choose one model for all the cohorts
#' rather than the best model of each cohort.
#'
#' @param x Output of \code{train_models()}, or of \code{compute_lodo()}.
#' @param model Character. Name of the model to use, one of \code{names(res$ML_Models)} (e.g. \code{"RF"}, or \code{"STACK"}
#'   for the stacked ensemble), in any case.
#'
#' @return \code{x}, with \code{model} as the selected model.
#'
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123)
#' res <- train_models(features_train = X, target_var = y, task_type = "classification",
#'                     positive_class = "1", methods = c("LASSO", "CART"), k_folds = 3, n_rep = 1)
#' res_cart <- select_model(res, "CART")
#' res_cart
#' predict(res_cart, X[1:5, ])
#'
#' @export
select_model <- function(x, model) {
  if (inherits(x, "pipeml_fit")) {
    model <- canonical_model_names(model, names(x$ML_Models)) # any case
    if (length(model) != 1 || !model %in% names(x$ML_Models)) {
      stop("`model` must be one of the trained models: ", paste(names(x$ML_Models), collapse = ", "), ".\n")
    }
    x$Model <- model_of(x, model)
    if (!is.null(x$Custom_output_per_model)) x$Custom_output <- x$Custom_output_per_model[[model]]
    attr(x, "selected_model") <- model
    return(x)
  }
  if (is.null(x$Model_predictions)) {
    stop("`x` must be the output of train_models() or of compute_lodo().\n")
  }
  model <- canonical_model_names(model, unique(x$Performance$Model))
  if (length(model) != 1 || !model %in% x$Performance$Model) {
    stop("`model` must be one of the models: ", paste(unique(x$Performance$Model), collapse = ", "), ".\n")
  }
  missing <- names(x$Model_predictions)[vapply(x$Model_predictions, function(p) is.null(p[[model]]), logical(1))]
  if (length(missing) > 0) {
    warning("The model ", model, " was not trained for the held-out cohort(s) ", paste(missing, collapse = ", "), ".",
            call. = FALSE)
  }
  x$Predictions <- lapply(x$Model_predictions, `[[`, model)
  x$Performance$Selected <- x$Performance$Model == model
  if (!is.null(x$Models)) x$Models <- lapply(x$Models, function(res) if (model %in% names(res$ML_Models)) select_model(res, model) else res)
  attr(x, "selected_model") <- model
  x
}

#' One of the trained models, ready for prediction
#'
#' Internal helper of \code{select_model()} and \code{compute_lodo()}: the model \code{name} of \code{res$ML_Models},
#' with what \code{train_models()} adds to the selected model: the function building the features of new samples
#' (with the custom output of this model), with \code{calibrate = TRUE} its calibration curve, and its decision
#' threshold, chosen by the rule given to \code{train_models(threshold = )}.
#'
#' @param res Output of \code{train_models()}.
#' @param name Name of a model of \code{res$ML_Models}.
#'
#' @return The model (a caret \code{train} object for classification).
#'
#' @keywords internal
model_of <- function(res, name) {
  model <- res$ML_Models[[name]]
  test_features <- res$Model[["Test_features"]]
  if (!is.null(test_features)) {
    custom <- if (!is.null(res$Custom_output_per_model)) res$Custom_output_per_model[[name]] else test_features$custom_output
    model <- add_test_features(model, test_features$fun, custom)
  }
  if (isTRUE(attr(res, "calibrate"))) model$Calibration <- fit_calibration(model)
  threshold <- attr(res, "threshold")
  if (!is.null(threshold) && !identical(threshold, 0.5)) model$Threshold <- fit_threshold(model, threshold)
  model
}

#' Predict test samples with several of the trained models
#'
#' Applies each trained model (\code{res$ML_Models}, or those named in \code{models}) to the test samples, as
#' \code{compute_prediction()} does for the selected model, and compares their cross-validation and test
#' performance. A model whose cross-validation performance was close to the selected one may predict new samples as
#' well or better: \code{plot_classification_performance()} or
#' \code{plot_survival_performance()} draw their curves, and \code{select_model()} makes one of them the
#' selected model. See "Choosing a model from its test performance" in \code{?select_model}.
#'
#' @param res Output of \code{train_models()}.
#' @param test_data Data frame or matrix of the test samples (samples in rows, features in columns), as \code{test_data}
#'   of \code{compute_prediction()}: the same kind of table as \code{features_train} (with \code{custom_features},
#'   the input of the fold function, e.g. gene expression, not the features it built).
#' @param target_var Character, factor or numeric vector. Class of each test sample, in the order of the rows of \code{test_data}, with the values used
#'   in \code{train_models()} (classification). The positive class is the one given to \code{train_models()}.
#' @param time_var,event_var Numeric vectors. Survival time and event indicator (1 = event, 0 = censored) of the test samples, in the
#'   order of the rows of \code{test_data} (survival).
#' @param models Character vector. Names of the models to apply (\code{names(res$ML_Models)}, in any case). \code{NULL} (default): all
#'   the trained models.
#'
#' @return A list with:
#' \describe{
#'   \item{\code{Summary}}{Sorted by cross-validation performance (as \code{summary(res)}), one row per model: \code{Model}, \code{Selected} (the model selected in \code{res}), the
#'   cross-validation performance (mean across resamples, as in \code{res$CV_metrics}: \code{CV_AUROC} and
#'   \code{CV_AUPRC}; survival \code{CV_CINDEX}), the test performance with its 95% bootstrap interval
#'   (\code{Test_AUROC}, \code{Test_AUPRC}, each with \code{_lower} and \code{_upper}; survival \code{Test_CINDEX}
#'   and \code{Test_IBS}), \code{Chance_pvalue} (permutation p-value of the test AUROC (C-index) against chance,
#'   adjusted for the number of models compared, max-T), the decision \code{Threshold} with
#'   \code{Test_Sensitivity} and \code{Test_Specificity} at that threshold and their 95% intervals (survival: the
#'   risk-group \code{Threshold}, \code{Test_HR}, the hazard ratio of the high-risk group, with its 95% interval and
#'   \code{Test_Logrank_pvalue}; see \code{compute_prediction()}), \code{N_features} and
#'   \code{Prediction_SD} (SD of the predictions: near 0, the model predicts almost the same value for every sample). The same
#'     columns as \code{compute_lodo()$Performance}.}
#'   \item{\code{Predictions}}{Output of \code{compute_prediction()} for each model.}
#' }
#'
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123)
#' train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
#' res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
#'                     task_type = "classification", positive_class = "1",
#'                     methods = c("LASSO", "CART", "KNN"), k_folds = 3, n_rep = 1)
#' pred_models <- compute_prediction_models(res, X[-train_idx, ], y[-train_idx])
#' pred_models$Summary
#' curves <- plot_classification_performance(pred_models)
#' curves$ROC
#'
#' @export
compute_prediction_models <- function(res, test_data, target_var = NULL, time_var = NULL, event_var = NULL,
                                      models = NULL) {
  if (!inherits(res, "pipeml_fit")) stop("`res` must be the output of train_models().\n")
  survival <- attr(res, "task_type") == "survival"
  cv <- as.data.frame(summary(res)) # models sorted by cross-validation performance
  if (is.null(models)) models <- cv$model
  models <- canonical_model_names(models, names(res$ML_Models)) # any case
  unknown <- setdiff(models, names(res$ML_Models))
  if (length(unknown) > 0) stop("Models not trained: ", paste(unknown, collapse = ", "), ".\n")
  models <- models[order(match(models, cv$model))]
  positive_class <- res$Model$Positive_class # given to train_models()

  predictions <- lapply(stats::setNames(models, models), function(m) {
    utils::capture.output(pred <- evaluate_test_set(select_model(res, m), test_data, target_var = target_var,
                                                    time_var = time_var,
                                                    event_var = event_var))
    pred
  })

  observed <- if (survival) survival::Surv(time_var, event_var) else target_var == positive_class
  # Same columns as compute_lodo()$Performance (without Cohort)
  summary <- prediction_summary(predictions, res, models, selected_model_name(res), observed, n_perm = 1000)
  list(Summary = summary, Predictions = predictions)
}

#' ROC and precision-recall curves of classification predictions
#'
#' Draws the ROC and precision-recall curves of one or several classification models on test data. With a single
#' curve, its pointwise 95% bootstrap confidence band is drawn too; the legend gives the AUROC or AUPRC of each curve
#' with its 95% confidence interval. For survival predictions, use \code{plot_survival_performance()}.
#'
#' @param x Classification output of \code{compute_prediction()} (one model), \code{compute_prediction_models()}
#'   (several models on the same test set) or \code{compute_lodo()} (several held-out cohorts).
#' @param models Character vector. Names of the models to draw (in any case). With the output of \code{compute_prediction_models()}:
#'   \code{NULL} (default) draws all the models, one curve each. With the output of \code{compute_lodo()}: a single
#'   model, drawn in every held-out cohort (one curve per cohort); with \code{cohort}, the models drawn in that
#'   cohort. Not used with the output of \code{compute_prediction()} (one model).
#' @param cohort Character. Only with the output of \code{compute_lodo()}, which predicts every held-out cohort with every model:
#'   the name of one held-out cohort, whose curves are drawn for every model (one curve per model, or the models of
#'   \code{models}). With neither \code{models} nor \code{cohort}, the curves of the selected model in each held-out
#'   cohort are drawn (\code{x$Predictions}).
#' @param output_dir Character. Optional folder where the plots are saved as \code{ROC_curve.pdf} and \code{PRC_curve.pdf}
#'   (created if needed). \code{NULL} (default): nothing is saved; the plots are only returned.
#'
#' @return Invisibly, a list with the ggplot objects \code{ROC} and \code{PRC}.
#'
#' @seealso \code{\link{plot_survival_performance}} for survival predictions.
#'
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123)
#' train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
#' res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
#'                     task_type = "classification", positive_class = "1",
#'                     methods = c("LASSO", "CART"), k_folds = 3, n_rep = 1)
#' pred_models <- compute_prediction_models(res, X[-train_idx, ], y[-train_idx])
#' curves <- plot_classification_performance(pred_models)          # both models
#' curves$PRC
#' curves <- plot_classification_performance(pred_models, models = "CART") # one model, with its confidence band
#' curves$ROC
#'
#' @export
plot_classification_performance <- function(x, models = NULL, cohort = NULL, output_dir = NULL) {
  preds <- prediction_list(x, models, cohort)
  if (!is.null(preds[[1]]$Time_metrics)) {
    stop("`x` holds survival predictions: use plot_survival_performance().\n")
  }

  data <- do.call(rbind, lapply(names(preds), function(name) cbind(as.data.frame(attr(preds[[name]], "metrics")), Curve = name)))
  if (length(preds) == 1) {
    p <- preds[[1]]
    return(get_curves(data = data, color = "Curve", auc_roc = metric_ci(p, "AUROC"), auc_prc = metric_ci(p, "AUPRC"),
                      roc_band = attr(p, "curve_bands")$ROC, prc_band = attr(p, "curve_bands")$PRC, output_dir = output_dir))
  }
  # Several curves: AUROC and AUPRC as vectors named by curve (the LODO mode of get_curves())
  auc <- function(metric) lapply(c(estimate = "estimate", lower = "lower", upper = "upper"),
                                 function(part) vapply(preds, function(p) metric_ci(p, metric)[[part]], numeric(1)))
  get_curves(data = data, color = "Curve", auc_roc = auc("AUROC"), auc_prc = auc("AUPRC"), LODO = TRUE,
             output_dir = output_dir)
}

#' Value and confidence interval of a test metric
#'
#' Internal helper: the row \code{metric} of the \code{Performance} table of a \code{compute_prediction()} output.
#'
#' @param prediction Output of \code{compute_prediction()}.
#' @param metric Name of the metric (e.g. \code{"AUROC"}, \code{"CINDEX"}).
#' @return A list with \code{estimate}, \code{lower} and \code{upper}.
#' @keywords internal
metric_ci <- function(prediction, metric) {
  row <- prediction$Performance[prediction$Performance$Metric == metric, ]
  list(estimate = row$Estimate, lower = row$Lower, upper = row$Upper)
}

#' Predictions to draw
#'
#' Internal helper of \code{plot_classification_performance()} and \code{plot_survival_performance()}: the outputs of
#' \code{compute_prediction()} contained in \code{x}, selected by \code{models} and \code{cohort}.
#'
#' @inheritParams plot_classification_performance
#' @return A named list of outputs of \code{compute_prediction()} (named by model or by cohort).
#' @keywords internal
prediction_list <- function(x, models = NULL, cohort = NULL) {
  if (!is.null(x$Threshold_metrics)) { # compute_prediction()
    preds <- list(Model = x)
  } else if (!is.null(x$Summary)) { # compute_prediction_models()
    preds <- x$Predictions
    if (!is.null(models)) preds <- preds[canonical_model_names(models, names(preds))]
  } else if (!is.null(x$Performance)) { # compute_lodo()
    if (is.null(x$Model_predictions) && (!is.null(models) || !is.null(cohort))) {
      stop("`models` and `cohort` need the output of compute_lodo().\n")
    }
    if (!is.null(cohort)) {
      if (length(cohort) != 1 || !cohort %in% names(x$Model_predictions)) {
        stop("`cohort` must be one of the held-out cohorts: ", paste(names(x$Model_predictions), collapse = ", "), ".\n")
      }
      preds <- x$Model_predictions[[cohort]]
      if (!is.null(models)) preds <- preds[canonical_model_names(models, names(preds))]
    } else if (!is.null(models)) {
      if (length(models) != 1) stop("Give `cohort` to compare several models, or a single model to compare the cohorts.\n")
      preds <- lapply(x$Model_predictions, function(p) p[[canonical_model_names(models, names(p))]])
    } else {
      preds <- x$Predictions
    }
  } else {
    stop("`x` must be the output of compute_prediction(), compute_prediction_models() or compute_lodo().\n")
  }
  preds <- Filter(Negate(is.null), preds)
  if (length(preds) == 0) stop("No predictions to draw: check `models` and `cohort`.\n")
  preds
}

#' Time-dependent AUC of survival predictions
#'
#' Internal helper of \code{plot_survival_performance()}.
#'
#' @param preds Named list of survival outputs of \code{compute_prediction()}.
#' @param output_dir Optional folder where the plot is saved as \code{Time_AUC.pdf}.
#'
#' @return Invisibly, a list with the ggplot object \code{AUC}.
#'
#' @keywords internal
plot_time_auc <- function(preds, output_dir = NULL) {
  data <- do.call(rbind, lapply(names(preds), function(name) cbind(preds[[name]]$Time_metrics, Curve = name)))
  dodge <- ggplot2::position_dodge(width = 0.02 * diff(range(data$Time, 1)))
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = .data$Time, y = .data$AUC, colour = .data$Curve)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", colour = "#52514e") +
    ggplot2::geom_line(position = dodge, linewidth = 0.8) +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = .data$AUC_lower, ymax = .data$AUC_upper), position = dodge) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(title = "Time-dependent AUC", subtitle = "95% bootstrap confidence intervals; dashed line: random prediction",
                  x = "Time", y = "AUC", colour = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = if (length(preds) > 1) "top" else "none",
                   plot.title = ggplot2::element_text(face = "bold"),
                   plot.subtitle = ggplot2::element_text(colour = "#52514e"))
  if (!is.null(output_dir)) {
    grDevices::pdf(output_file(output_dir, "Time_AUC.pdf"), width = 7, height = 5)
    print(plot)
    grDevices::dev.off()
  }
  invisible(list(AUC = plot))
}

#' Threshold, sensitivity and specificity of several predictions
#'
#' Internal helper of \code{compute_prediction_models()} and \code{compute_lodo()} (classification).
#'
#' @param predictions List of outputs of \code{compute_prediction()}.
#' @param prefix Prefix of the sensitivity and specificity columns.
#'
#' @return A data frame with one row per prediction: \code{Threshold}, and the sensitivity and specificity with
#'   their confidence intervals (\code{_lower}, \code{_upper}).
#' @keywords internal
threshold_columns <- function(predictions, prefix = "") {
  value <- function(metric, column) {
    vapply(predictions, function(p) p$Threshold_metrics[[column]][p$Threshold_metrics$Metric == metric], numeric(1))
  }
  out <- data.frame(Threshold = vapply(predictions, function(p) p$Confusion$Threshold, numeric(1)))
  for (metric in c("Sensitivity", "Specificity")) {
    out[[paste0(prefix, metric)]] <- value(metric, "Estimate")
    out[[paste0(prefix, metric, "_lower")]] <- value(metric, "Lower")
    out[[paste0(prefix, metric, "_upper")]] <- value(metric, "Upper")
  }
  out
}

#' Risk groups of several survival predictions
#'
#' Internal helper of \code{compute_prediction_models()} and \code{compute_lodo()} (survival).
#'
#' @param predictions List of outputs of \code{compute_prediction()}.
#' @param prefix Prefix of the hazard ratio and log-rank columns.
#'
#' @return A data frame with one row per prediction: \code{Threshold}, the hazard ratio of the high-risk group with
#'   its confidence interval, and the log-rank p-value.
#' @keywords internal
risk_group_columns <- function(predictions, prefix = "") {
  out <- do.call(rbind, lapply(predictions, function(p) p$Threshold_metrics[c("Threshold", "HR", "HR_lower", "HR_upper", "Logrank_pvalue")]))
  names(out)[-1] <- paste0(prefix, names(out)[-1])
  rownames(out) <- NULL
  out
}

#' Metrics of the selected models over all held-out cohorts
#'
#' Internal helper of \code{compute_lodo()} and \code{select_model()}. Classification: the numbers of true and false
#' positives and negatives of the held-out cohorts (\code{x$Predictions}, each cohort classified with the threshold of
#' the model trained without it) are summed, and the metrics computed from the sums (see \code{threshold_metrics()}).
#' Survival: hazard ratio of the high-risk group over all held-out cohorts (Cox model stratified by cohort, each
#' cohort split into risk groups by its own model) and stratified log-rank test.
#'
#' @param predictions Named list of outputs of \code{compute_prediction()}, one per held-out cohort.
#'
#' @return Classification: the output of \code{threshold_metrics()}, with \code{Threshold} \code{NA} if the cohorts have
#'   different thresholds. Survival: a one-row data frame (\code{N_low}, \code{N_high}, \code{HR}, \code{HR_lower},
#'   \code{HR_upper}, \code{Logrank_pvalue}).
#' @keywords internal
pooled_metrics <- function(predictions) {
  if (!is.null(predictions[[1]]$Time_metrics)) {
    groups <- do.call(rbind, lapply(names(predictions), function(co) {
      cbind(predictions[[co]]$Predictions[c("time", "event", "group")], cohort = co)
    }))
    high <- groups$group == "High risk"
    out <- data.frame(N_low = sum(!high), N_high = sum(high), HR = NA_real_, HR_lower = NA_real_, HR_upper = NA_real_,
                      Logrank_pvalue = NA_real_)
    if (length(unique(high)) < 2) return(out)
    strata <- survival::strata # found by the formulas below
    fit <- tryCatch(suppressWarnings(survival::coxph(survival::Surv(time, event) ~ high + strata(cohort), data = groups)),
                    error = function(e) NULL)
    if (!is.null(fit)) {
      out$HR <- exp(stats::coef(fit)[[1]])
      out[c("HR_lower", "HR_upper")] <- exp(stats::confint(fit))[1, ]
    }
    logrank <- survival::survdiff(survival::Surv(time, event) ~ high + strata(cohort), data = groups)
    out$Logrank_pvalue <- 1 - stats::pchisq(logrank$chisq, df = 1)
    return(out)
  }
  confusion <- do.call(rbind, lapply(predictions, `[[`, "Confusion"))
  thresholds <- unique(confusion$Threshold)
  threshold_metrics(data.frame(Threshold = if (length(thresholds) == 1) thresholds else NA,
                               TP = sum(confusion$TP), FN = sum(confusion$FN), TN = sum(confusion$TN),
                               FP = sum(confusion$FP)))
}

#' Pooled metrics of every model over all held-out cohorts
#'
#' Internal helper of \code{compute_lodo()}: \code{pooled_metrics()} of each model, on its predictions of all the
#' held-out cohorts (\code{x$Model_predictions}), with the name of the model first.
#'
#' @param model_predictions \code{Model_predictions} of \code{compute_lodo()}: one list per cohort, one output of
#'   \code{compute_prediction()} per model.
#'
#' @return A data frame: \code{Model}, then the columns of \code{pooled_metrics()}.
#' @keywords internal
pooled_metrics_by_model <- function(model_predictions) {
  models <- unique(unlist(lapply(model_predictions, names)))
  out <- do.call(rbind, lapply(models, function(m) {
    cbind(Model = m, pooled_metrics(Filter(Negate(is.null), lapply(model_predictions, `[[`, m))))
  }))
  rownames(out) <- NULL
  out
}
