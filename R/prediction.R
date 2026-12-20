#' Compute Prediction Metrics for a Trained Machine Learning Model
#'
#' Applies a trained model to a test set and evaluates it. For classification, it computes AUROC and AUPRC
#' with bootstrap confidence intervals, and Accuracy, Sensitivity, Specificity, Precision, Recall, F1 score and
#' MCC at each probability threshold. For survival, it predicts risk scores and computes the C-index, the
#' time-dependent AUC and Brier scores, and compares the low-risk and high-risk groups.
#'
#' @param model The output of \code{train_models()} (e.g. \code{res}). The task (classification or survival), the
#'   positive class and the decision threshold are taken from it.
#' @param test_data Data frame or matrix of the test samples (samples in rows, features in columns): the same kind of
#'   table as \code{features_train} of \code{train_models()}, with the same columns; other columns are ignored. With
#'   \code{custom_features} (e.g. \code{prepare_pca_folds()}), give the table the fold function received at training
#'   (e.g. the gene expression of the test samples), not the features it built (e.g. the principal components):
#'   \code{compute_prediction()} builds them with what was learned on the training samples. If
#'   \code{custom_features} has no \code{test} function, give the built features instead.
#' @param target_var Character, factor or numeric vector of true labels for the test set, in the order of the rows of \code{test_data}, with the
#'   values used in \code{train_models()} (classification): without missing values, and with samples of both the
#'   positive class (given to \code{train_models()}) and the other classes.
#' @param time_var Numeric vector of survival/follow-up times of the test samples, in the order of the rows of
#'   \code{test_data} (survival).
#' @param event_var Numeric vector of 0/1 event indicators of the test samples (1 = event, 0 = censored; survival).
#' @param eval_times Numeric vector of follow-up times (survival only, in the unit of \code{time_var}) at which the
#'   time-dependent AUC and Brier score are computed. \code{NULL} (default): the 25th, 50th and 75th percentiles of
#'   the event times of the training samples. The integrated Brier score is computed from 0 to the largest time.
#' @param output_dir Character. Optional folder where the plots are saved (created if needed): ROC and precision-recall curves
#'   for classification, Kaplan-Meier curves of the risk groups for survival. \code{NULL} (default): nothing is saved.
#'
#' @return A list with the same elements for classification and survival (and one more for each):
#' \describe{
#'   \item{\code{Performance}}{Data frame with one row per metric: \code{Metric}, its value on the test samples
#'     (\code{Estimate}), its 95% bootstrap confidence interval (\code{Lower}, \code{Upper}) and \code{Baseline}, the
#'     value of a model without information. Classification: \code{AUROC}, \code{AUPRC} (the higher, the better),
#'     \code{Brier} and \code{LogLoss} (the lower, the better: they measure how close the probabilities are to the
#'     observed classes); the baseline model gives every sample the proportion of positives of the test samples (AUROC
#'     0.5, AUPRC = that proportion). Survival: \code{CINDEX} (C-index, the higher, the better; baseline 0.5) and
#'     \code{IBS} (integrated Brier score of the predicted survival probabilities, from 0 to the largest of
#'     \code{eval_times}; the lower, the better); the baseline model gives every sample the Kaplan-Meier curve of the
#'     training samples. A useful model beats its baseline. \code{Chance_pvalue} is the one-sided p-value of the model
#'     being no better than its baseline (below 0.05: better than the baseline). AUROC, AUPRC and C-index: the outcomes
#'     of the test samples are shuffled 1000 times (the predictions are kept), which gives on average the baseline,
#'     and the p-value is the share of shuffles at least as good as the observed value. Brier, LogLoss and IBS:
#'     shuffled outcomes would score worse than the baseline, so the p-value comes from the 1000 bootstrap resamples
#'     of the interval: the share of resamples where the model is not better than the baseline (IBS: paired with the
#'     baseline on the same resamples). These p-values are those of one model; with several models
#'     (\code{compute_prediction_models()}, \code{compute_lodo()}), their \code{Chance_pvalue} also accounts for the
#'     number of models compared.}
#'   \item{\code{Predictions}}{Data frame with one row per test sample (in the order of \code{test_data}).
#'     Classification: the probability of each class (\code{no}, \code{yes}), the predicted class at the model's
#'     threshold (\code{group}) and the observed class (\code{observed}). Survival: the risk score (\code{risk}: a
#'     higher value means the event is expected sooner; its scale depends on the model, see "Survival risk score" in
#'     \code{?train_models}), the risk group at the model's threshold (\code{group}: \code{"Low risk"} or
#'     \code{"High risk"}) and the observed \code{time} and \code{event}.}
#'   \item{\code{Threshold_metrics}}{Performance at the model's decision threshold (see
#'     \code{train_models(threshold = )}). Classification: the \code{Threshold} (0.5 by default; a sample with a
#'     probability of at least the threshold is predicted positive), and the sensitivity, specificity, positive and
#'     negative predictive values (PPV, NPV), balanced accuracy, F1 score and Matthews correlation coefficient (MCC),
#'     one per row (\code{Metric}, \code{Estimate}), with their 95% bootstrap confidence intervals (\code{Lower},
#'     \code{Upper}). Survival: the \code{Threshold} separating the high-risk samples (risk score of at least the
#'     threshold, the median risk score of the training samples by default) from the low-risk ones,
#'     their numbers (\code{N_low}, \code{N_high}), the hazard ratio of the high-risk group (\code{HR}, Cox model)
#'     with its 95% confidence interval and the log-rank p-value (\code{Logrank_pvalue}).}
#'   \item{\code{Confusion}}{Classification only: the \code{Threshold} and the numbers of true positives
#'     (\code{TP}), false negatives (\code{FN}), true negatives (\code{TN}) and false positives (\code{FP}).}
#'   \item{\code{Time_metrics}}{Survival only: at each time of \code{eval_times} (\code{Time}), the time-dependent
#'     AUC (\code{AUC}: samples with an event by that time against those still event-free; 0.5 is random) and the
#'     Brier score of the predicted survival probabilities (\code{Brier}: 0 is perfect), with their 95% bootstrap
#'     confidence intervals (\code{_lower}, \code{_upper}).}
#'   \item{\code{Baseline_comparison}}{Only for models trained with \code{train_models(baselines = )}: one row for
#'     the main model (\code{Model = "Main"}) and one per baseline, with the model selected for each
#'     (\code{Selected_model}), the test AUROC (survival: C-index) with its 95% bootstrap interval (\code{Estimate},
#'     \code{Lower}, \code{Upper}), and the difference between the main model and the baseline (\code{Difference}:
#'     positive when the main model is better), with its 95% interval (\code{Difference_lower},
#'     \code{Difference_upper}) and two-sided p-value (\code{Difference_pvalue}, twice the share of resamples on the
#'     other side of 0). All come from the same 1000 bootstrap resamples of the test samples for all the models
#'     (paired), stratified by class (survival: by event), drawn after the other results. The test data must contain
#'     the variables of the baselines. Draw it with \code{plot_baselines()}.}
#'   \item{\code{Label_shuffle}}{Only for models trained with \code{train_models(shuffle_labels = TRUE)}: the
#'     \code{Summary} and \code{Null_distribution} of \code{train_models()}, with the test AUROC (survival:
#'     C-index) of the model selected in each shuffle (\code{Test_AUROC}, \code{Test_CINDEX}) and its p-value. Draw
#'     it with \code{plot_baselines()}.}
#' }
#' For classification, the points of the ROC and precision-recall curves (attribute \code{"metrics"}) and their 95%
#' bootstrap bands (attribute \code{"curve_bands"}) are kept for \code{plot_classification_performance()}.
#'
#' @details
#' Confidence intervals of AUROC and AUPRC come from 1000 bootstrap resamples of the test samples, stratified by
#' class (positives and negatives resampled separately, so every resample has both), and the confidence interval
#' of the C-index from 1000 bootstrap resamples stratified by event. The resamples are drawn from the random numbers
#' of the session: call \code{set.seed()} before this function for reproducible intervals.
#'
#' The decision threshold is the one stored in the model by \code{train_models(threshold = )}, chosen on its
#' out-of-fold predictions (0.5 by default). Sensitivity and specificity at that threshold are bootstrapped by
#' resampling the positives and the negatives separately, as AUROC. A warning is given when the predicted
#' probabilities are nearly constant (SD below 0.05): the AUROC is then unstable.
#'
#' The chance level answers whether the test AUROC (C-index) could be reached without any signal: the outcomes of
#' the test samples are shuffled and the metric of the same predictions recomputed. With few test samples, a high
#' AUROC can be reached by chance. The shuffles are drawn after the bootstrap
#' resamples, from the random numbers of the session.
#'
#' Survival models can predict a linear predictor, a survival time or a survival probability. The modelling
#' library returns all three so that higher values mean longer survival (also the linear predictor of Cox
#' models); they are reversed, so that higher predictions always mean higher risk.
#'
#' @seealso \code{\link{plot_classification_performance}} (ROC and precision-recall curves),
#'   \code{\link{plot_survival_performance}} (Kaplan-Meier curves and time-dependent AUC)
#'
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123) # folds and random models are drawn from the random numbers of the session
#' train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
#' # One model and few folds, so that the example runs in seconds (by default, 16 models are compared)
#' res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
#'                     task_type = "classification", positive_class = "1",
#'                     methods = "LASSO", k_folds = 3, n_rep = 1)
#' pred <- compute_prediction(model = res,
#'                            test_data = X[-train_idx, ],
#'                            target_var = y[-train_idx])
#' pred$Performance
#' plot_classification_performance(pred)
#'
#' @import caret
#' @import dplyr
#' @import ggplot2
#' @import grDevices
#' @export
compute_prediction = function(model, test_data, target_var = NULL, time_var = NULL, event_var = NULL,
                              eval_times = NULL, output_dir = NULL){
  out <- evaluate_test_set(model, test_data, target_var = target_var, time_var = time_var, event_var = event_var,
                           eval_times = eval_times, output_dir = output_dir, n_perm = 1000)
  # Baselines (train_models(baselines = )): drawn last, so the other results are the same as without them
  if (!is.null(model$Baselines)) {
    out$Baseline_comparison <- compare_baselines(model, prediction_scores(out), test_data, target_var, time_var, event_var)
    attr(out$Baseline_comparison, "boot") <- NULL
  }
  # Models trained on shuffled labels (train_models(shuffle_labels = TRUE)): their test AUROC (C-index)
  if (!is.null(model$Label_shuffle)) {
    out$Label_shuffle <- shuffle_test(model$Label_shuffle, prediction_scores(out), test_data, target_var, time_var,
                                      event_var, model$Model$Positive_class)
  }
  out
}

#' Evaluate the selected model on test samples
#'
#' Body of \code{compute_prediction()}, with the number of permutations of its chance level.
#'
#' @inheritParams compute_prediction
#' @param n_perm Number of permutations for the chance level of the test AUROC (C-index). \code{0}: no chance level
#'   (used by \code{compute_lodo()} and \code{compute_prediction_models()}, which compute it for all the models
#'   together).
#' @return See \code{compute_prediction()}.
#' @keywords internal
evaluate_test_set = function(model, test_data, target_var = NULL, time_var = NULL, event_var = NULL,
                             eval_times = NULL, output_dir = NULL, n_perm = 1000){
  check_sample_vectors(test_data, target_var = target_var, time_var = time_var, event_var = event_var,
                       data_name = "`test_data`")

  # The output of train_models() (pipeml_fit): the selected model and its task
  if (!inherits(model, "pipeml_fit")) stop("`model` must be the output of train_models() (e.g. res).\n")
  test_data <- drop_columns(test_data, attr(model, "baseline_columns")) # variables of the baselines only
  fit <- unwrap_pipeml_fit(model)
  model <- fit$model
  task_type <- fit$task_type

  # Features of the test samples built from their raw features, with what was learned on the training samples
  if (!is.null(model[["Test_features"]])) {
    cat("Building the features of the test samples with what was learned on the training samples...\n")
    test_data <- model$Test_features$fun(model$Test_features$custom_output, test_data)
  }

  # Sanitize test_data column names to match caret's internal make.names() conversion applied during training
  test_data <- as.data.frame(test_data)
  colnames(test_data) <- make.names(colnames(test_data))

  # --------------------------------------
  # Classification task
  # --------------------------------------
  if(task_type == "classification"){
    positive_class <- model$Positive_class # given to train_models()
    if (is.null(target_var)) stop("`target_var` must be provided for classification.\n")
    if (anyNA(target_var)) {
      stop("`target_var` contains missing values (NA). Remove those samples from `test_data` and `target_var`.\n")
    }
    if (!positive_class %in% target_var || all(target_var == positive_class)) {
      stop("`target_var` must contain test samples with and without the positive class ('", positive_class,
           "') to calculate AUROC and AUPRC. Values found: ", paste(unique(target_var), collapse = ", "), ".\n")
    }
    target = as.factor(ifelse(target_var == positive_class, 'yes', 'no'))
    target <- factor(target, levels = c("no", "yes"))  # Order (just in case) to ensure positive class is not well defined

    cat("Predicting target variable using provided ML model.................................................\n")

    test_data = test_data[,colnames(test_data)%in%model[["coefnames"]], drop = FALSE] #Only use features defined in the model
    features <- colnames(test_data)
    method = model$method
    are_equal = dplyr::setequal(model[["coefnames"]], features)
    if(are_equal == FALSE){
      stop("Testing set does not count with the same features as model")
    }
    #Predict target variable
    predict <- data.frame(stats::predict(model, test_data, type = "prob"))
    check_constant_predictions(predict$yes) # warning if the predictions are near-constant

    # Platt scaling (train_models(calibrate = TRUE)): calibrated probabilities, same ranking of the samples
    if (!is.null(model$Calibration)) {
      predict$yes <- calibrate_probability(predict$yes, model$Calibration)
      predict$no <- 1 - predict$yes
    }

    #Get metrics
    sens_spec = get_sensitivity_specificity(predict, target, method)

    auroc <- list(
      estimate = calculate_auroc(sens_spec$fpr, sens_spec$Sensitivity),
      lower    = NA,
      upper    = NA
    )

    auprc <- list(
      estimate = calculate_auprc(sens_spec$Recall, sens_spec$Precision),
      lower    = NA,
      upper    = NA
    )

    #Bootstrap confidence intervals
    boot_auc <- bootstrap_auc(
      predict = predict,
      target = target,
      method = method,
      B = 1000
    )

    auroc$lower <- boot_auc$AUROC$lower
    auroc$upper <- boot_auc$AUROC$upper

    auprc$lower <- boot_auc$AUPRC$lower
    auprc$upper <- boot_auc$AUPRC$upper

    # Metrics at the decision threshold chosen on the out-of-fold predictions (train_models(threshold = ))
    threshold <- if (is.null(model$Threshold)) 0.5 else model$Threshold
    positive <- predict$yes >= threshold
    confusion <- data.frame(Threshold = threshold, TP = sum(positive & target == "yes"),
                            FN = sum(!positive & target == "yes"), TN = sum(!positive & target == "no"),
                            FP = sum(positive & target == "no"))

    if (!is.null(output_dir)) {
      # Plot ROC and PRC
      get_curves(data = sens_spec,
                 color = "model",
                 auc_roc = auroc,
                 auc_prc = auprc,
                 roc_band = boot_auc$ROC_band,
                 prc_band = boot_auc$PRC_band,
                 output_dir = output_dir)
    }

    # Same layout as for survival: Performance, Predictions, Threshold_metrics
    scores <- calculate_scores(target, predict$yes, threshold)
    threshold_table <- threshold_metrics(confusion)
    boot_scores <- bootstrap_scores(target == "yes", predict$yes) # drawn after the other bootstraps
    prevalence <- mean(target == "yes")
    performance <- data.frame(
      Metric = c("AUROC", "AUPRC", "Brier", "LogLoss"),
      Estimate = c(auroc$estimate, auprc$estimate, scores$Brier, scores$LogLoss),
      Lower = c(auroc$lower, auprc$lower, boot_scores["Brier", "Lower"], boot_scores["LogLoss", "Lower"]),
      Upper = c(auroc$upper, auprc$upper, boot_scores["Brier", "Upper"], boot_scores["LogLoss", "Upper"]),
      # A model without information: every sample gets the proportion of positives of the test samples
      Baseline = c(0.5, prevalence, prevalence * (1 - prevalence),
                   -(prevalence * log(prevalence) + (1 - prevalence) * log(1 - prevalence))),
      row.names = NULL)
    predictions <- data.frame(no = predict$no, yes = predict$yes,
                              group = factor(ifelse(positive, "yes", "no"), levels = c("no", "yes")),
                              observed = factor(target, levels = c("no", "yes")), row.names = rownames(test_data))
    out <- list(Performance = performance, Predictions = predictions, Threshold_metrics = threshold_table,
                Confusion = confusion)
    # Points of the curves and their bootstrap bands, only for plot_classification_performance()
    attr(out, "metrics") <- sens_spec
    attr(out, "curve_bands") <- list(ROC = boot_auc$ROC_band, PRC = boot_auc$PRC_band)
    # p-value against the baseline of every metric: AUROC and AUPRC by shuffling the labels (drawn last, so the
    # bootstrap intervals above are unchanged); Brier and LogLoss from their bootstrap (shuffled labels would score
    # worse than the baseline, which gives every sample the proportion of positives)
    out$Performance$Chance_pvalue <- c(NA_real_, NA_real_, boot_scores["Brier", "Pvalue"], boot_scores["LogLoss", "Pvalue"])
    if (n_perm > 0) out$Performance$Chance_pvalue[1:2] <- chance_classification(predict$yes, target == "yes", n_perm)

    cat("\nPrediction finished!.................................................\n")

    return(out)
  }

  # --------------------------------------
  # Survival task
  # --------------------------------------
  if(task_type == "survival"){
    if(is.null(time_var) | is.null(event_var)) stop("time_var and event_var must be provided for survival")

    cat("Predicting survival outcomes using provided ML model...\n")

    # Predict survival using pre-trained model
    samples <- rownames(test_data)
    test_data = test_data %>%
      dplyr::mutate("event" = event_var,
                    "time" = time_var)

    evaluation = predict_and_evaluate_survival(model$finalModel, test_data, "time", "event")
    # Time-dependent AUC, Brier score and integrated Brier score of the predicted survival probabilities
    time_dependent <- compute_time_dependent_metrics(model$finalModel, test_data, model$trainingData, eval_times)

    # Low-risk and high-risk groups: threshold of the model (train_models(threshold = )), or median risk score
    risk <- as.numeric(evaluation$preds$.pred)
    threshold <- if (is.null(model$Threshold)) stats::median(risk) else model$Threshold
    high <- risk >= threshold

    # Same layout as for classification: Performance, Predictions, Threshold_metrics
    tm <- time_dependent$time_metrics
    prediction <- list(
      Performance = data.frame(Metric = c("CINDEX", "IBS"),
                               Estimate = c(evaluation$c_index, time_dependent$ibs),
                               Lower = c(evaluation$c_index_lower, time_dependent$ibs_lower),
                               Upper = c(evaluation$c_index_upper, time_dependent$ibs_upper),
                               # A model without information: random ranking, and the Kaplan-Meier curve of the
                               # training samples for every sample
                               Baseline = c(0.5, time_dependent$ibs_reference), row.names = NULL),
      Predictions = data.frame(risk = risk,
                               group = factor(ifelse(high, "High risk", "Low risk"), levels = c("Low risk", "High risk")),
                               time = time_var, event = event_var, row.names = samples),
      Threshold_metrics = risk_group_metrics(time_var, event_var, high, threshold),
      Time_metrics = data.frame(Time = tm$eval_time, AUC = tm$auc, AUC_lower = tm$auc_lower, AUC_upper = tm$auc_upper,
                                Brier = tm$brier, Brier_lower = tm$brier_lower, Brier_upper = tm$brier_upper))

    # Kaplan-Meier plot
    if (!is.null(output_dir)) {
      if (length(unique(high)) == 2) {
        plot_km_risk_groups(prediction = prediction, threshold = threshold, output_dir = output_dir)
      } else {
        message("No Kaplan-Meier plot: all test samples are in the same risk group.")
      }
    }

    # p-value against the baseline: C-index by shuffling the outcomes; IBS from its paired bootstrap with the
    # Kaplan-Meier baseline
    prediction$Performance$Chance_pvalue <- c(NA_real_, time_dependent$ibs_pvalue)
    if (n_perm > 0) {
      prediction$Performance$Chance_pvalue[1] <- chance_survival(risk, survival::Surv(time_var, event_var), n_perm)
    }

    cat("\nPrediction finished!.................................................\n")

    return(prediction)
  }

}

#' Permutation p-values of the ranking metrics of one model
#'
#' Internal helpers of \code{compute_prediction()}: the outcomes of the test samples are shuffled \code{n_perm}
#' times (the predictions are kept) and the AUROC and AUPRC (survival: C-index) are recomputed. The p-value of a
#' metric is the share of shuffles at least as good as the observed value, \code{(1 + #null >= observed) / (n_perm +
#' 1)}. The same shuffles are used for both metrics. Shuffling gives on average the baseline of these metrics (0.5,
#' or the proportion of positives); the Brier score, log-loss and IBS are compared with their baseline by bootstrap
#' instead (\code{bootstrap_scores()}, \code{compute_time_dependent_metrics()}).
#'
#' @param yes,positive Probability of the positive class and observed outcome (\code{TRUE} = positive).
#' @param risk,surv Risk score and \code{survival::Surv} outcome of the test samples.
#' @param n_perm Number of shuffles.
#' @param observed,null,lower_better Observed values, matrix of the values of the shuffles (one row per metric) and
#'   direction of each metric.
#'
#' @return Numeric vector of p-values, in the order of the rows of \code{Performance}.
#' @keywords internal
chance_classification <- function(yes, positive, n_perm) {
  # AUPRC as calculate_auc_prc_resample() (samples sorted by decreasing probability, tied samples entering the curve
  # together, curve starting at recall 0), vectorised: the order of the samples is the same in every shuffle
  o <- order(-yes)
  last <- stats::ave(seq_along(o), yes[o], FUN = max) # last sample of each group of tied probabilities
  auprc <- function(y) {
    z <- y[o]
    tp <- cumsum(z)[last]
    fp <- cumsum(!z)[last]
    precision <- c(NA, tp / (tp + fp))
    precision[1] <- precision[2]
    sum((precision[-1] + precision[-length(precision)]) / 2 * diff(c(0, tp / sum(z))))
  }
  value <- function(y) c(AUROC = auroc_rank(yes, y), AUPRC = auprc(y))
  perms <- vapply(seq_len(n_perm), function(b) sample.int(length(positive)), integer(length(positive)))
  null <- apply(perms, 2, function(i) value(positive[i]))
  chance_pvalues(value(positive), null, lower_better = c(FALSE, FALSE))
}

#' @rdname chance_classification
#' @keywords internal
chance_survival <- function(risk, surv, n_perm) {
  cindex <- function(y) survival::concordancefit(y, risk, reverse = TRUE)$concordance
  perms <- vapply(seq_len(n_perm), function(b) sample.int(nrow(surv)), integer(nrow(surv)))
  null <- rbind(apply(perms, 2, function(i) cindex(surv[i])))
  chance_pvalues(cindex(surv), null, lower_better = FALSE)
}

#' @rdname chance_classification
#' @keywords internal
chance_pvalues <- function(observed, null, lower_better) {
  vapply(seq_along(observed), function(k) {
    x <- null[k, ]
    (1 + sum(if (lower_better[k]) x <= observed[k] else x >= observed[k], na.rm = TRUE)) / (ncol(null) + 1)
  }, numeric(1))
}

#' Get performance curves
#'
#' This function generates and saves the Receiver Operating Characteristic (ROC) curve
#' and Precision-Recall curve based on the provided metrics. It also includes the AUC values
#' for both curves in the plot legends.
#'
#' @param data A data frame containing the prediction metrics at each threshold, as returned in
#'   the attribute \code{"metrics"} of \code{compute_prediction()} (sorted by decreasing predicted probability within each curve).
#' @param spec The name of the column containing the specificity values.
#' @param sens The name of the column containing the sensitivity values.
#' @param reca The name of the column containing the recall values.
#' @param prec The name of the column containing the precision values.
#' @param color The name of the column that identifies each curve (e.g. \code{"model"} for the output of
#'        \code{compute_prediction()}, or the column with the cohort names). Each value will have a
#'        corresponding color in the plot. Several curves (several values in this column) are only supported
#'        with \code{LODO = TRUE}.
#' @param auc_roc A list with elements \code{estimate}, \code{lower} and \code{upper}
#'   giving the AUROC and its confidence interval, as returned in
#'   \code{compute_prediction()$Performance}. When \code{LODO = TRUE}, each element is a
#'   vector with one value per cohort, named to match the values of the \code{color} column.
#' @param auc_prc Same structure as \code{auc_roc}, for the AUPRC
#'   (\code{compute_prediction()$Performance}).
#' @param LODO Logical. If TRUE, the function assumes the data contains stacked predictions from
#'   multiple cohorts and assigns AUROC/AUPRC per cohort (default = FALSE). \code{auc_roc} and \code{auc_prc}
#'   must then hold named vectors, with the names of the cohorts.
#' @param roc_band Optional data frame with columns \code{fpr}, \code{lower}, \code{upper}
#'   (as in \code{attr(compute_prediction(), "curve_bands")$ROC}). If supplied and \code{LODO = FALSE},
#'   it is drawn as a shaded pointwise confidence band around the ROC curve.
#' @param prc_band Optional data frame with columns \code{recall}, \code{lower}, \code{upper}
#'   (as in \code{attr(compute_prediction(), "curve_bands")$PRC}), drawn around the precision-recall
#'   curve in the same way.
#' @param output_dir Optional folder where the two plots are saved as \code{ROC_curve.pdf} and \code{PRC_curve.pdf}
#'   (created if needed). \code{NULL} (default): nothing is saved.
#'
#'
#' @return Invisibly, a list with the two ggplot objects, \code{ROC} and \code{PRC}. Draw the curves of the output
#'   of \code{compute_prediction()} or \code{compute_prediction_models()} with \code{plot_classification_performance()}.
#'
#' @details
#' The ROC curve is drawn from the point (0, 0), and the precision-recall curve from recall 0 with the precision of
#' its first point, which are the starting points used to calculate AUROC and AUPRC.
#'
#' @keywords internal
get_curves = function(data, spec = "Specificity", sens = "Sensitivity", reca = "Recall", prec = "Precision", color, auc_roc, auc_prc, LODO = FALSE,
                      roc_band = NULL, prc_band = NULL, output_dir = NULL){

  data <- as.data.frame(data) # a tibble returns a table, not a vector, with data[, column]

  curves <- unique(as.character(data[,color]))
  if (LODO) {
    if (!all(curves %in% names(auc_roc$estimate)) || !all(curves %in% names(auc_prc$estimate))) {
      stop("With `LODO = TRUE`, the elements of `auc_roc` and `auc_prc` must be vectors named with the values of the column '",
           color, "' (", paste(curves, collapse = ", "), ").\n")
    }
  } else if (length(curves) > 1) {
    stop("`data` contains several curves (", length(curves), " values in the column '", color, "'). Use `LODO = TRUE` and give ",
         "`auc_roc` and `auc_prc` as vectors named with these values.\n")
  }

  # Colors: the "Set1" palette has 9 colors
  if (length(curves) <= 9) {
    color_scale <- scale_color_brewer(palette = "Set1")
    fill_scale <- scale_fill_brewer(palette = "Set1")
  } else {
    color_scale <- scale_color_manual(values = grDevices::hcl.colors(length(curves), "Dark 3"))
    fill_scale <- scale_fill_manual(values = grDevices::hcl.colors(length(curves), "Dark 3"))
  }

  data = data %>%
    dplyr::mutate(specificity = data[,spec],
                  sensitivity = data[,sens],
                  recall = data[,reca],
                  precision = data[,prec],
                  color = data[,color])

  # ---------------------------------------------------------------------------
  # Repeat AUROC / AUPRC per row
  # If LODO = TRUE, we assume data has multiple cohorts stacked
  # If LODO = FALSE, single AUROC/AUPRC for the whole dataset
  # ---------------------------------------------------------------------------
  if (LODO) {
    # AUROC
    auc_roc_df <- tibble::tibble(
      cohort = names(auc_roc$estimate),
      auc_mean  = unname(auc_roc$estimate),
      auc_lower = unname(auc_roc$lower),
      auc_upper = unname(auc_roc$upper)
    )

    # AUPRC
    auc_prc_df <- tibble::tibble(
      cohort = names(auc_prc$estimate),
      auprc_mean  = unname(auc_prc$estimate),
      auprc_lower = unname(auc_prc$lower),
      auprc_upper = unname(auc_prc$upper)
    )

    data <- data %>%
      dplyr::left_join(auc_roc_df, by = c(color = "cohort")) %>%
      dplyr::left_join(auc_prc_df, by = c(color = "cohort"))

  } else {
    data$auc_mean  <- rep(auc_roc$estimate, nrow(data))
    data$auc_lower <- rep(auc_roc$lower, nrow(data))
    data$auc_upper <- rep(auc_roc$upper, nrow(data))

    data$auprc_mean  <- rep(auc_prc$estimate, nrow(data))
    data$auprc_lower <- rep(auc_prc$lower, nrow(data))
    data$auprc_upper <- rep(auc_prc$upper, nrow(data))
  }

  ## ---- ROC Curve ----
  data$color_label_roc <- paste0(data$color,
                             "\n(AUC-ROC = ", round(data$auc_mean, 2),
                             " [", round(data$auc_lower, 2), "-", round(data$auc_upper, 2), "])")

  # Each curve starts at (0, 0), as in calculate_auroc()
  roc_start <- data[!duplicated(data$color), , drop = FALSE]
  roc_start$specificity <- 1
  roc_start$sensitivity <- 0

  roc <- ggplot(rbind(roc_start, data), aes(x = 1 - specificity, y = sensitivity, color = color_label_roc))

  if(!LODO && !is.null(roc_band)){ ## Pointwise CI band, drawn under the curve
    roc_band$color_label_roc <- data$color_label_roc[1]
    roc <- roc +
      geom_ribbon(data = roc_band,
                  aes(x = .data$fpr, ymin = .data$lower, ymax = .data$upper, fill = .data$color_label_roc),
                  inherit.aes = FALSE, alpha = 0.2, color = NA)
  }

  roc <- roc +
    geom_line(linewidth = 1.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey") +
    color_scale +
    fill_scale +
    labs(title = "ROC Curve", x = "1 - Specificity", y = "Sensitivity") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    guides(color = guide_legend(ncol = min(length(curves), 3))) + # at most 3 legend entries per row, so they fit in the page
    theme_minimal(base_size = 14) +
    theme(legend.title = element_blank(),
          legend.position = "bottom",
          axis.title = element_text(face = "bold"))

  ## ---- PRC Curve ----
  data$color_label_prc <- paste0(data$color,
                                 "\n(AUC-PRC = ", round(data$auprc_mean, 2),
                                 " [", round(data$auprc_lower, 2), "-", round(data$auprc_upper, 2), "])")

  # Each curve starts at recall 0, with the precision of its first point, as in calculate_auprc()
  prc_start <- data[!duplicated(data$color), , drop = FALSE]
  prc_start$recall <- 0

  prc <- ggplot(rbind(prc_start, data), aes(x = recall, y = precision, color = color_label_prc))

  if(!LODO && !is.null(prc_band)){ ## Pointwise CI band, drawn under the curve
    prc_band$color_label_prc <- data$color_label_prc[1]
    prc <- prc +
      geom_ribbon(data = prc_band,
                  aes(x = .data$recall, ymin = .data$lower, ymax = .data$upper, fill = .data$color_label_prc),
                  inherit.aes = FALSE, alpha = 0.2, color = NA)
  }

  prc <- prc +
    geom_line(linewidth = 1.2) +
    color_scale +
    fill_scale +
    labs(title = "Precision-Recall Curve", x = "Recall", y = "Precision") +
    ylim(0,1) +
    guides(color = guide_legend(ncol = min(length(curves), 3))) +
    theme_minimal(base_size = 14) +
    theme(legend.title = element_blank(),
          legend.position = "bottom",
          axis.title = element_text(face = "bold"))

  ## ---- Save PDFs (only when output_dir is given) ----
  if (!is.null(output_dir)) {
    grDevices::pdf(output_file(output_dir, "ROC_curve.pdf"), width = 6, height = 6)
    print(roc)
    grDevices::dev.off()

    grDevices::pdf(output_file(output_dir, "PRC_curve.pdf"), width = 6, height = 6)
    print(prc)
    grDevices::dev.off()
  }

  invisible(list(ROC = roc, PRC = prc))
}


#' Platt scaling of the predicted probabilities
#'
#' Internal helpers of \code{train_models(calibrate = TRUE)}. \code{fit_calibration()} fits a logistic curve,
#' \code{1 / (1 + exp(-(a + b * log(p / (1 - p)))))}, to the out-of-fold predicted probabilities \code{p} of a model
#' (its selected hyperparameters and feature parameters, every repeat) and the observed outcome. As in Platt (1999),
#' the outcome is coded \code{(N+ + 1) / (N+ + 2)} for positive samples and \code{1 / (N- + 2)} for negative ones
#' instead of 1 and 0, so the curve stays finite when the predictions separate the classes. The curve is fitted on the
#' log-odds of \code{p} rather than on \code{p}: with \code{a = 0} and \code{b = 1} it returns \code{p} unchanged, so
#' a model that is already calibrated stays so (on \code{p}, the output would be limited to between
#' \code{plogis(a)} and \code{plogis(a + b)}). \code{b < 1} pulls overconfident probabilities towards the middle,
#' \code{b > 1} spreads squeezed ones. \code{calibrate_probability()} applies the curve; \code{probability_log_odds()}
#' clips the probabilities to 1e-15 from 0 and 1 (as \code{calculate_scores()}), so distinct probabilities stay
#' distinct.
#'
#' @param model A caret \code{train} object of \code{train_models()}, with its out-of-fold predictions in \code{$pred}.
#' @param yes Numeric vector of predicted probabilities of the positive class.
#' @param calibration Output of \code{fit_calibration()}, or \code{NULL} (probabilities returned as they are).
#'
#' @return \code{fit_calibration()}: the coefficients \code{c(a, b)}, or \code{NULL} with a warning if the slope is
#'   not positive (the curve would reverse the ranking of the samples). \code{calibrate_probability()}: a numeric
#'   vector.
#'
#' @references Platt J. (1999). Probabilistic outputs for support vector machines and comparisons to regularized
#'   likelihood methods. Advances in Large Margin Classifiers, 61-74.
#'
#' @keywords internal
fit_calibration <- function(model) {
  oof <- oof_predictions(model)
  positive <- oof$positive
  target <- ifelse(positive, (sum(positive) + 1) / (sum(positive) + 2), 1 / (sum(!positive) + 2))
  fit <- stats::glm(target ~ log_odds, family = stats::quasibinomial(),
                    data = data.frame(target = target, log_odds = probability_log_odds(oof$yes)))
  coefs <- stats::coef(fit)
  if (!all(is.finite(coefs)) || coefs[2] <= 0) {
    warning("Calibration skipped: the out-of-fold probabilities do not increase with the observed outcome.",
            call. = FALSE)
    return(NULL)
  }
  c(a = unname(coefs[1]), b = unname(coefs[2]))
}

#' @rdname fit_calibration
#' @keywords internal
calibrate_probability <- function(yes, calibration) {
  if (is.null(calibration)) return(yes)
  1 / (1 + exp(-(calibration[["a"]] + calibration[["b"]] * probability_log_odds(yes))))
}

#' @rdname fit_calibration
#' @keywords internal
probability_log_odds <- function(yes) {
  yes <- pmin(pmax(yes, 1e-15), 1 - 1e-15) # probabilities of 0 or 1 have infinite log-odds (as in calculate_scores())
  log(yes / (1 - yes))
}

#' @rdname fit_calibration
#' @keywords internal
oof_predictions <- function(model) {
  # Out-of-fold predictions of the selected configuration (as in compute_leaderboard()), every repeat
  tune <- as.data.frame(model$bestTune)
  if (!is.null(model$Feature_parameters)) tune <- cbind(tune, model$Feature_parameters)
  oof <- dplyr::semi_join(as.data.frame(model$pred), tune, by = names(tune))
  data.frame(yes = oof$yes, positive = model$trainingData$.outcome[oof$rowIndex] == "yes")
}

#' Decision threshold chosen from the out-of-fold predictions
#'
#' Internal helpers of \code{train_models(threshold = )}. The threshold is chosen on the out-of-fold predictions of
#' the model (its selected hyperparameters and feature parameters, every repeat), so the test samples are not used.
#'
#' Classification: out-of-fold predicted probabilities (calibrated if the model has a calibration curve); a sample is
#' predicted as positive if its probability is at least the threshold. The candidate thresholds are the midpoints
#' between consecutive distinct out-of-fold probabilities (and the midpoints between 0 and the lowest, and between the
#' highest and 1). Survival (\code{fit_survival_threshold()}): risk scores have no common scale between models fitted
#' on different samples (the fold models and the final model), so the threshold is chosen as a percentile:
#' \code{"logrank"} picks, on the out-of-fold risk scores (averaged over the repeats for each sample), the percentile
#' (10th to 90th, by 5) with the largest log-rank statistic, and \code{"median"} is the 50th percentile; the threshold
#' is that percentile of the final model's risk scores on the training samples. A sample is high risk if its risk
#' score is at least the threshold.
#'
#' @param model A model of \code{train_models()} (a caret \code{train} object, or a survival model).
#' @param threshold Classification: a number between 0 and 1 (returned as it is), \code{"youden"} (maximum of
#'   sensitivity + specificity - 1), \code{c(sensitivity = x)} (highest threshold with a sensitivity of at least
#'   \code{x}) or \code{c(specificity = x)} (lowest threshold with a specificity of at least \code{x}). Survival: a
#'   number, \code{"median"} or \code{"logrank"} (see \code{train_models()}).
#'
#' @return The threshold (a number).
#' @keywords internal
fit_threshold <- function(model, threshold) {
  if (!inherits(model, "train")) return(fit_survival_threshold(model, threshold))
  if (is.numeric(threshold) && is.null(names(threshold))) return(threshold)
  rule <- if (is.character(threshold)) threshold else names(threshold)
  target <- unname(threshold)
  oof <- oof_predictions(model)
  yes <- calibrate_probability(oof$yes, model$Calibration)
  p <- sort(unique(yes))
  cuts <- (c(0, p) + c(p, 1)) / 2
  sens <- vapply(cuts, function(t) mean(yes[oof$positive] >= t), numeric(1))
  spec <- vapply(cuts, function(t) mean(yes[!oof$positive] < t), numeric(1))
  switch(rule,
         youden = cuts[which.max(sens + spec)],
         sensitivity = max(cuts[sens >= target]),
         specificity = min(cuts[spec >= target]))
}

#' @rdname fit_threshold
#' @keywords internal
fit_survival_threshold <- function(model, threshold) {
  if (is.numeric(threshold)) return(threshold)
  prob <- 0.5
  if (threshold == "logrank") {
    # Percentile of the out-of-fold risk scores with the largest log-rank statistic
    p <- oof_rows(model)
    risk <- tapply(p$risk, p$rowIndex, mean)
    rows <- as.integer(names(risk))
    surv <- survival::Surv(model$trainingData$time[rows], model$trainingData$event[rows])
    probs <- seq(0.1, 0.9, by = 0.05)
    statistic <- vapply(stats::quantile(risk, probs, names = FALSE), function(cut) {
      high <- risk >= cut
      if (length(unique(high)) < 2) return(NA_real_)
      survival::survdiff(surv ~ high)$chisq
    }, numeric(1))
    prob <- probs[which.max(statistic)]
  }
  # The same percentile of the final model's risk scores on the training samples
  predictor <- get_model_predictor(model, "survival")
  stats::quantile(predictor$pred_fun(predictor$fit, predictor$X), prob, names = FALSE)
}

#' @rdname fit_threshold
#' @param task_type Character. \code{"classification"} or \code{"survival"}.
#' @keywords internal
check_threshold <- function(threshold, task_type) {
  if (is.null(threshold)) return(invisible(NULL))
  number <- is.numeric(threshold) && length(threshold) == 1 && is.null(names(threshold)) && is.finite(threshold)
  if (task_type == "survival") {
    if (!(number || (length(threshold) == 1 && threshold %in% c("median", "logrank")))) {
      stop("For survival, `threshold` must be NULL, \"median\", \"logrank\" or a risk score.\n")
    }
    return(invisible(NULL))
  }
  target <- is.numeric(threshold) && length(threshold) == 1 && !is.null(names(threshold)) &&
    names(threshold) %in% c("sensitivity", "specificity") && threshold > 0 && threshold <= 1
  if (!((number && threshold > 0 && threshold < 1) || identical(threshold, "youden") || target)) {
    stop("For classification, `threshold` must be NULL, a number between 0 and 1, \"youden\", ",
         "c(sensitivity = 0.9) or c(specificity = 0.9).\n")
  }
  invisible(NULL)
}
