#' @title Internal: Calculate AUROC from Resample Predictions
#'
#' @description
#' Computes the Area Under the ROC Curve (AUROC) for a single cross-validation resample.
#' This function assumes binary classification with the positive class labeled `"yes"`.
#' Samples with the same predicted probability enter the curve together, so the result does not depend on
#' the order of the samples.
#'
#' @param obs Vector of observed class labels (`"yes"` / `"no"`).
#' @param pred Numeric vector of predicted probabilities for the positive class `"yes"`.
#'
#' @return Numeric value of AUROC. \code{NA} (with a warning) if the resample has samples of a single class.
#'
#' @keywords internal
calculate_auc_roc_resample = function(obs, pred){

  if (length(unique(obs)) < 2) {
    warning("AUROC cannot be calculated in a resample with samples of a single class: NA returned.")
    return(NA_real_)
  }

  prob_obs = data.frame("yes" = pred, "obs" = obs)

  prob_obs = prob_obs %>%
    dplyr::arrange(dplyr::desc(pred)) %>% #need to be arrange for apply cumulative sum
    dplyr::mutate(is_yes = (obs == "yes"),
            tp = cumsum(is_yes), #true positive above the threshold - cumulative sum to refer to the threshold
            fp = cumsum(!is_yes), #false positive above the threshold - cumulative sum to refer to the threshold
            tp = stats::ave(tp, yes, FUN = max), #samples with the same probability enter the curve together (if not, the result depends on the order of the rows)
            fp = stats::ave(fp, yes, FUN = max),
            fpr = fp/sum(obs == 'no'),
            tpr = tp/sum(obs == 'yes'))

  auc_value = calculate_auroc(prob_obs$fpr, prob_obs$tpr)

  return(auc_value)
}

#' @title Internal: Calculate AUPRC from Resample Predictions
#'
#' @description
#' Computes the Area Under the Precision-Recall Curve (AUPRC) for a single cross-validation resample.
#' Assumes binary classification with positive class `"yes"`.
#' Samples with the same predicted probability enter the curve together, so the result does not depend on
#' the order of the samples.
#'
#' @param obs Vector of observed class labels (`"yes"` / `"no"`).
#' @param pred Numeric vector of predicted probabilities for the positive class `"yes"`.
#'
#' @return Numeric value of AUPRC. \code{NA} (with a warning) if the resample has samples of a single class.
#'
#' @keywords internal
calculate_auc_prc_resample = function(obs, pred) {

  if (length(unique(obs)) < 2) {
    warning("AUPRC cannot be calculated in a resample with samples of a single class: NA returned.")
    return(NA_real_)
  }

  prob_obs = data.frame("yes" = pred, "obs" = obs)

  prob_obs = prob_obs %>%
    dplyr::arrange(dplyr::desc(pred)) %>% # Sort by predicted probability
    dplyr::mutate(is_yes = (obs == "yes"),
                  tp = cumsum(is_yes), # True positives
                  fp = cumsum(!is_yes), # False positives
                  tp = stats::ave(tp, yes, FUN = max), # Samples with the same probability enter the curve together (if not, the result depends on the order of the rows)
                  fp = stats::ave(fp, yes, FUN = max),
                  fn = sum(obs == "yes") - tp, # False negatives
                  precision = tp / (tp + fp), # Precision
                  recall = tp / (tp + fn)) # Recall

  # Now use your existing calculate_auprc function to calculate AUC-PRC
  auc_prc_value = calculate_auprc(prob_obs$recall, prob_obs$precision)

  return(auc_prc_value)
}

#' @title Internal: Calculate Accuracy and Kappa from Resample Predictions
#'
#' @description
#' Computes accuracy and Cohen's kappa statistic for a single cross-validation resample.
#' Ensures factors are aligned and calculates expected agreement for kappa.
#'
#' @param obs Vector of observed class labels (factor or character).
#' @param pred Vector of predicted class labels (factor or character), must match levels of `obs`.
#'
#' @return Named numeric vector with `Accuracy_resample` and `Kappa_resample`.
#'
#' @keywords internal
calculate_accuracy_kappa_resample <- function(obs, pred) {
  # Ensure input is factor with the same levels
  obs <- factor(obs)
  pred <- factor(pred, levels = levels(obs))

  # Confusion matrix components
  cm <- table(pred, obs)

  # Total observations
  total <- sum(cm)

  # Accuracy = (TP + TN) / Total
  accuracy <- sum(diag(cm)) / total

  # Row and column totals
  row_totals <- rowSums(cm)
  col_totals <- colSums(cm)

  # Expected accuracy (by chance)
  expected_accuracy <- sum(row_totals * col_totals) / (total ^ 2)

  # Kappa = (observed - expected) / (1 - expected)
  kappa <- (accuracy - expected_accuracy) / (1 - expected_accuracy)

  return(c(Accuracy_resample = accuracy, Kappa_resample = kappa))
}

#' Compute F1 Score
#'
#' The F1 score is the harmonic mean of precision and recall, and is used to evaluate the balance between the two metrics.
#' It is particularly useful when the class distribution is imbalanced.
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity" (one row per probability threshold).
#' @param target A vector of true class labels (`"yes"` / `"no"`).
#'
#' @return A numeric vector with the F1 score (between 0 and 1) at each probability threshold.
#' @keywords internal
#'
calculate_f1 = function(metrics, target) {

  confusion_values <- calculate_confusion_values(metrics, target)
  TP <- confusion_values$TP
  FN <- confusion_values$FN
  FP <- confusion_values$FP

  precision <- TP / (TP + FP)
  recall <- TP / (TP + FN)

  f1_score = ifelse((precision + recall) > 0, 2 * (precision * recall) / (precision + recall), 0) # F1 Score

  return(f1_score)
}

#' Compute Matthews Correlation Coefficient (MCC) Score
#'
#' The Matthews correlation coefficient (MCC) is a metric used for binary classification problems.
#' It takes into account true and false positives and negatives, and is considered a balanced metric.
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity" (one row per probability threshold).
#' @param target A vector of true class labels (`"yes"` / `"no"`).
#'
#' @return A numeric vector with the MCC score (between -1 and 1) at each probability threshold.
#' @keywords internal
#'
calculate_mcc = function(metrics, target) {

  confusion_values <- calculate_confusion_values(metrics, target)
  TP <- confusion_values$TP
  FN <- confusion_values$FN
  FP <- confusion_values$FP
  TN <- confusion_values$TN

  numerator = (TP * TN) - (FP * FN)
  denominator = sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))

  mcc = ifelse(denominator > 0, numerator / denominator, 0) # MCC Calculation

  return(mcc)
}

#' Calculate Sensitivity and Specificity Values
#'
#' This function calculates sensitivity (recall), specificity, and other related metrics (accuracy, precision, recall, F1 score, MCC)
#' at each probability threshold, from the predicted probabilities and the true class labels.
#'
#' @param predictions A data frame with a column `yes`: the predicted probability of the positive class of each sample.
#' @param observed A vector of true class labels (`"yes"` / `"no"`), in the same order as the rows of `predictions`.
#' @param ml.model Character. Name of the model, stored in the column `model` of the output.
#'
#' @return A data frame with one row per sample, sorted by decreasing predicted probability. Each row gives the metrics
#'   obtained when that sample and all the samples above it are predicted as positive: `yes` (the probability used as
#'   threshold), `model`, `Sensitivity`, `Specificity`, `fpr`, `Accuracy`, `Precision`, `Recall`, `F1` and `MCC`.
#' @keywords internal
#'
get_sensitivity_specificity = function(predictions, observed, ml.model){
  prob_obs = dplyr::bind_cols(predictions, observed = observed)

  prob_obs = prob_obs %>%
    dplyr::arrange(dplyr::desc(yes)) %>% #need to be arrange for apply cumulative sum
    dplyr::mutate(is_yes = (observed == "yes"),
                  tp = cumsum(is_yes), #true positive above the threshold - cumulative sum to refer to the threshold
                  fp = cumsum(!is_yes), #false positive above the threshold - cumulative sum to refer to the threshold
                  tp = stats::ave(tp, yes, FUN = max), #samples with the same probability enter the curve together (if not, the result depends on the order of the rows)
                  fp = stats::ave(fp, yes, FUN = max),
                  Sensitivity = tp/sum(observed == 'yes'),
                  fpr = fp/sum(observed == 'no'),
                  Specificity = 1 - fpr) %>%
    dplyr::select(yes, Sensitivity, Specificity, fpr) %>%
    dplyr::mutate(model = ml.model)

  prob_obs = prob_obs %>%
    dplyr::mutate(Accuracy = calculate_accuracy(., observed),
                  Precision = calculate_precision(., observed),
                  Recall = calculate_recall(., observed),
                  F1 = calculate_f1(., observed),
                  MCC = calculate_mcc(., observed)) %>%
    dplyr::select(yes, model, dplyr::everything())

  return(prob_obs)

}

#' Calculate AUC from ROC Curve
#'
#' This function calculates the Area Under the Receiver Operating Characteristic (ROC) curve.
#' It uses the trapezoidal rule to compute the AUC from the false positive rate (FPR) and sensitivity (true positive rate).
#' The curve is started at the point (0, 0).
#'
#' @param fpr A numeric vector of false positive rates from the ROC curve.
#' @param sensitivity A numeric vector of sensitivities (true positive rates) from the ROC curve.
#'
#' @return The AUC score, a numeric value between 0 and 1.
#' @keywords internal
#'
calculate_auroc <- function(fpr, sensitivity) {
  #tpr is sensitivity

  # Sort by FPR to ensure trapezoidal rule is correctly applied (Already ordered)
  ordered <- order(fpr)
  fpr <- fpr[ordered]
  sensitivity <- sensitivity[ordered]

  # The curve starts at (0, 0): needed when the samples with the highest probability are tied
  fpr <- c(0, fpr)
  sensitivity <- c(0, sensitivity)

  auc <- 0
  for (i in 1:(length(fpr) - 1)) { #-1 to avoid NA cause last terms are TPR = 1 and FPR = 1
    # Trapezoidal rule: (TPR_i + TPR_{i+1}) / 2 * (FPR_{i+1} - FPR_i)
    auc <- auc + ((sensitivity[i+1] + sensitivity[i]) / 2) * (fpr[i+1] - fpr[i])
  }
  return(auc)

}

#' Calculate AUC from Precision-Recall Curve
#'
#' This function calculates the Area Under the Precision-Recall Curve (AUPRC).
#' It uses the trapezoidal rule to compute the AUPRC from the recall and precision values.
#' The curve is started at recall 0, with the precision of its first point.
#'
#' @param recall A numeric vector of recall values (sensitivity) from the precision-recall curve.
#' @param precision A numeric vector of precision values from the precision-recall curve.
#'
#' @return The AUPRC score, a numeric value between 0 and 1.
#' @keywords internal
#'
calculate_auprc <- function(recall, precision) {
  # Sort by Recall to ensure trapezoidal rule is correctly applied
  ordered <- order(recall)
  recall <- recall[ordered]
  precision <- precision[ordered]

  # The curve starts at recall 0, with the precision of its first point
  recall <- c(0, recall)
  precision <- c(precision[1], precision)

  auprc <- 0
  for (i in 1:(length(recall) - 1)) { # -1 to avoid NA from the last terms
    # Trapezoidal rule: (precision[i] + precision[i+1]) / 2 * (recall[i+1] - recall[i])
    auprc <- auprc + ((precision[i+1] + precision[i]) / 2) * (recall[i+1] - recall[i])
  }
  return(auprc)
}

#' Calculates accuracy values from prediction
#'
#' This function calculates the accuracy of a model based on the provided metrics and the true target values.
#' The accuracy is computed as the ratio of correct predictions (both true positives and true negatives)
#' to the total number of predictions.
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity".
#' @param target A character vector containing the true values from the target variable.
#'   It should have the same length as the predictions.
#'
#' @return A numeric vector representing the accuracy values.
#'   The result is the fraction of correct predictions out of all predictions.
#' @keywords internal
calculate_accuracy <- function(metrics, target) {
  sensitivity = metrics[,"Sensitivity", drop = TRUE]
  specificity = metrics[,"Specificity", drop = TRUE]
  total_positives = sum(target == "yes")
  total_negatives = sum(target == "no")
  TP <- sensitivity * total_positives
  FN <- total_positives - TP
  TN <- specificity * total_negatives
  FP <- total_negatives - TN

  accuracy <- (TP + TN) / (TP + TN + FP + FN)

  return(accuracy)
}

#' Calculate confusion values
#'
#' This function computes the confusion matrix values (True Positives, False Negatives,
#' True Negatives, and False Positives) based on the given metrics and the true target values.
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity".
#' @param target A character vector containing the true values from the target variable.
#'   It should have the same length as the predictions.
#' @keywords internal
#' @return A list containing four elements:
#'   - `TP`: True Positives
#'   - `FN`: False Negatives
#'   - `TN`: True Negatives
#'   - `FP`: False Positives
#'
calculate_confusion_values <- function(metrics, target) {
  sensitivity <- metrics[,"Sensitivity", drop = TRUE]
  specificity <- metrics[,"Specificity", drop = TRUE]

  # Count total positives and negatives
  total_positives <- sum(target == "yes")
  total_negatives <- sum(target == "no")

  # Calculate confusion matrix values
  TP <- sensitivity * total_positives
  FN <- total_positives - TP
  TN <- specificity * total_negatives
  FP <- total_negatives - TN

  return(list(TP = TP, FN = FN, TN = TN, FP = FP))
}

#' Calculate precision values
#'
#' This function calculates the precision of a model based on the provided metrics and the true target values.
#' Precision is defined as the ratio of true positive predictions to all positive predictions (true positives + false positives).
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity".
#' @param target A character vector containing the true values from the target variable.
#'   It should have the same length as the predictions.
#'
#' @return A numeric vector representing the precision values.
#'   Precision is the fraction of true positive predictions among all positive predictions.
#' @keywords internal
calculate_precision <- function(metrics, target) {
  confusion_values <- calculate_confusion_values(metrics, target)
  TP <- confusion_values$TP
  FP <- confusion_values$FP

  precision <- TP / (TP + FP)

  return(precision)
}

#' Calculate recall values
#'
#' This function calculates the recall (also known as sensitivity) of a model based on the provided metrics and the true target values.
#' Recall is defined as the ratio of true positive predictions to all actual positive instances (true positives + false negatives).
#'
#' @param metrics A data frame with metrics obtained using `get_sensitivity_specificity()`, containing
#'   at least two columns: "Sensitivity" and "Specificity".
#' @param target A character vector containing the true values from the target variable.
#'   It should have the same length as the predictions.
#'
#' @return A numeric vector representing the recall values.
#'   Recall is the fraction of actual positive instances that were correctly predicted.
#' @keywords internal
calculate_recall <- function(metrics, target) {
  confusion_values <- calculate_confusion_values(metrics, target)
  TP <- confusion_values$TP
  FN <- confusion_values$FN

  # Calculate recall (sensitivity)
  recall <- TP / (TP + FN)

  return(recall)
}

#' Evaluate an ROC Curve on a Fixed False-Positive-Rate Grid (Internal)
#'
#' Returns, for each grid value, the sensitivity of the ROC curve at that false positive rate, with straight
#' lines between consecutive points: the curve as \code{get_curves()} draws it (\code{geom_line()}) and as
#' \code{calculate_auroc()} integrates it (trapezoids). At a vertical step (several points with the same false
#' positive rate), the highest sensitivity is used. Tied probabilities of both classes give diagonal segments,
#' which a step function would place below the drawn curve.
#'
#' @param fpr Numeric vector of false positive rates, non-decreasing (as produced
#'   by \code{get_sensitivity_specificity()}).
#' @param sensitivity Numeric vector of sensitivities, same length as \code{fpr}.
#' @param grid Numeric vector of false positive rates in \[0, 1\].
#'
#' @return Numeric vector of sensitivities, one per grid value (\code{NA} if the
#'   curve is undefined, e.g. a resample without positives).
#' @keywords internal
roc_at_grid <- function(fpr, sensitivity, grid) {
  if (all(is.na(fpr)) || all(is.na(sensitivity))) return(rep(NA_real_, length(grid)))
  fpr <- c(0, fpr)
  sensitivity <- c(0, cummax(sensitivity))
  k <- findInterval(grid, fpr)     # last point at or before the grid value (top of a vertical step)
  nxt <- pmin(k + 1, length(fpr))  # next point of the curve
  w <- ifelse(fpr[nxt] > fpr[k], (grid - fpr[k]) / (fpr[nxt] - fpr[k]), 0)
  sensitivity[k] + w * (sensitivity[nxt] - sensitivity[k])  # straight line between the two points
}

#' Evaluate a Precision-Recall Curve on a Fixed Recall Grid (Internal)
#'
#' Returns, for each grid value, the precision of the precision-recall curve at that recall, with straight lines
#' between consecutive points: the curve as \code{get_curves()} draws it (\code{geom_line()}) and as
#' \code{calculate_auprc()} integrates it, starting at recall 0 with the precision of the first point. At a
#' grid value equal to the recall of a point, it is the precision at the first threshold reaching that recall
#' (so the final drop to the prevalence at recall 1 is not in the band).
#'
#' @param recall Numeric vector of recall values, non-decreasing (as produced by
#'   \code{get_sensitivity_specificity()}).
#' @param precision Numeric vector of precision values, same length as \code{recall}.
#' @param grid Numeric vector of recall values in \[0, 1\].
#'
#' @return Numeric vector of precisions, one per grid value (\code{NA} if the
#'   curve is undefined, e.g. a resample without positives).
#' @keywords internal
prc_at_grid <- function(recall, precision, grid) {
  if (all(is.na(recall))) return(rep(NA_real_, length(grid)))
  recall <- c(0, recall)                     # the curve starts at recall 0, as in calculate_auprc()
  precision <- c(precision[1], precision)
  nxt <- findInterval(grid, recall, left.open = TRUE) + 1  # first point reaching the grid value
  nxt[nxt > length(recall)] <- NA
  k <- pmax(nxt - 1, 1)                      # previous point
  w <- ifelse(recall[nxt] > recall[k], (grid - recall[k]) / (recall[nxt] - recall[k]), 1)
  precision[k] + w * (precision[nxt] - precision[k])  # straight line between the two points
}

#' Bootstrap-based AUROC and AUPRC Estimation (Internal)
#'
#' Computes the bootstrap distribution of AUROC (Area Under the ROC Curve)
#' and AUPRC (Area Under the Precision-Recall Curve) for a set of predictions.
#' This function resamples the data with replacement and computes the metrics
#' for each bootstrap iteration, returning the mean, 95% confidence interval,
#' and all bootstrap values. The bootstrap is stratified: the positive and negative samples are resampled
#' separately, keeping their numbers, so every resample contains both classes (as pROC does for AUC intervals).
#' The intervals and bands are the 2.5% and 97.5% percentiles of the resamples.
#'
#' @param predict Data frame of predicted class probabilities, with a column `yes` (probability of the
#'   positive class), one row per sample.
#' @param target Vector of observed outcomes (`"yes"` / `"no"`), in the order of the rows of `predict`.
#' @param method Character string specifying the ML model or method name.
#' @param B Integer. Number of bootstrap iterations (default = 1000).
#' @param n_grid Integer. Number of evenly spaced points in \[0, 1\] at which the
#'   pointwise curve bands are evaluated (default = 101).
#'
#' @return A list with four elements:
#' \describe{
#'   \item{AUROC}{List with `mean`, `lower`, `upper` 95% CI, and all `values` from bootstrap.}
#'   \item{AUPRC}{List with `mean`, `lower`, `upper` 95% CI, and all `values` from bootstrap.}
#'   \item{ROC_band}{Data frame with columns `fpr`, `lower`, `upper`: pointwise 95% bootstrap
#'     band for sensitivity at each false positive rate.}
#'   \item{PRC_band}{Data frame with columns `recall`, `lower`, `upper`: pointwise 95% bootstrap
#'     band for precision at each recall level.}
#' }
#' @importFrom stats quantile
#' @keywords internal
bootstrap_auc <- function(predict, target, method, B = 1000, n_grid = 101){

  # The resamples are drawn from the random number state of the session (set.seed() is left to the user)
  grid <- seq(0, 1, length.out = n_grid)

  # Stratified bootstrap: positives and negatives are resampled separately, keeping their numbers, so every
  # resample has both classes (AUROC and AUPRC need both; a resample of one class gave NaN and stopped quantile())
  pos <- which(target == "yes")
  neg <- which(target != "yes")

  auroc_vals <- numeric(B)
  auprc_vals <- numeric(B)
  roc_mat <- matrix(NA_real_, nrow = B, ncol = n_grid)
  prc_mat <- matrix(NA_real_, nrow = B, ncol = n_grid)

  for(b in seq_len(B)){

    idx <- c(pos[sample.int(length(pos), replace = TRUE)], neg[sample.int(length(neg), replace = TRUE)])

    predict_b <- predict[idx, , drop = FALSE]
    target_b  <- target[idx]

    sens_spec_b <- get_sensitivity_specificity(
      predictions = predict_b,
      observed = target_b,
      ml.model = method
    )

    auroc_vals[b] <- calculate_auroc(
      sens_spec_b$fpr,
      sens_spec_b$Sensitivity
    )

    auprc_vals[b] <- calculate_auprc(
      sens_spec_b$Recall,
      sens_spec_b$Precision
    )

    roc_mat[b, ] <- roc_at_grid(sens_spec_b$fpr, sens_spec_b$Sensitivity, grid)
    prc_mat[b, ] <- prc_at_grid(sens_spec_b$Recall, sens_spec_b$Precision, grid)
  }

  band <- function(mat) {
    list(lower = apply(mat, 2, stats::quantile, probs = 0.025, na.rm = TRUE, names = FALSE),
         upper = apply(mat, 2, stats::quantile, probs = 0.975, na.rm = TRUE, names = FALSE))
  }
  roc_band <- band(roc_mat)
  prc_band <- band(prc_mat)

  list(
    ROC_band = data.frame(fpr = grid, lower = roc_band$lower, upper = roc_band$upper),
    PRC_band = data.frame(recall = grid, lower = prc_band$lower, upper = prc_band$upper),
    AUROC = list(
      mean  = mean(auroc_vals),
      lower = stats::quantile(auroc_vals, 0.025),
      upper = stats::quantile(auroc_vals, 0.975),
      values = auroc_vals
    ),
    AUPRC = list(
      mean  = mean(auprc_vals),
      lower = stats::quantile(auprc_vals, 0.025),
      upper = stats::quantile(auprc_vals, 0.975),
      values = auprc_vals
    )
  )
}


#' Brier score, log-loss and metrics at a probability threshold
#'
#' Computes, from the predicted probabilities of the positive class, the Brier score and the log-loss (the lower,
#' the better: both measure how close the probabilities are to the observed classes), and the balanced accuracy,
#' F1 score and Matthews correlation coefficient (MCC) when the samples with a probability of at least
#' \code{threshold} are predicted as positive.
#'
#' @param obs A vector of true class labels (\code{"yes"} / \code{"no"}).
#' @param yes A numeric vector with the predicted probability of \code{"yes"} of each sample.
#' @param threshold Numeric. Probability from which a sample is predicted as \code{"yes"}. Default: 0.5.
#'
#' @return A data frame with one row: \code{Brier}, \code{LogLoss}, \code{BalancedAccuracy}, \code{F1} and
#'   \code{MCC}.
#' @keywords internal
calculate_scores <- function(obs, yes, threshold = 0.5) {
  y <- as.numeric(obs == "yes")
  pred <- as.numeric(yes >= threshold)
  TP <- sum(pred == 1 & y == 1)
  FN <- sum(pred == 0 & y == 1)
  TN <- sum(pred == 0 & y == 0)
  FP <- sum(pred == 1 & y == 0)

  p <- pmin(pmax(yes, 1e-15), 1 - 1e-15) # log(0) = -Inf
  denominator <- sqrt(as.numeric(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))

  data.frame(Brier = mean((yes - y)^2),
             LogLoss = -mean(y * log(p) + (1 - y) * log(1 - p)),
             BalancedAccuracy = (TP / (TP + FN) + TN / (TN + FP)) / 2,
             F1 = ifelse(2 * TP + FP + FN > 0, 2 * TP / (2 * TP + FP + FN), 0),
             MCC = ifelse(denominator > 0, (TP * TN - FP * FN) / denominator, 0))
}

#' Metrics at a decision threshold, with bootstrap confidence intervals
#'
#' Sensitivity, specificity, positive and negative predictive values, balanced accuracy, F1 score and Matthews
#' correlation coefficient (MCC) from the numbers of true and false positives and negatives, with 95% bootstrap confidence intervals. As in \code{bootstrap_auc()}, the
#' positives and the negatives are resampled separately: the number of true positives of a resample is drawn from a
#' binomial distribution with the number of positives and the observed sensitivity (the same as resampling the
#' positive samples), and that of true negatives in the same way.
#'
#' @param confusion Data frame with one row and the columns \code{Threshold}, \code{TP}, \code{FN}, \code{TN} and
#'   \code{FP} (the \code{Confusion} element of \code{compute_prediction()}, or their sums over several cohorts).
#' @param B Integer. Number of bootstrap resamples. Default: 1000.
#'
#' @return A data frame with one row per metric: \code{Threshold}, \code{Metric}, \code{Estimate}, \code{Lower} and
#'   \code{Upper}. A predictive value without any sample predicted in its class is \code{NA}.
#' @keywords internal
threshold_metrics <- function(confusion, B = 1000) {
  rates <- function(TP, FN, TN, FP) {
    denominator <- sqrt(as.numeric(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
    out <- data.frame(Sensitivity = TP / (TP + FN), Specificity = TN / (TN + FP), PPV = TP / (TP + FP),
                      NPV = TN / (TN + FN), BalancedAccuracy = (TP / (TP + FN) + TN / (TN + FP)) / 2,
                      F1 = ifelse(2 * TP + FP + FN > 0, 2 * TP / (2 * TP + FP + FN), 0),
                      MCC = ifelse(denominator > 0, (TP * TN - FP * FN) / denominator, 0))
    out[is.na(out)] <- NA # 0 / 0
    out
  }
  n_pos <- confusion$TP + confusion$FN
  n_neg <- confusion$TN + confusion$FP
  TP <- stats::rbinom(B, n_pos, confusion$TP / n_pos)
  TN <- stats::rbinom(B, n_neg, confusion$TN / n_neg)
  boot <- rates(TP, n_pos - TP, TN, n_neg - TN)
  estimate <- rates(confusion$TP, confusion$FN, confusion$TN, confusion$FP)
  data.frame(Threshold = confusion$Threshold, Metric = names(estimate), Estimate = unlist(estimate),
             Lower = vapply(boot, stats::quantile, numeric(1), probs = 0.025, na.rm = TRUE, names = FALSE),
             Upper = vapply(boot, stats::quantile, numeric(1), probs = 0.975, na.rm = TRUE, names = FALSE),
             row.names = NULL)
}

#' Bootstrap confidence intervals of the Brier score and the log-loss
#'
#' As in \code{bootstrap_auc()}, the positives and the negatives are resampled separately.
#'
#' @param y Logical: \code{TRUE} for the positive samples.
#' @param yes Predicted probability of the positive class.
#' @param B Integer. Number of bootstrap resamples. Default: 1000.
#'
#' @return A data frame with the rows \code{Brier} and \code{LogLoss} and the columns \code{Lower} and \code{Upper}
#'   (2.5th and 97.5th percentiles) and \code{Pvalue}: one-sided bootstrap p-value of the model against the baseline
#'   that gives every sample the proportion of positives, \code{(1 + #resamples >= baseline) / (B + 1)}. The
#'   resampling is stratified, so the baseline is the same in every resample.
#' @keywords internal
bootstrap_scores <- function(y, yes, B = 1000) {
  pos <- which(y)
  neg <- which(!y)
  p <- pmin(pmax(yes, 1e-15), 1 - 1e-15) # log(0) = -Inf
  boot <- vapply(seq_len(B), function(b) {
    i <- c(pos[sample.int(length(pos), length(pos), replace = TRUE)],
           neg[sample.int(length(neg), length(neg), replace = TRUE)])
    c(Brier = mean((yes[i] - y[i])^2), LogLoss = -mean(y[i] * log(p[i]) + (1 - y[i]) * log(1 - p[i])))
  }, numeric(2))
  prevalence <- mean(y)
  baseline <- c(prevalence * (1 - prevalence), -(prevalence * log(prevalence) + (1 - prevalence) * log(1 - prevalence)))
  data.frame(Lower = apply(boot, 1, stats::quantile, probs = 0.025, names = FALSE),
             Upper = apply(boot, 1, stats::quantile, probs = 0.975, names = FALSE),
             Pvalue = (1 + rowSums(boot >= baseline)) / (B + 1),
             row.names = c("Brier", "LogLoss"))
}

# Metrics computed in cross-validation, that can select the classification models: none needs a decision threshold.
# Brier and LogLoss: the lower, the better. The metrics at a threshold (balanced accuracy, F1, MCC) are only computed
# on the test set (compute_prediction()), at the threshold of the model: in cross-validation they could only be taken
# at 0.5, since the threshold is chosen afterwards on the same out-of-fold predictions
classification_metrics <- c("AUROC", "AUPRC", "Brier", "LogLoss")
