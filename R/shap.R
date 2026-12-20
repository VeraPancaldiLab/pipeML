#' Compute SHAP Values for Machine Learning Models
#'
#' This function calculates SHAP (SHapley Additive exPlanations) values to assess feature importance
#' for the final model selected by \code{train_models()}, i.e. the model trained on all
#' training samples with the tuned hyperparameters. SHAP values are computed for every training sample,
#' on the features of the final model, so each feature has the same definition for all samples (including
#' features built by a custom fold construction function, which are computed once on all training samples).
#' It supports both classification and survival tasks.
#'
#' @param model_trained The output of \code{train_models()} (e.g. \code{res}), or one of its trained models (e.g.
#'   \code{res$Model}). The task and everything else are taken from it:
#'   \itemize{
#'     \item Classification: the caret \code{train} object; features of the training samples from
#'       \code{$trainingData}; SHAP values explain the predicted probability of the positive class (\code{"yes"}).
#'     \item Survival: the final fitted model in \code{$finalModel}; features of the training samples from
#'       \code{$trainingData} (the \code{time} and \code{event} columns are not used as features);
#'       SHAP values explain the predicted risk score (higher = event expected sooner; its scale depends on the
#'       model, see "Survival risk score" in \code{?train_models}): a positive SHAP value raises the predicted risk.
#'   }
#'
#' @return A data frame of SHAP values, with rows corresponding to training samples (sample IDs as rownames)
#'   and columns to the features of the final model. Values are in the units of the model output
#'   (probability of the positive class for classification, risk score for survival). The average prediction
#'   of the model on the background samples is stored in the attribute \code{"baseline"}: for each sample, the
#'   baseline plus the sum of its SHAP values equals its prediction. The feature values of the samples are stored in
#'   the attribute \code{"features"} (used by \code{plot_shap_summary()}). If the model predicts the same value for
#'   all samples, a warning is issued and \code{NULL} is returned.
#'
#' @details
#' SHAP values are estimated with \code{kernelshap::kernelshap()} (Kernel SHAP), using the training samples both as
#' the samples to explain and as background data (at most 200 of them, drawn at random with more training samples,
#' as in \code{kernelshap}; the computing time grows with the number of samples times the number of background
#' samples). With up to 8 features they are
#' exact; with more, they are estimated by sampling feature subsets until their standard error is small (a warning
#' is issued for the samples where this was not reached). The background samples are drawn at random from the random
#' numbers of the session: call \code{set.seed()} before this function to reproduce the values.
#'
#' Because the final model was trained on the samples it explains, SHAP values describe how the model uses each
#' feature on its training data. With flexible models and small datasets, a model that overfits can assign
#' importance to features that help fit the training samples but do not generalize: compare the training
#' performance with the cross-validation performance before interpreting them.
#'
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123) # folds and random models are drawn from the random numbers of the session
#' train_idx <- caret::createDataPartition(y, p = 0.2, list = FALSE) # few samples, so that SHAP runs in seconds
#' # One model and few folds, so that the example runs in seconds (by default, 16 models are compared)
#' res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
#'                     task_type = "classification", positive_class = "1",
#'                     methods = "LASSO", k_folds = 3, n_rep = 1)
#'
#' shap <- compute_shap_values(res)
#' head(shap)
#'
#' # Global importance: mean absolute SHAP value of each feature
#' sort(colMeans(abs(shap)), decreasing = TRUE)
#'
#' @import dplyr
#' @import caret
#' @export
compute_shap_values <- function(model_trained) {
  # The output of train_models() (pipeml_fit) or one of its models: the model and its task type
  fit <- unwrap_pipeml_fit(model_trained)
  model_trained <- fit$model
  task_type <- fit$task_type
  predictor <- get_model_predictor(model_trained, task_type)
  fit <- predictor$fit
  X <- predictor$X
  pred_fun <- predictor$pred_fun

  # SHAP values are 0 for every feature if the model predicts the same value for all samples
  if (length(unique(round(pred_fun(fit, X), 5))) == 1) {
    warning("The final model predicts the same value for all training samples. SHAP values cannot be calculated")
    return(NULL)
  }

  cat("Computing SHAP values of the final model on", nrow(X), "training samples and", ncol(X), "features...\n")

  bg_n <- 200 # background samples (kernelshap's default)
  bg_X <- if (nrow(X) > bg_n) X[sample(nrow(X), bg_n), , drop = FALSE] else X

  # Computed sequentially: kernelshap's parallel mode does not seed its workers, so its results are not reproducible
  shap_values <- kernelshap::kernelshap(
    object = fit,
    X = X,
    bg_X = bg_X,
    pred_fun = pred_fun,
    verbose = FALSE
  )
  if (!all(shap_values$converged)) {
    warning("SHAP values did not converge for ", sum(!shap_values$converged), " samples.", call. = FALSE)
  }

  shap_df <- as.data.frame(shap_values$S)
  rownames(shap_df) <- rownames(X)
  attr(shap_df, "baseline") <- shap_values$baseline
  attr(shap_df, "features") <- X # feature values of the samples, for plot_shap_summary()

  cat("SHAP analysis finished! \n\n")

  return(shap_df)
}


#' Prediction function of a final model
#'
#' Internal helper of \code{compute_shap_values()}, \code{compute_permutation_importance()} and
#' \code{plot_partial_dependence()}: the fitted model, the features of its training samples and a function that
#' predicts new samples (probability of the positive class for classification, risk score for survival).
#'
#' @param model_trained A model of \code{train_models()} (see \code{compute_shap_values()}).
#' @param task_type Character. \code{"classification"} or \code{"survival"}.
#'
#' @return A list with \code{fit}, \code{X} (features of the training samples) and \code{pred_fun}
#'   (\code{function(object, newdata)}).
#'
#' @keywords internal
get_model_predictor <- function(model_trained, task_type = "classification") {

  if (task_type == "classification") {

    ensure_caret() # the "knn" model needs caret attached (see ensure_caret())

    # Final model: the caret train object; caret stores its training data (outcome renamed to ".outcome")
    # in $trainingData, with the features used by the final model
    if (!inherits(model_trained, "train") || is.null(model_trained$trainingData)) {
      stop("For classification, model_trained must be the caret train object returned as $Model by ",
           "train_models() (e.g. res$Model), with $trainingData.")
    }
    fit <- model_trained
    X <- as.data.frame(model_trained$trainingData)
    X$.outcome <- NULL

    pred_fun <- function(object, newdata) {
      stats::predict(object, newdata, type = "prob")[, "yes"]
    }

  } else if (task_type == "survival") {

    ensure_censored()

    # Final model: $finalModel, fitted on all training samples; compute_k_fold_CV_survival() stores its
    # training data (features + "time" + "event") in $trainingData
    if (is.null(model_trained$finalModel) || is.null(model_trained$trainingData)) {
      stop("For survival, model_trained must be the $Model returned by train_models() ",
           "(e.g. res$Model), with $finalModel and $trainingData. Models trained with an older pipeML ",
           "version do not store $trainingData: retrain the model.")
    }
    fit <- model_trained$finalModel
    X <- as.data.frame(model_trained$trainingData)
    X <- X[, setdiff(colnames(X), c("time", "event")), drop = FALSE]

    pred_fun <- function(object, newdata) {
      # Outcome columns are NULL on purpose: SHAP only needs the standardized risk scores, and newdata holds
      # features only, so the C-index evaluation (which needs time/event) must not run
      prediction <- predict_and_evaluate_survival(object, newdata, NULL, NULL)
      as.numeric(unlist(prediction$preds))
    }

  } else {
    stop("task_type must be either 'classification' or 'survival'")
  }

  list(fit = fit, X = X, pred_fun = pred_fun)
}

#' SHAP plots
#'
#' Plots of the SHAP values of \code{compute_shap_values()}:
#' \itemize{
#'   \item \code{"beeswarm"} (default): one row per feature, sorted by mean absolute SHAP value, with one point per
#'     sample: its SHAP value coloured by its value of the feature (from low, blue, to high, red). It shows both how
#'     much each feature matters and in which direction.
#'   \item \code{"bar"}: mean absolute SHAP value of each feature (global importance, without direction).
#'   \item \code{"waterfall"}: one sample. Starting from the average prediction of the model, each bar adds the SHAP
#'     value of one feature (red: raises the prediction, blue: lowers it) until the prediction of the sample.
#'   \item \code{"dependence"}: one feature. Its value (x) against its SHAP value (y), one point per sample: the shape
#'     of its effect on the prediction.
#' }
#'
#' @param shap_values Output of \code{compute_shap_values()}.
#' @param top_n Integer. Number of features shown (the most important ones; in a waterfall plot, the largest SHAP
#'   values of the sample, the others summed in one bar). Default: 20.
#' @param type Character. \code{"beeswarm"}, \code{"bar"}, \code{"waterfall"} or \code{"dependence"}.
#' @param sample Character or integer. Waterfall plot: name (row name of \code{shap_values}) or row number of the
#'   sample. Default: the first sample.
#' @param feature Character. Dependence plot: name of the feature. Default: the most important feature.
#'
#' @return A ggplot object.
#'
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123) # folds and random models are drawn from the random numbers of the session
#' train_idx <- caret::createDataPartition(y, p = 0.2, list = FALSE) # few samples, so that SHAP runs in seconds
#' # One model and few folds, so that the example runs in seconds (by default, 16 models are compared)
#' res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
#'                     task_type = "classification", positive_class = "1",
#'                     methods = "LASSO", k_folds = 3, n_rep = 1)
#' shap <- compute_shap_values(res)
#' plot_shap_summary(shap, top_n = 10)
#' plot_shap_summary(shap, type = "bar")
#' plot_shap_summary(shap, type = "waterfall", sample = 1)
#' plot_shap_summary(shap, type = "dependence", feature = "Cl.thickness")
#'
#' @export
plot_shap_summary <- function(shap_values, top_n = 20, type = c("beeswarm", "bar", "waterfall", "dependence"),
                              sample = 1, feature = NULL) {

  type <- match.arg(type)
  features <- attr(shap_values, "features")
  if (is.null(features)) {
    stop("`shap_values` must be the output of compute_shap_values() (pipeML >= 0.0.3), which stores the feature values.\n")
  }
  importance <- sort(colMeans(abs(shap_values)), decreasing = TRUE)
  top <- names(importance)[seq_len(min(top_n, length(importance)))]
  theme <- ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   plot.title.position = "plot",
                   plot.subtitle = ggplot2::element_text(colour = "#52514e"),
                   panel.grid.minor = ggplot2::element_blank())

  if (type == "bar") {
    df <- data.frame(feature = factor(top, levels = rev(top)), importance = importance[top])
    return(ggplot2::ggplot(df, ggplot2::aes(x = .data$importance, y = .data$feature)) +
             ggplot2::geom_col(fill = "#2a78d6", width = 0.7) +
             ggplot2::labs(title = "Feature importance of the final model", x = "Mean absolute SHAP value", y = NULL) +
             theme)
  }

  if (type == "waterfall") {
    if (length(sample) != 1 || !(sample %in% rownames(shap_values) ||
                                 (is.numeric(sample) && sample >= 1 && sample <= nrow(shap_values)))) {
      stop("`sample` must be a row name or a row number of `shap_values`.\n")
    }
    i <- if (is.numeric(sample)) sample else match(sample, rownames(shap_values))
    s <- unlist(shap_values[i, ])
    s <- s[order(abs(s), decreasing = TRUE)]
    shown <- s[seq_len(min(top_n, length(s)))]
    labels <- paste0(names(shown), " = ", signif(unlist(features[i, names(shown)]), 3))
    if (length(s) > length(shown)) {
      shown <- c(shown, sum(s[-seq_along(shown)]))
      labels <- c(labels, paste(length(s) - top_n, "other features"))
    }
    # Bars drawn from the bottom (smallest SHAP value) to the top, starting at the average prediction
    shown <- rev(shown)
    labels <- rev(labels)
    end <- attr(shap_values, "baseline") + cumsum(shown)
    df <- data.frame(label = factor(labels, levels = labels), start = end - shown, end = end, shap = shown,
                     y = seq_along(shown))
    return(ggplot2::ggplot(df) +
             ggplot2::geom_rect(ggplot2::aes(xmin = .data$start, xmax = .data$end, ymin = .data$y - 0.4,
                                             ymax = .data$y + 0.4, fill = .data$shap > 0)) +
             ggplot2::geom_vline(xintercept = attr(shap_values, "baseline"), linetype = "dashed", colour = "#52514e") +
             ggplot2::geom_vline(xintercept = max(df$end[nrow(df)]), colour = "#52514e") +
             ggplot2::scale_fill_manual(values = c(`TRUE` = "#d62a2a", `FALSE` = "#2a78d6"), guide = "none") +
             ggplot2::scale_y_continuous(breaks = df$y, labels = df$label) +
             ggplot2::labs(title = paste("SHAP values of sample", rownames(shap_values)[i]),
                           subtitle = paste0("Average prediction (dashed) = ", signif(attr(shap_values, "baseline"), 3),
                                             ", prediction of the sample (solid) = ", signif(df$end[nrow(df)], 3)),
                           x = "Model output", y = NULL) +
             theme)
  }

  if (type == "dependence") {
    if (is.null(feature)) feature <- names(importance)[1]
    if (length(feature) != 1 || !feature %in% colnames(shap_values)) {
      stop("`feature` must be the name of one feature of `shap_values`.\n")
    }
    df <- data.frame(value = features[[feature]], shap = shap_values[[feature]])
    return(ggplot2::ggplot(df, ggplot2::aes(x = .data$value, y = .data$shap)) +
             ggplot2::geom_hline(yintercept = 0, linewidth = 0.4, colour = "#52514e") +
             ggplot2::geom_point(colour = "#2a78d6", size = 1.6, alpha = 0.7) +
             ggplot2::labs(title = paste("SHAP dependence of", feature), x = paste("Value of", feature),
                           y = "SHAP value (impact on the model output)") +
             theme)
  }

  # Feature values scaled by rank within each feature (0 = lowest, 1 = highest), so all features share one colour scale
  df <- data.frame(feature = factor(rep(top, each = nrow(shap_values)), levels = rev(top)),
                   shap = unlist(shap_values[top], use.names = FALSE),
                   value = unlist(lapply(features[top], function(x) (rank(x) - 1) / max(length(x) - 1, 1)), use.names = FALSE))

  ggplot2::ggplot(df, ggplot2::aes(x = .data$shap, y = .data$feature, colour = .data$value)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.4, colour = "#52514e") +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0, height = 0.15, seed = 1), size = 1.6, alpha = 0.8) +
    ggplot2::scale_colour_gradient(low = "#2a78d6", high = "#d62a2a", breaks = c(0, 1), labels = c("Low", "High"),
                                   name = "Feature value") +
    ggplot2::labs(title = "SHAP values of the final model",
                  subtitle = "Features sorted by mean absolute SHAP value",
                  x = "SHAP value (impact on the model output)", y = NULL) +
    theme
}

#' Permutation importance of the features of the final model
#'
#' The values of one feature are shuffled across samples, which breaks its link with the outcome, and the drop in
#' performance of the final model is measured (AUROC for classification, C-index for survival). The larger the drop,
#' the more the model relies on that feature. It works with any model and needs only predictions, so it is much
#' faster than SHAP values.
#'
#' @param model_trained The output of \code{train_models()}, or the trained model it returns as \code{$Model} (see
#'   \code{compute_shap_values()}).
#' @param test_data Optional data frame of test samples (rows) and features (columns). If given, the importance is
#'   measured on these samples, which is recommended: on the training samples, a model that overfits relies on
#'   features that do not generalize. \code{NULL} (default): the training samples of the final model. Same format as
#'   \code{test_data} of \code{compute_prediction()} (with \code{custom_features}, the input of the fold function,
#'   not the features it built).
#' @param target_var Character, factor or numeric vector. Classification with \code{test_data}: class of each test sample, in the order of its rows (the positive class is the
#'   one given to \code{train_models()}).
#' @param time_var,event_var Numeric vectors. Survival with \code{test_data}: follow-up time and event (1 = event, 0 = censored) of
#'   the test samples, in the order of the rows of \code{test_data}.
#' @param n_rep Integer. Number of shuffles of each feature. Default: 10. The shuffles are drawn from the random
#'   numbers of the session (\code{set.seed()}).
#'
#' @return A data frame with one row per feature, sorted from most to least important: \code{Feature},
#'   \code{Importance} (mean drop in AUROC or C-index across the shuffles) and \code{SD}. The performance without
#'   shuffling is stored in the attribute \code{"baseline"}. Features whose importance is close to 0 (or negative)
#'   are not used by the model, or are redundant with other features: shuffling one of two correlated features
#'   leaves the other one, so both can look unimportant.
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
#' imp <- compute_permutation_importance(res, test_data = X[-train_idx, ], target_var = y[-train_idx])
#' head(imp)
#'
#' @export
compute_permutation_importance <- function(model_trained, test_data = NULL, target_var = NULL, time_var = NULL,
                                           event_var = NULL, n_rep = 10) {
  if (!is.null(test_data)) {
    check_sample_vectors(test_data, target_var = target_var, time_var = time_var, event_var = event_var,
                         data_name = "`test_data`")
    test_data <- drop_columns(test_data, attr(model_trained, "baseline_columns")) # variables of the baselines only
  }
  # The output of train_models() (pipeml_fit) or one of its models: the model and its task type
  fit <- unwrap_pipeml_fit(model_trained)
  model_trained <- fit$model
  task_type <- fit$task_type
  predictor <- get_model_predictor(model_trained, task_type)
  X <- predictor$X

  # Samples and outcome: the test samples if given, otherwise the training samples of the final model
  if (is.null(test_data)) {
    training <- as.data.frame(model_trained$trainingData)
    target <- training$.outcome == "yes"
    time <- training$time
    event <- training$event
  } else {
    if (!is.null(model_trained[["Test_features"]])) {
      test_data <- model_trained$Test_features$fun(model_trained$Test_features$custom_output, test_data)
    }
    colnames(test_data) <- make.names(colnames(test_data))
    missing <- setdiff(colnames(X), colnames(test_data))
    if (length(missing) > 0) stop("Features of the model missing in `test_data`: ", paste(missing, collapse = ", "), ".\n")
    positive_class <- model_trained$Positive_class
    if (task_type == "classification" && is.null(target_var)) {
      stop("With `test_data`, `target_var` must be provided for classification.\n")
    }
    if (task_type == "survival" && (is.null(time_var) || is.null(event_var))) {
      stop("With `test_data`, `time_var` and `event_var` must be provided for survival.\n")
    }
    X <- as.data.frame(test_data)[, colnames(X), drop = FALSE]
    target <- target_var == positive_class
    time <- time_var
    event <- event_var
  }

  # Performance of the model on the samples: AUROC (classification) or C-index (survival, higher risk score =
  # shorter survival)
  performance <- function(x) {
    pred <- predictor$pred_fun(predictor$fit, x)
    if (task_type == "classification") {
      auroc_rank(pred, target)
    } else {
      survival::concordance(survival::Surv(time, event) ~ pred, reverse = TRUE)$concordance
    }
  }

  baseline <- performance(X)
  drop <- vapply(colnames(X), function(feature) {
    replicate(n_rep, {
      x <- X
      x[[feature]] <- sample(x[[feature]])
      baseline - performance(x)
    })
  }, numeric(n_rep))
  drop <- matrix(drop, nrow = n_rep, dimnames = list(NULL, colnames(X)))

  out <- data.frame(Feature = colnames(X), Importance = colMeans(drop), SD = apply(drop, 2, stats::sd),
                    row.names = NULL)
  out <- out[order(-out$Importance), ]
  rownames(out) <- NULL
  attr(out, "baseline") <- baseline
  out
}

#' Partial dependence plot
#'
#' Shows how the prediction of the final model changes with one feature, on average over the training samples: the
#' feature is set to the same value for all samples, and their predictions are averaged, for values spanning the
#' range of the feature. The other features keep their values, so with strongly correlated features the plot also
#' averages over combinations that do not occur in the data.
#'
#' @param model_trained The output of \code{train_models()}, or the trained model it returns as \code{$Model} (see
#'   \code{compute_shap_values()}).
#' @param features Character vector of the features to plot (names as in the model).
#' @param grid_size Integer. Number of values of each feature (quantiles of its training values). Default: 20.
#'
#' @return A ggplot object (one panel per feature; tick marks at the bottom show the values of the training samples).
#'   Its data (\code{$data}) has the columns \code{feature}, \code{value} and \code{prediction}.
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
#' plot_partial_dependence(res, features = c("Cl.thickness", "Bare.nuclei"))
#'
#' @export
plot_partial_dependence <- function(model_trained, features, grid_size = 20) {

  # The output of train_models() (pipeml_fit) or one of its models: the model and its task type
  fit <- unwrap_pipeml_fit(model_trained)
  model_trained <- fit$model
  task_type <- fit$task_type
  predictor <- get_model_predictor(model_trained, task_type)
  X <- predictor$X
  features <- make.names(features)
  missing <- setdiff(features, colnames(X))
  if (length(missing) > 0) stop("Features not used by the model: ", paste(missing, collapse = ", "), ".\n")

  # Mean prediction of the training samples with each feature set to each value of its grid
  pd <- do.call(rbind, lapply(features, function(feature) {
    values <- unique(stats::quantile(X[[feature]], seq(0, 1, length.out = grid_size), names = FALSE))
    prediction <- vapply(values, function(v) {
      x <- X
      x[[feature]] <- v
      mean(predictor$pred_fun(predictor$fit, x))
    }, numeric(1))
    data.frame(feature = feature, value = values, prediction = prediction)
  }))
  observed <- data.frame(feature = rep(features, each = nrow(X)), value = unlist(X[features], use.names = FALSE))

  ggplot2::ggplot(pd, ggplot2::aes(x = .data$value, y = .data$prediction)) +
    ggplot2::geom_line(linewidth = 0.8, colour = "#2a78d6") +
    ggplot2::geom_rug(data = observed, ggplot2::aes(x = .data$value), inherit.aes = FALSE, alpha = 0.4,
                      colour = "#52514e") +
    ggplot2::facet_wrap(~ feature, scales = "free_x") +
    ggplot2::labs(title = "Partial dependence of the final model",
                  subtitle = paste("Mean prediction of the training samples:",
                                   if (task_type == "classification") "probability of the positive class" else "risk score"),
                  x = "Feature value", y = "Mean prediction") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   plot.title.position = "plot",
                   plot.subtitle = ggplot2::element_text(colour = "#52514e"),
                   panel.grid.minor = ggplot2::element_blank())
}
