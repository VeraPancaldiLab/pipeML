# Methods of the object returned by train_models() (class "pipeml_fit", added 2026-12-08). The object is still the
# same named list (Model, ML_Models, ...), so code using its elements keeps working.

#' Methods for models trained by pipeML
#'
#' \code{train_models()} returns an object of class \code{pipeml_fit}: the same named list as before (\code{$Model},
#' \code{$ML_Models}, \code{$CV_metrics}, ...) with these methods:
#' \itemize{
#'   \item \code{print()}: task, selected model, its cross-validation performance and the number of samples and
#'     features.
#'   \item \code{summary()}: cross-validation performance of every model, \code{$CV_metrics} (classification: all
#'     metrics; survival: mean and SD of the C-index across resamples).
#'   \item \code{predict()}: predictions of the selected model for new samples (probability of the positive class
#'     for classification, calibrated with \code{calibrate = TRUE}; risk score for survival, where higher means the
#'     event is expected sooner, see "Survival risk score" in \code{?train_models}), with the test features built as
#'     at training (see \code{custom_features} in \code{train_models()}).
#'   \item \code{autoplot()}: cross-validation performance of every model, as the plots saved with
#'     \code{output_dir} (needs ggplot2 attached, or call \code{ggplot2::autoplot()}).
#' }
#' \code{compute_shap_values()}, \code{compute_prediction()}, \code{compute_permutation_importance()} and
#' \code{plot_partial_dependence()} also accept a \code{pipeml_fit} (they use its selected model and task type).
#'
#' @param x,object A \code{pipeml_fit} returned by \code{train_models()}.
#' @param newdata Data frame or matrix of the new samples (samples in rows, features in columns), as \code{test_data}
#'   of \code{compute_prediction()}: the same kind of table as \code{features_train} (with \code{custom_features},
#'   the input of the fold function, e.g. gene expression, not the features it built). Their outcome is not needed.
#' @param metric Character. Classification metric plotted by \code{autoplot()}: \code{"AUROC"} or \code{"AUPRC"}.
#'   Default: \code{"AUROC"}.
#' @param ... Not used.
#'
#' @return \code{print()}: \code{x}, invisibly. \code{summary()}: a data frame with one row per model.
#'   \code{predict()}: a numeric vector named by sample. \code{autoplot()}: a ggplot object.
#'
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123)
#' res <- train_models(features_train = X, target_var = y, task_type = "classification",
#'                     positive_class = "1", methods = c("LASSO", "CART"), k_folds = 3, n_rep = 1)
#' res
#' summary(res)
#' predict(res, X[1:5, ])
#' ggplot2::autoplot(res)
#'
#' @name pipeml_fit
NULL

#' @rdname pipeml_fit
#' @export
print.pipeml_fit <- function(x, ...) {
  task_type <- attr(x, "task_type")
  selected <- selected_model_name(x)
  X <- get_model_predictor(x$Model, task_type)$X
  cat("pipeML model (", task_type, ")\n", sep = "")
  cat("Selected model:", selected, "- trained on", nrow(X), "samples and", ncol(X), "features\n")
  metric <- if (task_type == "classification") attr(x, "metric") else "CINDEX"
  row <- x$CV_metrics$model == selected
  cat("Cross-validation ", if (metric == "CINDEX") "C-index" else metric, " (mean over ", nrow(x$Model$resample),
      " resamples): ", round(x$CV_metrics[[paste0("Mean_", metric)]][row], 3), " (SD ",
      round(x$CV_metrics[[paste0("SD_", metric)]][row], 3), ")\n", sep = "")
  cat(length(x$ML_Models), "models compared: see summary() and autoplot()\n")
  invisible(x)
}

#' @rdname pipeml_fit
#' @export
summary.pipeml_fit <- function(object, ...) {
  as.data.frame(object$CV_metrics)
}

#' @rdname pipeml_fit
#' @export
predict.pipeml_fit <- function(object, newdata, ...) {
  model <- object$Model
  newdata <- drop_columns(newdata, attr(object, "baseline_columns")) # variables of the baselines only
  # Features of the new samples built from their raw features, as in compute_prediction()
  if (!is.null(model[["Test_features"]])) newdata <- model$Test_features$fun(model$Test_features$custom_output, newdata)
  newdata <- as.data.frame(newdata)
  colnames(newdata) <- make.names(colnames(newdata))
  predictor <- get_model_predictor(model, attr(object, "task_type"))
  prediction <- predictor$pred_fun(predictor$fit, newdata)
  if (!is.null(model$Calibration)) prediction <- calibrate_probability(prediction, model$Calibration)
  stats::setNames(prediction, rownames(newdata))
}

#' @rdname pipeml_fit
#' @importFrom ggplot2 autoplot
#' @export
autoplot.pipeml_fit <- function(object, metric = "AUROC", ...) {
  selected <- selected_model_name(object)
  if (attr(object, "task_type") == "survival") {
    cindex <- summary(object)
    return(plot_cv_metric(cindex, "CINDEX", chance = 0.5, selected_model = selected, selected_by = "C-index",
                          n_resamples = nrow(object$Model$resample), label = "C-index",
                          wrap_names = TRUE, chance_label = "random prediction"))
  }
  metric <- match.arg(metric, c("AUROC", "AUPRC"))
  res <- object$CV_metrics
  res <- res[order(-res[[paste0("Mean_", metric)]], res$model == "STACK"), ]
  # A random classifier has an AUROC of 0.5 and an AUPRC equal to the proportion of positive samples
  chance <- if (metric == "AUROC") 0.5 else mean(object$Model$trainingData$.outcome == "yes")
  plot_cv_metric(res, metric, chance = chance, selected_model = selected, selected_by = attr(object, "metric"),
                 n_resamples = nrow(object$Model$resample))
}

#' Name of the selected model of a pipeML fit
#'
#' Internal helper: the model selected by \code{train_models()}, taken from the tables it was selected from (as in
#' \code{compute_cv_AUC()} and \code{compute_cv_CINDEX()}), or the model chosen with \code{select_model()}.
#'
#' @param res A \code{pipeml_fit} returned by \code{train_models()}.
#'
#' @return Character.
#'
#' @keywords internal
selected_model_name <- function(res) {
  if (!is.null(attr(res, "selected_model"))) return(attr(res, "selected_model")) # chosen with select_model()
  res$CV_metrics$model[1] # sorted by the selection metric
}

#' Model and task type of a pipeML fit
#'
#' Internal helper of the functions that take a trained model: a \code{pipeml_fit} gives its selected model
#' (\code{$Model}) and its task type; a model of \code{train_models()} is returned with its task type (a caret
#' \code{train} object: classification; a list with \code{$finalModel}: survival).
#'
#' @param model A \code{pipeml_fit}, or one of its models (e.g. \code{res$Model}).
#'
#' @return A list with \code{model} and \code{task_type}.
#'
#' @keywords internal
unwrap_pipeml_fit <- function(model) {
  if (inherits(model, "pipeml_fit")) return(list(model = model$Model, task_type = attr(model, "task_type")))
  if (inherits(model, "train")) return(list(model = model, task_type = "classification"))
  if (is.list(model) && !is.null(model$finalModel)) return(list(model = model, task_type = "survival"))
  stop("`model` must be the output of train_models() (e.g. res) or one of its models (e.g. res$Model).\n")
}
