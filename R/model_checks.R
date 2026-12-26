# Checks of a trained model (added 2026-12-13): performance with shuffled training labels
# (train_models(shuffle_labels = TRUE)), and comparison with baseline models trained on other variables
# (train_models(baselines = )).

#' Train the models again on shuffled training labels
#'
#' Internal helper of \code{train_models(shuffle_labels = TRUE)} and \code{compute_label_shuffle()}: trains the models again with the same arguments
#' (all models, tuning and model selection), after shuffling the outcome of the training samples, \code{n_shuffles}
#' times. The
#' labels are shuffled among all the training samples, or within each cohort when \code{batch_var} was given (the
#' number of positives, or of events, of each cohort stays the same). Survival times and events are shuffled
#' together. When every model predicts the same value for all the samples (no model can be selected), the pipeline
#' predicts a constant: the shuffle gets an AUROC (C-index) of 0.5 and \code{Selected_model = "none"}. A shuffle
#' whose training fails for another reason is kept with \code{NA} values, with a warning.
#'
#' @param res Output of \code{train_models()}, with its arguments in \code{attr(res, "arguments")}.
#' @param features_train The training features given to \code{train_models()}.
#' @param n_shuffles Integer. Number of shuffles.
#' @return A list with \code{Summary} and \code{Null_distribution} (see \code{shuffle_summary()}), and
#'   \code{Models}: the model selected in each shuffle (\code{"constant"} or \code{NULL} when none), kept so that
#'   \code{compute_prediction()} can predict the test samples with it.
#' @keywords internal
shuffle_training <- function(res, features_train, n_shuffles = 100) {
  if (!is.numeric(n_shuffles) || length(n_shuffles) != 1 || n_shuffles < 1) {
    stop("`n_shuffles` must be a positive integer.\n")
  }
  args <- attr(res, "arguments")
  survival <- attr(res, "task_type") == "survival"
  n <- NROW(features_train)
  args$features_train <- features_train
  args$output_dir <- NULL
  args$shuffle_labels <- FALSE
  metric <- if (survival) "CINDEX" else "AUROC"

  # Shuffled row order of the outcome, within each cohort if there are cohorts
  groups <- if (is.null(args$batch_var)) rep(1, n) else args$batch_var
  runs <- lapply(seq_len(n_shuffles), function(s) {
    message("Shuffle ", s, " of ", n_shuffles)
    idx <- seq_len(n)
    for (g in split(seq_len(n), groups)) idx[g] <- g[sample.int(length(g))]
    shuffled <- args
    for (name in c("target_var", "time_var", "event_var")) {
      if (!is.null(args[[name]])) shuffled[[name]] <- unname(args[[name]][idx])
    }
    tryCatch({
      utils::capture.output(fit <- suppressWarnings(suppressMessages(do.call(train_models, shuffled))))
      # Only what predict() needs: the selected model
      list(selected = selected_model_name(fit), cv = cv_metric_value(fit, metric),
           model = structure(list(Model = fit$Model), class = class(fit), task_type = attr(fit, "task_type")))
    }, error = function(e) {
      # Every model predicts the same value: no signal, the pipeline predicts a constant (AUROC 0.5)
      if (grepl("every model predicts the same value", conditionMessage(e))) {
        return(list(selected = "none", cv = 0.5, model = "constant"))
      }
      warning("Shuffle ", s, " failed: ", conditionMessage(e), call. = FALSE)
      list(selected = NA_character_, cv = NA_real_, model = NULL)
    })
  })
  null <- data.frame(Shuffle = seq_len(n_shuffles), Selected_model = vapply(runs, `[[`, character(1), "selected"))
  null[[paste0("CV_", metric)]] <- vapply(runs, `[[`, numeric(1), "cv")
  out <- shuffle_summary(null, stats::setNames(cv_metric_value(res, metric), paste0("CV_", metric)))
  out$Models <- lapply(runs, `[[`, "model")
  out
}

#' Train the models again on shuffled training labels, after training
#'
#' Does what \code{train_models(shuffle_labels = TRUE)} does, for a model already trained without it: trains the
#' models again \code{n_shuffles} times with the same arguments (all models, tuning and selection), after shuffling
#' the outcome of the training samples (within each cohort when \code{batch_var} was given; survival times and
#' events together). The result is added to \code{res} as \code{$Label_shuffle}, as if it had been trained with
#' \code{shuffle_labels = TRUE}, so \code{compute_prediction()} and \code{plot_baselines()} use it. Each shuffle
#' takes the time of one \code{train_models()} call.
#'
#' @param res Output of \code{train_models()}.
#' @param features_train Data frame or matrix. The same training features (samples in rows, features in columns)
#'   given to \code{train_models()}.
#' @param n_shuffles Integer. Number of shuffles. Default 100. The smallest possible p-value is
#'   \code{1 / (n_shuffles + 1)}.
#' @return \code{res} with \code{$Label_shuffle} (see \code{train_models()}).
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123)
#' res <- train_models(features_train = X, target_var = y, task_type = "classification",
#'                     positive_class = "1", methods = "LASSO", k_folds = 3, n_rep = 1)
#' res <- compute_label_shuffle(res, X, n_shuffles = 5)
#' res$Label_shuffle$Summary
#' @export
compute_label_shuffle <- function(res, features_train, n_shuffles = 100) {
  if (!inherits(res, "pipeml_fit") || is.null(attr(res, "arguments"))) {
    stop("`res` must be the output of train_models().\n")
  }
  res$Label_shuffle <- shuffle_training(res, features_train, n_shuffles)
  res
}

#' Cross-validation value of the selected model
#' @param fit Output of \code{train_models()}.
#' @param metric \code{"AUROC"} or \code{"CINDEX"}.
#' @return A number.
#' @keywords internal
cv_metric_value <- function(fit, metric) {
  fit$CV_metrics[[paste0("Mean_", metric)]][fit$CV_metrics$model == selected_model_name(fit)]
}

#' Test values of the models trained on shuffled labels
#'
#' Internal helper of \code{compute_prediction()}: AUROC (survival: C-index) of the model selected in each shuffle of
#' \code{train_models(shuffle_labels = TRUE)} on the test samples, against the observed value of the model.
#'
#' @param shuffle \code{$Label_shuffle} of the output of \code{train_models()}.
#' @param observed_score Predictions of the model on the test samples.
#' @param test_data,target_var,time_var,event_var Test samples, as in \code{compute_prediction()}.
#' @param positive_class Positive class of the model (classification).
#' @return See \code{shuffle_summary()}.
#' @keywords internal
shuffle_test <- function(shuffle, observed_score, test_data, target_var, time_var, event_var, positive_class) {
  survival <- !is.null(time_var)
  metric <- if (survival) "CINDEX" else "AUROC"
  value <- function(score) {
    if (survival) return(survival::concordancefit(survival::Surv(time_var, as.numeric(event_var)), score,
                                                  reverse = TRUE)$concordance)
    auroc_rank(score, target_var == positive_class)
  }
  null <- shuffle$Null_distribution
  null[[paste0("Test_", metric)]] <- vapply(shuffle$Models, function(m) {
    if (is.null(m)) return(NA_real_)
    if (identical(m, "constant")) return(0.5)
    value(unname(stats::predict(m, test_data)))
  }, numeric(1))
  observed <- stats::setNames(c(shuffle$Summary$Observed[1], value(observed_score)), paste0(c("CV_", "Test_"), metric))
  shuffle_summary(null, observed)
}

#' Summary of the values reached on shuffled labels
#' @param null One row per shuffle: \code{Shuffle}, \code{Selected_model} and one column per metric.
#' @param observed Named vector: observed value of each metric.
#' @return A list with \code{Summary} (one row per metric: \code{Observed}, the mean, SD, 2.5th, 50th and 97.5th
#'   percentiles of the shuffles, and \code{Pvalue = (1 + #shuffles >= observed) / (#shuffles + 1)}) and
#'   \code{Null_distribution} (\code{null}).
#' @keywords internal
shuffle_summary <- function(null, observed) {
  metrics <- names(observed)
  summary <- data.frame(Metric = metrics, Observed = unname(observed), row.names = NULL)
  values <- null[metrics]
  summary$Null_mean <- vapply(values, mean, numeric(1), na.rm = TRUE)
  summary$Null_SD <- vapply(values, stats::sd, numeric(1), na.rm = TRUE)
  probs <- c(Null_lower = 0.025, Null_median = 0.5, Null_upper = 0.975)
  for (name in names(probs)) {
    summary[[name]] <- vapply(values, stats::quantile, numeric(1), probs = probs[[name]], na.rm = TRUE, names = FALSE)
  }
  summary$Pvalue <- vapply(seq_along(metrics), function(k) {
    x <- values[[k]][!is.na(values[[k]])]
    (1 + sum(x >= observed[k])) / (length(x) + 1)
  }, numeric(1))
  list(Summary = summary, Null_distribution = null)
}

#' Plot the performance with shuffled training labels
#'
#' Internal helper of \code{plot_baselines()}: histogram of the cross-validation (and test) AUROC or C-index of the
#' shuffles, with the observed value of the model (blue line); the panel titles give the observed value and its
#' p-value. The dashed line is 0.5, a random prediction.
#'
#' @param x \code{$Label_shuffle} of the output of \code{train_models()} or \code{compute_prediction()}.
#' @return A ggplot object.
#' @keywords internal
plot_label_shuffle <- function(x) {
  summary <- x$Summary
  null <- tidyr::pivot_longer(x$Null_distribution, cols = dplyr::all_of(summary$Metric), names_to = "Metric",
                              values_to = "Value")
  # Panel titles with the observed value and its p-value
  titles <- stats::setNames(paste0(sub("^CV_", "Cross-validation ", sub("^Test_", "Test ", summary$Metric)),
                                   ": observed ", round(summary$Observed, 3), ", p = ", signif(summary$Pvalue, 2)),
                            summary$Metric)
  null$Metric <- factor(titles[null$Metric], levels = titles)
  summary$Metric <- factor(titles[summary$Metric], levels = titles)
  ggplot2::ggplot(null, ggplot2::aes(x = Value)) +
    ggplot2::geom_histogram(bins = 30, fill = "grey75", colour = "white", na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_vline(data = summary, ggplot2::aes(xintercept = Observed), colour = "#1f78b4", linewidth = 1) +
    ggplot2::facet_wrap(~Metric, scales = "free_y") +
    ggplot2::labs(x = c(AUROC = "AUROC", CINDEX = "C-index")[[sub("^CV_", "", x$Summary$Metric[1])]], y = "Shuffles",
                  title = "Performance with shuffled training labels") +
    ggplot2::theme_bw()
}

#' Plot the comparison with the baseline models
#'
#' Draws the comparison of the main model with the baselines of \code{train_models(baselines = )} and with the
#' models trained on shuffled labels of \code{train_models(shuffle_labels = TRUE)}:
#' \itemize{
#'   \item bars of the test AUROC (survival: C-index) of the main model and of each baseline, with their 95%
#'     bootstrap intervals, and a bracket from the main model to each baseline with the difference (main model minus
#'     baseline) and its significance (paired bootstrap test: \code{***} p < 0.001, \code{**} p < 0.01, \code{*}
#'     p < 0.05, \code{ns} not significant);
#'   \item classification: the ROC curves of the main model and of each baseline on the test samples, with 95%
#'     pointwise bootstrap bands (the same resamples as the bars);
#'   \item survival: the Kaplan-Meier curves of the low-risk and high-risk test samples of each model (split at the
#'     threshold of each model, as in \code{compute_prediction()}), with 95% confidence bands;
#'   \item with shuffled labels: histograms of the cross-validation (and test) AUROC or C-index of the pipeline
#'     trained on shuffled labels, with the observed value of the model (blue line) and its p-value.
#' }
#' For \code{compute_lodo()}, one panel per held-out cohort, and the mean over the cohorts (\code{Pooled}) for the
#' bars.
#'
#' @param x Output of \code{compute_prediction()} or \code{compute_lodo()} for models trained with
#'   \code{baselines}, or output of \code{compute_prediction()} or \code{train_models()} (cross-validation only) for
#'   models trained with \code{shuffle_labels = TRUE}.
#' @return A named list of ggplot objects: \code{AUROC} (survival: \code{CINDEX}, the bars) and \code{ROC}
#'   (survival: \code{KM}) with baselines, \code{Shuffle} with shuffled labels.
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123)
#' train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
#' res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
#'                     task_type = "classification", positive_class = "1",
#'                     methods = "LASSO", k_folds = 3, n_rep = 1,
#'                     baselines = list(thickness = "Cl.thickness"))
#' pred <- compute_prediction(res, X[-train_idx, ], target_var = y[-train_idx])
#' pred$Baseline_comparison
#' plots <- plot_baselines(pred)
#' plots$AUROC
#' plots$ROC
#' @export
plot_baselines <- function(x) {
  table <- x$Baseline_comparison
  if (is.null(table) && is.null(x$Label_shuffle)) {
    stop("`x` must be the output of compute_prediction() or compute_lodo() for models trained with ",
         "train_models(baselines = ), or of train_models(shuffle_labels = TRUE).\n")
  }
  plots <- list()
  if (!is.null(table)) plots <- baseline_plots(table)
  if (!is.null(x$Label_shuffle)) plots$Shuffle <- plot_label_shuffle(x$Label_shuffle)
  plots
}

#' Plots of the comparison with the baselines
#' @param table \code{Baseline_comparison} of \code{compute_prediction()} or \code{compute_lodo()}.
#' @return A named list: the bars (\code{AUROC} or \code{CINDEX}) and the curves (\code{ROC} or \code{KM}).
#' @keywords internal
baseline_plots <- function(table) {
  groups <- attr(table, "risk_groups")
  roc <- attr(table, "roc")
  metric <- table$Metric[1]
  if (is.null(table$Cohort)) table$Cohort <- "Test set"
  cohorts <- unique(table$Cohort)
  table$Cohort <- factor(table$Cohort, levels = cohorts)
  models <- unique(table$Model)
  table$Model <- factor(table$Model, levels = models)
  # One bracket from the main model to each baseline, stacked above the bars: difference and significance stars
  top <- max(table$Upper, na.rm = TRUE) + 0.05
  step <- 0.12
  brackets <- table[!is.na(table$Difference), c("Cohort", "Model", "Difference", "Difference_pvalue")]
  brackets$x <- as.integer(brackets$Model)
  brackets$y <- top + step * (match(brackets$Model, models) - 2)
  brackets$label <- paste0("Diff. ", sprintf("%+.2f", brackets$Difference), "\n",
                           as.character(cut(brackets$Difference_pvalue, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                            c("***", "**", "*", "ns"))))
  tick <- 0.015
  test <- paste0("Two-sided paired bootstrap test (1000 resamples stratified by ",
                 if (metric == "CINDEX") "event" else "class", ")\n",
                 "*** p < 0.001, ** p < 0.01, * p < 0.05, ns: not significant\n",
                 "Error bars: 95% bootstrap interval")
  bars <- ggplot2::ggplot(table, ggplot2::aes(x = Model, y = Estimate, fill = Model == "Main")) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = Lower, ymax = Upper), width = 0.2, colour = "grey20") +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_segment(data = brackets, ggplot2::aes(x = 1, xend = x, y = y, yend = y), inherit.aes = FALSE) +
    ggplot2::geom_segment(data = brackets, ggplot2::aes(x = 1, xend = 1, y = y, yend = y - tick), inherit.aes = FALSE) +
    ggplot2::geom_segment(data = brackets, ggplot2::aes(x = x, xend = x, y = y, yend = y - tick), inherit.aes = FALSE) +
    ggplot2::geom_text(data = brackets, ggplot2::aes(x = (1 + x) / 2, y = y, label = label), vjust = -0.15,
                       size = 3, lineheight = 0.9, inherit.aes = FALSE) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#1f78b4", `FALSE` = "grey70"), guide = "none") +
    ggplot2::scale_y_continuous(limits = c(0, top + step * (length(models) - 1)), breaks = seq(0, 1, by = 0.25),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::facet_wrap(~Cohort, nrow = 1) +
    ggplot2::labs(x = NULL, y = paste("Test", if (metric == "CINDEX") "C-index" else metric),
                  title = "Main model against the baseline models", subtitle = test) +
    ggplot2::theme_bw()
  # One colour per model, the main model in blue
  colours <- stats::setNames(c("#1f78b4", "#e66101", "#5e3c99", "#4dac26", "#d01c8b", "#7f7f7f")[seq_along(models)],
                             models)

  if (!is.null(roc)) { # classification: ROC curves with their bootstrap bands
    if (is.null(roc$Cohort)) roc$Cohort <- "Test set"
    roc$Cohort <- factor(roc$Cohort, levels = cohorts)
    roc$Model <- factor(roc$Model, levels = models)
    # every curve starts at (0, 0)
    start <- unique(roc[, c("Model", "Cohort")])
    roc <- rbind(data.frame(start, fpr = 0, tpr = 0, lower = 0, upper = 0),
                 roc[, c("Model", "Cohort", "fpr", "tpr", "lower", "upper")])
    curves <- ggplot2::ggplot(roc, ggplot2::aes(x = fpr, y = tpr, colour = Model, fill = Model)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.15, colour = NA) +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
      ggplot2::scale_colour_manual(values = colours, name = NULL) +
      ggplot2::scale_fill_manual(values = colours, name = NULL) +
      ggplot2::scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::facet_wrap(~Cohort) +
      ggplot2::labs(x = "False positive rate (1 - specificity)", y = "True positive rate (sensitivity)",
                    title = "ROC curves: main model and baselines",
                    subtitle = "Bands: 95% pointwise bootstrap interval") +
      ggplot2::theme_bw() +
      ggplot2::theme(legend.position = "bottom", panel.spacing = ggplot2::unit(1, "lines"))
    return(stats::setNames(list(bars, curves), c(metric, "ROC")))
  }
  if (is.null(groups)) return(stats::setNames(list(bars), metric))

  # Survival: Kaplan-Meier curves of the risk groups of each model, with their 95% confidence bands
  if (is.null(groups$Cohort)) groups$Cohort <- "Test set"
  curves <- do.call(rbind, lapply(split(groups, list(groups$Cohort, groups$Model, groups$group), drop = TRUE), function(g) {
    fit <- survival::survfit(survival::Surv(time, event) ~ 1, data = g)
    step <- data.frame(time = c(0, fit$time), survival = c(1, fit$surv), lower = c(1, fit$lower), upper = c(1, fit$upper))
    # Step shape for the band: each value is kept until the next time
    band <- data.frame(time = c(step$time[1], rep(step$time[-1], each = 2)),
                       lower = c(rep(step$lower[-nrow(step)], each = 2), step$lower[nrow(step)]),
                       upper = c(rep(step$upper[-nrow(step)], each = 2), step$upper[nrow(step)]))
    rbind(cbind(Cohort = g$Cohort[1], Model = g$Model[1], group = g$group[1], part = "line",
                data.frame(time = step$time, survival = step$survival, lower = NA_real_, upper = NA_real_)),
          cbind(Cohort = g$Cohort[1], Model = g$Model[1], group = g$group[1], part = "band",
                data.frame(time = band$time, survival = NA_real_, lower = band$lower, upper = band$upper)))
  }))
  curves$Model <- factor(curves$Model, levels = models)
  curves$Cohort <- factor(curves$Cohort, levels = unique(groups$Cohort))
  curves$group <- factor(curves$group, levels = c("Low risk", "High risk"))
  risk_colours <- c(`Low risk` = "#2a78d6", `High risk` = "#d62a2a")
  km <- ggplot2::ggplot(mapping = ggplot2::aes(x = time, colour = group, fill = group)) +
    ggplot2::geom_ribbon(data = curves[curves$part == "band", ], ggplot2::aes(ymin = lower, ymax = upper),
                         alpha = 0.15, colour = NA, na.rm = TRUE) +
    ggplot2::geom_step(data = curves[curves$part == "line", ], ggplot2::aes(y = survival)) +
    ggplot2::scale_colour_manual(values = risk_colours, name = NULL) +
    ggplot2::scale_fill_manual(values = risk_colours, name = NULL) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = "Time", y = "Survival probability",
                  title = "Risk groups of the main model and of the baseline models",
                  subtitle = "Bands: 95% confidence interval of the Kaplan-Meier curve") +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
  km <- if (nlevels(curves$Cohort) == 1) km + ggplot2::facet_wrap(~Model) else km + ggplot2::facet_grid(Cohort ~ Model)
  list(CINDEX = bars, KM = km)
}

#' Train the baseline models
#'
#' Internal helper of \code{train_models()}: each baseline is trained with the same arguments as the main model, on
#' its own variables (categorical ones coded as 0/1 columns, as covariates; a single column is given twice, since
#' glmnet needs two), without custom features or feature
#' selection, and from the same random number state, so that it gets the same cross-validation folds. Its
#' \code{Test_features} codes the variables of new samples in the same way.
#'
#' @param baselines Named list: column names of \code{features}, or data frames of other variables of the same
#'   samples.
#' @param features Training features of the main model.
#' @param arguments Arguments of \code{train_models()}.
#' @return A named list of \code{pipeml_fit} objects (\code{NULL} if none could be trained). A baseline whose
#'   training fails (e.g. every model predicts the same value) is skipped with a warning.
#' @keywords internal
train_baselines <- function(baselines, features, arguments) {
  check_baselines(baselines, features)
  # Same folds: every baseline starts from the random state of the main model (created if the session has none)
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
  arguments[c("custom_features", "independent_features", "covariates", "baselines", "output_dir")] <- list(NULL)
  arguments$feature_selection <- "none"
  arguments$shuffle_labels <- FALSE
  fits <- lapply(stats::setNames(names(baselines), names(baselines)), function(name) {
    message("Training the baseline '", name, "'...")
    variables <- baselines[[name]]
    data <- if (is.character(variables)) as.data.frame(features)[variables] else as.data.frame(variables)
    encoded <- encode_covariates(data)
    # glmnet needs at least two columns: a single variable is given twice
    code <- function(x) if (ncol(x) == 1) cbind(x, stats::setNames(x, paste0(names(x), "_copy"))) else x
    arguments$features_train <- code(encoded$data)
    fit <- tryCatch(withr::with_preserve_seed(do.call(train_models, arguments)), error = function(e) {
      warning("The baseline '", name, "' could not be trained and is skipped: ", conditionMessage(e), call. = FALSE)
      NULL
    })
    if (is.null(fit)) return(NULL)
    levels <- encoded$levels
    test_step <- fit$Model$Test_features
    fit$Model$Test_features <- list(fun = function(custom_output, test_data) {
      test_data <- as.data.frame(test_data)
      missing <- setdiff(names(levels), colnames(test_data))
      if (length(missing) > 0) {
        stop("Variables of the baseline '", name, "' not found in the test data: ", paste(missing, collapse = ", "),
             ".\n", call. = FALSE)
      }
      x <- code(encode_covariates(test_data[names(levels)], levels)$data)
      if (is.null(test_step)) x else test_step$fun(custom_output, x)
    }, custom_output = test_step$custom_output)
    fit
  })
  fits <- Filter(Negate(is.null), fits)
  if (length(fits) == 0) NULL else fits
}

#' Check the baselines argument
#' @inheritParams train_baselines
#' @return Nothing; stops on an invalid \code{baselines}.
#' @keywords internal
check_baselines <- function(baselines, features) {
  ok <- is.list(baselines) && !is.data.frame(baselines) && !is.null(names(baselines)) && all(names(baselines) != "") &&
    !anyDuplicated(names(baselines)) && all(vapply(baselines, function(b) is.character(b) || is.data.frame(b), logical(1)))
  if (!ok) {
    stop("`baselines` must be a named list whose elements are column names of `features_train` ",
         "(e.g. list(signature = c(\"CD8A\", \"GZMB\"))) or data frames of other variables of the training samples ",
         "(e.g. list(clinical = clinical_train)).\n")
  }
  if ("Main" %in% names(baselines)) stop("\"Main\" is the name of the main model: use another baseline name.\n")
  columns <- unlist(baselines[vapply(baselines, is.character, logical(1))])
  missing <- setdiff(columns, colnames(features))
  if (length(missing) > 0) stop("Baseline variables not found in `features_train`: ", paste(missing, collapse = ", "), ".\n")
  for (b in baselines[vapply(baselines, is.data.frame, logical(1))]) {
    if (nrow(b) != NROW(features)) stop("A data frame of `baselines` must have one row per training sample.\n")
    if (any(colnames(b) %in% colnames(features))) {
      stop("The columns of a data frame of `baselines` must not be features of the main model (",
           paste(intersect(colnames(b), colnames(features)), collapse = ", "), "): give them as column names instead.\n")
    }
  }
}

#' Columns of the data-frame baselines
#'
#' The variables given as data frames in \code{baselines} are not used by the main model: they are removed from the
#' test data before the main model predicts it.
#'
#' @param data Data frame.
#' @param columns Names of the columns to remove (\code{attr(res, "baseline_columns")}).
#' @return \code{data} without these columns.
#' @keywords internal
drop_columns <- function(data, columns) {
  if (length(columns) == 0) return(data)
  data[, setdiff(colnames(data), columns), drop = FALSE]
}

#' Compare the main model with the baselines on the same test samples
#'
#' Internal helper of \code{compute_prediction()} and \code{compute_lodo()}: AUROC (survival: C-index) of the main model
#' and of each baseline, and the difference between the main model and each baseline, with 95% intervals from 1000
#' paired bootstrap resamples (the same resamples for all the models, stratified by class or by event). The p-value of
#' a difference is two-sided: twice the share of resamples on the other side of 0, \code{2 * (1 + min(#d <= 0, #d >=
#' 0)) / (B + 1)}, at most 1.
#'
#' @param res Output of \code{train_models()} with \code{$Baselines}.
#' @param main_score Predictions of the main model on the test samples (probability of the positive class or risk).
#' @param test_data,target_var,time_var,event_var Test samples, as in \code{compute_prediction()}.
#' @param B Number of bootstrap resamples.
#' @return A data frame (see \code{compute_prediction()}), with the bootstrap values in \code{attr(, "boot")}.
#' @keywords internal
compare_baselines <- function(res, main_score, test_data, target_var, time_var, event_var, B = 1000) {
  survival <- attr(res, "task_type") == "survival"
  scores <- c(list(Main = main_score), lapply(res$Baselines, function(fit) unname(stats::predict(fit, test_data))))
  if (survival) {
    outcome <- survival::Surv(time_var, as.numeric(event_var))
    strata <- as.numeric(event_var) == 1
    value <- function(s, i) survival::concordancefit(outcome[i], s[i], reverse = TRUE)$concordance
  } else {
    strata <- target_var == res$Model$Positive_class
    value <- function(s, i) auroc_rank(s[i], strata[i])
  }
  groups <- split(seq_along(strata), strata)
  resamples <- lapply(seq_len(B), function(b) {
    unlist(lapply(groups, function(g) g[sample.int(length(g), length(g), replace = TRUE)]), use.names = FALSE)
  })
  estimate <- vapply(scores, value, numeric(1), i = seq_along(strata))
  boot <- vapply(scores, function(s) vapply(resamples, value, numeric(1), s = s), numeric(B))
  selected <- c(selected_model_name(res), vapply(res$Baselines, selected_model_name, character(1)))
  out <- comparison_table(estimate, boot, if (survival) "CINDEX" else "AUROC", selected)
  if (!survival) { # ROC curve of each model on a grid, with its band from the same resamples, for plot_baselines()
    grid <- seq(0, 1, length.out = 101)
    curve <- function(s, i) {
      r <- roc_points(s[i], strata[i])
      roc_at_grid(r$fpr, r$tpr, grid)
    }
    attr(out, "roc") <- do.call(rbind, lapply(names(scores), function(m) {
      band <- vapply(resamples, function(i) curve(scores[[m]], i), numeric(length(grid)))
      data.frame(Model = m, fpr = grid, tpr = curve(scores[[m]], seq_along(strata)),
                 lower = apply(band, 1, stats::quantile, probs = 0.025, na.rm = TRUE, names = FALSE),
                 upper = apply(band, 1, stats::quantile, probs = 0.975, na.rm = TRUE, names = FALSE))
    }))
  }
  if (survival) { # risk groups of each model, at its own threshold (as compute_prediction()), for plot_baselines()
    thresholds <- c(list(Main = res$Model$Threshold), lapply(res$Baselines, function(fit) fit$Model$Threshold))
    attr(out, "risk_groups") <- do.call(rbind, lapply(names(scores), function(m) {
      cut <- if (is.null(thresholds[[m]])) stats::median(scores[[m]]) else thresholds[[m]]
      data.frame(Model = m, time = as.numeric(time_var), event = as.numeric(event_var),
                 group = ifelse(scores[[m]] >= cut, "High risk", "Low risk"))
    }))
  }
  out
}

#' Table of the comparison with the baselines
#' @param estimate Named vector: value of each model, the main model first.
#' @param boot Matrix of bootstrap values (one column per model).
#' @param metric Name of the metric.
#' @param selected Model selected for each of them.
#' @return A data frame.
#' @keywords internal
comparison_table <- function(estimate, boot, metric, selected) {
  quantiles <- function(m, p) apply(m, 2, stats::quantile, probs = p, na.rm = TRUE, names = FALSE)
  difference <- boot[, 1] - boot
  out <- data.frame(Model = names(estimate), Selected_model = selected, Metric = metric, Estimate = unname(estimate),
                    Lower = quantiles(boot, 0.025), Upper = quantiles(boot, 0.975),
                    Difference = unname(estimate[1] - estimate),
                    Difference_lower = quantiles(difference, 0.025), Difference_upper = quantiles(difference, 0.975),
                    Difference_pvalue = apply(difference, 2, function(d) {
                      min(1, 2 * (1 + min(sum(d <= 0, na.rm = TRUE), sum(d >= 0, na.rm = TRUE))) / (sum(!is.na(d)) + 1))
                    }), row.names = NULL)
  out[1, c("Difference", "Difference_lower", "Difference_upper", "Difference_pvalue")] <- NA
  attr(out, "boot") <- boot
  out
}

#' Comparison with the baselines over the held-out cohorts
#'
#' Internal helper of \code{compute_lodo()}: the tables of the cohorts, and the mean over the cohorts (each cohort
#' weighs the same, as in leave-one-cohort-out cross-validation), with intervals from the means of the bootstrap
#' resamples of the cohorts (independent samples).
#'
#' @param tables Named list of outputs of \code{compare_baselines()}, one per cohort.
#' @return A data frame with \code{Cohort} first (\code{"Pooled"} for the mean).
#' @keywords internal
pool_baselines <- function(tables) {
  # Baselines trained for every held-out cohort (one that could not be trained for a cohort is left out)
  models <- Reduce(intersect, lapply(tables, `[[`, "Model"))
  tables <- lapply(tables, function(t) {
    keep <- t$Model %in% models
    structure(t[keep, , drop = FALSE], boot = attr(t, "boot")[, keep, drop = FALSE],
              risk_groups = attr(t, "risk_groups"), roc = attr(t, "roc"))
  })
  estimate <- Reduce(`+`, lapply(tables, function(t) stats::setNames(t$Estimate, t$Model))) / length(tables)
  boot <- Reduce(`+`, lapply(tables, attr, "boot")) / length(tables)
  pooled <- comparison_table(estimate, boot, tables[[1]]$Metric[1], NA_character_)
  out <- do.call(rbind, c(lapply(names(tables), function(co) cbind(Cohort = co, tables[[co]])),
                          list(cbind(Cohort = "Pooled", pooled))))
  attr(out, "boot") <- NULL
  rownames(out) <- NULL
  groups <- lapply(names(tables), function(co) {
    g <- attr(tables[[co]], "risk_groups")
    if (!is.null(g)) cbind(Cohort = co, g[g$Model %in% models, , drop = FALSE])
  })
  if (!all(vapply(groups, is.null, logical(1)))) attr(out, "risk_groups") <- do.call(rbind, groups)
  roc <- lapply(names(tables), function(co) {
    r <- attr(tables[[co]], "roc")
    if (!is.null(r)) cbind(Cohort = co, r[r$Model %in% models, , drop = FALSE])
  })
  if (!all(vapply(roc, is.null, logical(1)))) attr(out, "roc") <- do.call(rbind, roc)
  out
}

#' Points of the ROC curve
#'
#' False and true positive rates at each distinct score, from the highest; tied scores give one point (the end of
#' their group), so the curve does not depend on the order of the samples.
#' @param score Predicted scores (higher: positive).
#' @param positive Logical: positive samples.
#' @return A list with \code{fpr} and \code{tpr}.
#' @keywords internal
roc_points <- function(score, positive) {
  o <- order(score, decreasing = TRUE)
  s <- score[o]
  p <- positive[o]
  last <- !duplicated(s, fromLast = TRUE)
  list(fpr = cumsum(!p)[last] / sum(!p), tpr = cumsum(p)[last] / sum(p))
}
