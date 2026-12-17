# Checks of a trained model (added 2026-12-13): performance with shuffled training labels (compute_label_shuffle()),
# and comparison with baseline models trained on other variables (train_models(baselines = )).

#' Performance of the whole pipeline with shuffled training labels
#'
#' Trains the models again with the same arguments as \code{train_models()} (all models, tuning and model selection),
#' after shuffling the outcome of the training samples, and records the cross-validation AUROC (survival: C-index) of
#' the selected model and, with \code{test_data}, its test AUROC. Shuffled labels carry no information, so these values
#' show the performance reached by chance by the whole pipeline: with many features and few samples, the best of
#' many models tuned on many hyperparameters can reach a high cross-validation AUROC on noise.
#'
#' The labels are shuffled among all the training samples, or within each cohort when \code{batch_var} was given to
#' \code{train_models()} (the number of positives, or of events, of each cohort stays the same). Survival times and
#' events are shuffled together. The labels are shuffled 100 times; each shuffle runs the whole training, so this
#' takes 100 times the time of \code{train_models()}. With 100 shuffles the smallest p-value is 1/101 (about 0.01);
#' a p-value to report would need 1000 shuffles.
#'
#' @param res Output of \code{train_models()}. Its arguments are stored with it and used again (baselines excepted).
#' @param features_train The training features given to \code{train_models()}.
#' @param test_data Optional test features, as in \code{compute_prediction()}.
#' @param target_var,time_var,event_var Outcome of the test samples, as in \code{compute_prediction()} (only with
#'   \code{test_data}).
#'
#' @return A list with:
#' \describe{
#'   \item{\code{Summary}}{One row per metric (\code{CV_AUROC}, \code{Test_AUROC}; survival \code{CV_CINDEX},
#'     \code{Test_CINDEX}): the \code{Observed} value of \code{res}, the mean, SD, 2.5th, 50th and 97.5th percentiles
#'     of the values with shuffled labels (\code{Null_mean}, \code{Null_SD}, \code{Null_lower}, \code{Null_median},
#'     \code{Null_upper}) and \code{Pvalue}, the share of shuffles at least as good as the observed value,
#'     \code{(1 + #shuffles >= observed) / (100 + 1)}.}
#'   \item{\code{Null_distribution}}{One row per shuffle: \code{Shuffle}, the model selected (\code{Selected_model})
#'     and its values.}
#' }
#' When every model predicts the same value for all the samples (no model can be selected), the pipeline predicts a
#' constant: the shuffle gets an AUROC of 0.5 and \code{Selected_model = "none"}. A shuffle whose training fails for
#' another reason is kept with \code{NA} values, with a warning. Draw it with
#' \code{plot_label_shuffle()}.
#'
#' @details The shuffles come from the random numbers of the session: call \code{set.seed()} before this function.
#'   The observed values are those of the selected model of \code{res}; in each shuffle, the model is selected as
#'   \code{train_models()} does (by its \code{metric}).
#'
#' @examples
#' \dontrun{
#' # 100 trainings: takes a few minutes
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123)
#' train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
#' res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
#'                     task_type = "classification", positive_class = "1",
#'                     methods = "LASSO", k_folds = 3, n_rep = 1)
#' shuffled <- compute_label_shuffle(res, X[train_idx, ], test_data = X[-train_idx, ],
#'                                   target_var = y[-train_idx])
#' shuffled$Summary
#' plot_label_shuffle(shuffled)
#' }
#' @export
compute_label_shuffle <- function(res, features_train, test_data = NULL, target_var = NULL, time_var = NULL,
                                  event_var = NULL) {
  label_shuffle(res, features_train, test_data, target_var, time_var, event_var, n_shuffles = 100)
}

#' Body of compute_label_shuffle()
#'
#' Internal: the same with a number of shuffles (100 in \code{compute_label_shuffle()}; fewer in the tests).
#'
#' @inheritParams compute_label_shuffle
#' @param n_shuffles Number of shuffles.
#' @return See \code{compute_label_shuffle()}.
#' @keywords internal
label_shuffle <- function(res, features_train, test_data, target_var, time_var, event_var, n_shuffles) {
  args <- attr(res, "arguments")
  if (!inherits(res, "pipeml_fit") || is.null(args)) stop("`res` must be the output of train_models().\n")
  survival <- attr(res, "task_type") == "survival"
  n <- length(if (survival) args$time_var else args$target_var)
  if (NROW(features_train) != n) {
    stop("`features_train` must be the training features given to train_models() (", n, " samples).\n")
  }
  if (!is.null(test_data)) {
    if (survival && (is.null(time_var) || is.null(event_var))) stop("Give `time_var` and `event_var` of the test samples.\n")
    if (!survival && is.null(target_var)) stop("Give `target_var` of the test samples.\n")
    check_sample_vectors(test_data, target_var = target_var, time_var = time_var, event_var = event_var,
                         data_name = "`test_data`")
  }
  args$features_train <- features_train
  args$output_dir <- NULL
  metric <- if (survival) "CINDEX" else "AUROC"

  cv_value <- function(fit) fit$CV_metrics[[paste0("Mean_", metric)]][fit$CV_metrics$model == selected_model_name(fit)]
  test_value <- function(fit) {
    if (is.null(test_data)) return(NA_real_)
    score <- unname(stats::predict(fit, test_data))
    if (survival) return(survival::concordancefit(survival::Surv(time_var, as.numeric(event_var)), score,
                                                  reverse = TRUE)$concordance)
    auroc_rank(score, target_var == fit$Model$Positive_class)
  }

  # Shuffled row order of the outcome, within each cohort if there are cohorts
  groups <- if (is.null(args$batch_var)) rep(1, n) else args$batch_var
  null <- lapply(seq_len(n_shuffles), function(s) {
    message("Shuffle ", s, " of ", n_shuffles)
    idx <- seq_len(n)
    for (g in split(seq_len(n), groups)) idx[g] <- g[sample.int(length(g))]
    shuffled <- args
    for (name in c("target_var", "time_var", "event_var")) {
      if (!is.null(args[[name]])) shuffled[[name]] <- unname(args[[name]][idx])
    }
    fit <- tryCatch({
      utils::capture.output(fit <- suppressWarnings(suppressMessages(do.call(train_models, shuffled))))
      fit
    }, error = function(e) {
      # Every model predicts the same value: no signal, the pipeline predicts a constant (AUROC 0.5)
      if (grepl("every model predicts the same value", conditionMessage(e))) return("constant")
      warning("Shuffle ", s, " failed: ", conditionMessage(e), call. = FALSE)
      NULL
    })
    if (identical(fit, "constant")) {
      return(data.frame(Shuffle = s, Selected_model = "none", CV = 0.5, Test = if (is.null(test_data)) NA_real_ else 0.5))
    }
    if (is.null(fit)) return(data.frame(Shuffle = s, Selected_model = NA_character_, CV = NA_real_, Test = NA_real_))
    data.frame(Shuffle = s, Selected_model = selected_model_name(fit), CV = cv_value(fit), Test = test_value(fit))
  })
  null <- do.call(rbind, null)
  metrics <- paste0(c("CV_", "Test_"), metric)
  names(null)[3:4] <- metrics
  observed <- c(cv_value(res), test_value(res))
  if (is.null(test_data)) {
    null <- null[, 1:3]
    metrics <- metrics[1]
    observed <- observed[1]
  }
  summary <- data.frame(Metric = metrics, Observed = observed, row.names = NULL)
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
#' Histogram of the cross-validation (and test) AUROC or C-index of the shuffles of \code{compute_label_shuffle()},
#' with the observed value of the model (blue line); the panel titles give the observed value and its p-value. The dashed line is 0.5, a random prediction.
#'
#' @param x Output of \code{compute_label_shuffle()}.
#' @return A ggplot object.
#' @examples
#' # See ?compute_label_shuffle
#' @export
plot_label_shuffle <- function(x) {
  if (is.null(x$Null_distribution)) stop("`x` must be the output of compute_label_shuffle().\n")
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
#' Bars of the test AUROC (survival: C-index) of the main model and of each baseline of
#' \code{train_models(baselines = )}, with their 95% bootstrap intervals, and the difference between the main model
#' and each baseline with its p-value. For survival, also the Kaplan-Meier curves of the low-risk and high-risk test
#' samples of each model (split at the threshold of each model, as in \code{compute_prediction()}). For
#' \code{compute_lodo()}, one panel per held-out cohort, and the mean over the cohorts (\code{Pooled}).
#'
#' @param x Output of \code{compute_prediction()} or \code{compute_lodo()} for models trained with
#'   \code{baselines}.
#' @return A ggplot object; for survival, a list with \code{CINDEX} (the bars) and \code{KM} (the Kaplan-Meier
#'   curves, one panel per model).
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
#' plot_baselines(pred)
#' @export
plot_baselines <- function(x) {
  table <- x$Baseline_comparison
  if (is.null(table)) {
    stop("`x` must be the output of compute_prediction() or compute_lodo() for models trained with ",
         "train_models(baselines = ).\n")
  }
  groups <- attr(table, "risk_groups")
  if (is.null(table$Cohort)) table$Cohort <- "Test set"
  table$Cohort <- factor(table$Cohort, levels = unique(table$Cohort))
  table$Model <- factor(table$Model, levels = unique(table$Model))
  table$label <- ifelse(is.na(table$Difference), "",
                        paste0("Diff. ", sprintf("%+.2f", table$Difference), "\np = ", signif(table$Difference_pvalue, 2)))
  bars <- ggplot2::ggplot(table, ggplot2::aes(x = Model, y = Estimate, fill = Model == "Main")) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = Lower, ymax = Upper), width = 0.2, colour = "grey20") +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_text(ggplot2::aes(y = Upper, label = label), vjust = -0.3, size = 3, colour = "black") +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#1f78b4", `FALSE` = "grey70"), guide = "none") +
    ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, 0.2))) +
    ggplot2::facet_wrap(~Cohort, nrow = 1) +
    ggplot2::labs(x = NULL, y = paste("Test", table$Metric[1]),
                  title = "Main model against the baseline models",
                  subtitle = "Error bars: 95% bootstrap interval. Diff.: main model minus baseline (paired bootstrap)") +
    ggplot2::theme_bw()
  if (is.null(groups)) return(bars)

  # Survival: Kaplan-Meier curves of the risk groups of each model
  if (is.null(groups$Cohort)) groups$Cohort <- "Test set"
  curves <- do.call(rbind, lapply(split(groups, list(groups$Cohort, groups$Model, groups$group), drop = TRUE), function(g) {
    fit <- survival::survfit(survival::Surv(time, event) ~ 1, data = g)
    data.frame(Cohort = g$Cohort[1], Model = g$Model[1], group = g$group[1],
               time = c(0, fit$time), survival = c(1, fit$surv))
  }))
  curves$Model <- factor(curves$Model, levels = levels(table$Model))
  curves$Cohort <- factor(curves$Cohort, levels = unique(groups$Cohort))
  curves$group <- factor(curves$group, levels = c("Low risk", "High risk"))
  km <- ggplot2::ggplot(curves, ggplot2::aes(x = time, y = survival, colour = group)) +
    ggplot2::geom_step() +
    ggplot2::scale_colour_manual(values = c(`Low risk` = "#2a78d6", `High risk` = "#d62a2a"), name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Time", y = "Survival probability",
                  title = "Risk groups of the main model and of the baseline models") +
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
  arguments[c("custom_features", "covariates", "baselines", "output_dir")] <- list(NULL)
  arguments$feature_selection <- "none"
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
              risk_groups = attr(t, "risk_groups"))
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
  out
}
