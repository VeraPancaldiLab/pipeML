#' Kaplan-Meier curves and time-dependent AUC of survival predictions
#'
#' Draws, for one or several survival models on test data, the Kaplan-Meier curves of the predicted risk groups
#' (with the number of samples at risk, the log-rank test and the C-index with its 95% confidence interval) and the
#' time-dependent AUC at the evaluation times of \code{compute_prediction()} (with its 95% confidence intervals). For
#' classification predictions, use \code{plot_classification_performance()}.
#'
#' The risk groups are formed from the predicted risk scores: a higher risk score means the event is expected sooner
#' (see "Survival risk score" in \code{?train_models}), so the curve of the high-risk group is expected to drop
#' faster.
#' @param x Survival output of \code{compute_prediction()} (one model), \code{compute_prediction_models()} (several
#'   models on the same test set) or \code{compute_lodo()} (several held-out cohorts). The observed times and events
#'   of the test samples are taken from \code{x}.
#' @param models Character vector. Names of the models to draw (in any case). With the output of \code{compute_prediction_models()}:
#'   \code{NULL} (default) draws all the models. With the output of \code{compute_lodo()}: a single model, drawn in
#'   every held-out cohort; with \code{cohort}, the models drawn in that cohort. Not used with the output of
#'   \code{compute_prediction()} (one model).
#' @param cohort Character. Only with the output of \code{compute_lodo()}: the name of one held-out cohort, whose predictions
#'   are drawn for every model (or the models of \code{models}). With neither \code{models} nor \code{cohort}, the
#'   selected model of each held-out cohort is drawn (\code{x$Predictions}).
#' @param n_groups Integer. Number of risk groups of the Kaplan-Meier curves (default 2). It must be at least 2 and
#'   not larger than the number of samples. With 2 groups and no \code{threshold}, the groups of
#'   \code{compute_prediction()} are drawn (\code{$Threshold_metrics$Threshold}: the threshold chosen by
#'   \code{train_models(threshold = )}, or the median risk score of the test samples). With more groups, the
#'   groups are quantiles of the predicted risk scores, labelled Low/Medium/High risk (3 groups) or Group 1 (lowest
#'   risk) to Group n (highest risk).
#' @param threshold Number. Optional risk score separating the low-risk and high-risk groups (samples with a risk score of at
#'   least \code{threshold} are high risk), the same for every model drawn. With \code{threshold},
#'   \code{n_groups} is not used. \code{NULL} (default): see \code{n_groups}.
#' @param output_dir Character. Optional folder where the plots are saved (created if needed): \code{Survival_KM.pdf}
#'   (\code{Survival_KM_<model or cohort>.pdf} with several predictions) and \code{Time_AUC.pdf}. \code{NULL}
#'   (default): nothing is saved; the plots are only returned.
#'
#' @details
#' When the predictions take few distinct values (e.g. tree-based models) and some quantiles are equal, samples
#' with the same prediction are kept in the same group. Fewer groups than \code{n_groups} can then be formed (with a
#' message). When the risk groups cannot be formed (all samples predicted with the same risk, or all on the same side
#' of the threshold), that model has no Kaplan-Meier curves (\code{NULL}, with a warning). Samples without a
#' prediction (\code{NA}) are left out of the Kaplan-Meier curves, with a message.
#'
#' @return Invisibly, a list with:
#'   \describe{
#'     \item{\code{KM}}{The Kaplan-Meier curves: a \code{km_plot} object (a list of two ggplot objects that can be
#'       customized, \code{plot}, the curves, and \code{table}, the number at risk; printing it draws both
#'       together), or with several predictions a list of them named by model or cohort.}
#'     \item{\code{AUC}}{The time-dependent AUC (ggplot object), one line per model or cohort; the dashed line is a
#'       random prediction.}
#'   }
#'
#' @seealso \code{\link{plot_classification_performance}} for classification predictions.
#'
#' @examples
#' \dontrun{
#' # res_survival: output of train_models(task_type = "survival")
#' pred <- compute_prediction(model = res_survival,
#'                            test_data = X_test,
#'                            time_var = time_test,
#'                            event_var = event_test)
#' plots <- plot_survival_performance(pred)
#' plots$KM
#' plots$AUC
#' plot_survival_performance(pred, n_groups = 3)$KM
#'
#' pred_models <- compute_prediction_models(res_survival, X_test, time_var = time_test, event_var = event_test)
#' plot_survival_performance(pred_models)$AUC # one line per model
#' }
#'
#' @export
plot_survival_performance <- function(x, models = NULL, cohort = NULL, n_groups = 2, threshold = NULL,
                                      output_dir = NULL) {
  preds <- prediction_list(x, models, cohort)
  if (is.null(preds[[1]]$Time_metrics)) {
    stop("`x` holds classification predictions: use plot_classification_performance().\n")
  }
  km <- lapply(names(preds), function(name) {
    file <- if (length(preds) == 1) "Survival_KM.pdf" else paste0("Survival_KM_", name, ".pdf")
    tryCatch(plot_km_risk_groups(preds[[name]], n_groups = n_groups,
                                 threshold = threshold, output_dir = output_dir, file = file),
             error = function(e) {
               warning(name, ": no Kaplan-Meier curves. ", conditionMessage(e), call. = FALSE)
               NULL
             })
  })
  names(km) <- names(preds)
  invisible(list(KM = if (length(preds) == 1) km[[1]] else km, AUC = plot_time_auc(preds, output_dir)$AUC))
}

#' Kaplan-Meier curves by predicted risk group
#'
#' Internal helper of \code{plot_survival_performance()} and \code{compute_prediction()}: stratifies the samples into
#' risk groups by their predicted risk scores, draws the Kaplan-Meier curves of each group with the number at risk,
#' the log-rank test and the C-index with its confidence interval.
#'
#' @param prediction The survival output of \code{compute_prediction()}: its \code{Predictions} hold the risk
#'   score and the observed \code{time} and \code{event} (1 = event, 0 = censored) of each test sample.
#' @param n_groups,threshold,output_dir As in \code{plot_survival_performance()}.
#' @param file Name of the PDF file in \code{output_dir}.
#'
#' @return Invisibly, a \code{km_plot} object.
#'
#' @keywords internal
plot_km_risk_groups <- function(prediction,
                                n_groups = 2,
                                threshold = NULL,
                                output_dir = NULL,
                                file = "Survival_KM.pdf") {

  # ---------------------------------------------------------------------------
  # Add predictions to test data
  # ---------------------------------------------------------------------------

  df_test <- data.frame(time = prediction$Predictions$time, event = prediction$Predictions$event,
                        .pred = prediction$Predictions$risk)

  cindex  <- prediction$Performance[prediction$Performance$Metric == "CINDEX", ]
  c_index <- cindex$Estimate
  c_low   <- cindex$Lower
  c_high  <- cindex$Upper

  # ---------------------------------------------------------------------------
  # Check required columns
  # ---------------------------------------------------------------------------

  required_cols <- c("time", "event", ".pred")

  if (!all(required_cols %in% names(df_test))) {
    stop("df_test must include columns: time, event, and .pred")
  }

  if (n_groups < 2) {
    stop("`n_groups` must be at least 2.\n")
  }

  # Samples without a prediction cannot be assigned to a risk group
  if (anyNA(df_test$.pred)) {
    message(sum(is.na(df_test$.pred)), " sample(s) without a prediction are left out of the Kaplan-Meier plot.")
    df_test <- df_test[!is.na(df_test$.pred), , drop = FALSE]
  }

  # Default 2 groups: the same groups as compute_prediction() (its threshold)
  if (is.null(threshold) && n_groups == 2 && !is.null(prediction$Threshold_metrics$Threshold)) {
    threshold <- prediction$Threshold_metrics$Threshold
  }
  if (!is.null(threshold)) n_groups <- 2
  if (n_groups > nrow(df_test)) {
    stop("`n_groups` (", n_groups, ") must not be larger than the number of samples with a prediction (",
         nrow(df_test), ").\n")
  }

  # ---------------------------------------------------------------------------
  # Create risk groups
  # ---------------------------------------------------------------------------

  breaks <- stats::quantile(
    df_test$.pred,
    probs = seq(0, 1, length.out = n_groups + 1),
    na.rm = TRUE
  )

  if (!is.null(threshold)) {
    group <- ifelse(df_test$.pred >= threshold, 2L, 1L)
    if (length(unique(group)) < 2) {
      stop("Risk groups cannot be formed: all samples are on the same side of the threshold (", signif(threshold, 3), ").\n")
    }
  } else if (anyDuplicated(breaks)) {
    # Few distinct predictions (e.g. tree models): some quantiles are equal. Samples with the same prediction are
    # kept in the same group, which can give fewer groups than requested
    group <- ceiling(n_groups * rank(df_test$.pred, ties.method = "average") / nrow(df_test))
    group <- match(group, sort(unique(group)))
    if (max(group) < 2) {
      stop("Risk groups cannot be formed: the model predicts the same risk for all samples.\n")
    }
    if (max(group) < n_groups) {
      message("Only ", max(group), " risk groups can be formed: the predictions take few distinct values.")
      n_groups <- max(group)
    }
  } else {
    group <- cut(df_test$.pred, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  }

  # ---------------------------------------------------------------------------
  # Risk group labels
  # ---------------------------------------------------------------------------

  labels <- if (n_groups == 2) {
    c("Low risk", "High risk")
  } else if (n_groups == 3) {
    c("Low risk", "Medium risk", "High risk")
  } else {
    paste0("Group ", seq_len(n_groups), c(" (lowest risk)", rep("", n_groups - 2), " (highest risk)"))
  }

  df_test$risk_group <- factor(group, levels = seq_len(n_groups), labels = labels)

  # ---------------------------------------------------------------------------
  # Kaplan-Meier model
  # ---------------------------------------------------------------------------

  fit_km <- survival::survfit(
    survival::Surv(time, event) ~ risk_group,
    data = df_test
  )

  # ---------------------------------------------------------------------------
  # Log-rank test
  # ---------------------------------------------------------------------------

  logrank <- survival::survdiff(
    survival::Surv(time, event) ~ risk_group,
    data = df_test
  )

  p_val <- 1 - stats::pchisq(logrank$chisq, df = length(logrank$n) - 1)

  # ---------------------------------------------------------------------------
  # Subtitle with C-index + CI
  # ---------------------------------------------------------------------------

  subtitle_text <- paste0(
    "C-index: ",
    round(c_index, 3),
    " (95% CI ",
    round(c_low, 3), "-",
    round(c_high, 3), ")",
    " | Log-rank p ",
    if (p_val < 0.001) "< 0.001" else paste0("= ", signif(p_val, 3))
  )

  # ---------------------------------------------------------------------------
  # Plot KM curves
  # ---------------------------------------------------------------------------

  # Drawn with ggplot2 rather than survminer::ggsurvplot(): survminer's dependencies (car, pbkrtest, doBy, Deriv)
  # need R >= 4.5
  palette <- if (n_groups <= 3) c("#1B9E77", "#7570B3", "#D95F02")[1:n_groups] else grDevices::hcl.colors(n_groups, "Dark 3")
  names(palette) <- labels

  # survfit() stores the curves of all groups one after the other; each curve starts at (0, 1)
  strata <- factor(sub("^risk_group=", "", rep(names(fit_km$strata), fit_km$strata)), levels = labels)
  km_data <- rbind(
    data.frame(time = 0, surv = 1, lower = 1, upper = 1, n.censor = 0, risk_group = unique(strata)),
    data.frame(time = fit_km$time, surv = fit_km$surv, lower = fit_km$lower, upper = fit_km$upper,
               n.censor = fit_km$n.censor, risk_group = strata)
  )

  # Confidence band drawn as steps, like the curve: each value holds until the next time of the same group
  band <- do.call(rbind, lapply(split(km_data, km_data$risk_group, drop = TRUE), function(d) {
    next_time <- c(d$time[-1], d$time[nrow(d)])
    data.frame(time = c(rbind(d$time, next_time)), lower = rep(d$lower, each = 2), upper = rep(d$upper, each = 2),
               risk_group = d$risk_group[1])
  }))

  x_breaks <- pretty(c(0, max(df_test$time)))

  km_plot <- ggplot2::ggplot(km_data, ggplot2::aes(x = .data$time, color = .data$risk_group, fill = .data$risk_group)) +
    ggplot2::geom_ribbon(data = band, ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         alpha = 0.2, color = NA, na.rm = TRUE) +
    ggplot2::geom_step(ggplot2::aes(y = .data$surv), linewidth = 0.8) +
    ggplot2::geom_point(data = km_data[km_data$n.censor > 0, ], ggplot2::aes(y = .data$surv), shape = 3, size = 2) +
    ggplot2::scale_color_manual(values = palette) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::scale_x_continuous(breaks = x_breaks, limits = range(x_breaks)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Time", y = "Survival probability", color = "Risk Group", fill = "Risk Group",
                  title = "Test-set Survival Performance",
                  subtitle = subtitle_text) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "top")

  # Number at risk at the time axis breaks
  at_risk <- summary(fit_km, times = x_breaks, extend = TRUE)
  risk_table <- data.frame(time = at_risk$time, n.risk = at_risk$n.risk,
                           risk_group = factor(sub("^risk_group=", "", as.character(at_risk$strata)), levels = labels))

  table_plot <- ggplot2::ggplot(risk_table, ggplot2::aes(x = .data$time, y = .data$risk_group, label = .data$n.risk,
                                                         color = .data$risk_group)) +
    ggplot2::geom_text(size = 3.5, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = palette) +
    ggplot2::scale_x_continuous(breaks = x_breaks, limits = range(x_breaks)) +
    ggplot2::scale_y_discrete(limits = rev(levels(droplevels(risk_table$risk_group)))) +
    ggplot2::labs(x = "Time", y = NULL, title = "Number at risk") +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), plot.title = ggplot2::element_text(size = 11))

  plot_obj <- structure(list(plot = km_plot, table = table_plot), class = "km_plot")

  if (!is.null(output_dir)) {
    grDevices::pdf(output_file(output_dir, file), width = 8, height = 6)
    print(plot_obj, newpage = FALSE)   # main plot + risk table together (newpage = FALSE: no blank first page)
    grDevices::dev.off()
  }

  invisible(plot_obj)

}

#' Draw the Kaplan-Meier curves and the number-at-risk table returned by plot_survival_performance()$KM
#'
#' @param x A \code{km_plot} object.
#' @param newpage Logical. Start a new page before drawing (default \code{TRUE}).
#' @param ... Not used.
#' @noRd
#' @export
print.km_plot <- function(x, newpage = TRUE, ...) {
  main <- ggplot2::ggplotGrob(x$plot)
  table <- ggplot2::ggplotGrob(x$table)
  # Same left and right margins, so that the time axes of the curves and of the table line up
  widths <- grid::unit.pmax(main$widths, table$widths)
  main$widths <- widths
  table$widths <- widths

  if (newpage) grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1, heights = grid::unit(c(3, 1), "null"))))
  grid::pushViewport(grid::viewport(layout.pos.row = 1))
  grid::grid.draw(main)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 2))
  grid::grid.draw(table)
  grid::popViewport(2)
  invisible(x)
}

#' Predict and Evaluate Survival Model Performance (Internal)
#'
#' Generates predictions from a fitted survival model and evaluates
#' performance using the Concordance Index (C-index). Handles multiple
#' prediction output types from different survival engines and standardizes
#' predictions into a comparable numeric format.
#'
#' @param model_fit A fitted survival model object (typically from `parsnip` or `workflow`).
#' @param data Data frame with the predictors and, to compute the C-index, the survival outcome columns.
#' @param outcome_col Character string specifying the survival time column of `data`. Default `NULL`.
#' @param event_col Character string specifying the event indicator column of `data`. Default `NULL`. If
#'   `outcome_col` or `event_col` is `NULL`, the C-index is not computed (`NA`): only predictions are returned.
#' @param ci Logical. If `TRUE` (default), the 95% confidence interval of the C-index is computed with
#'   [compute_cindex_ci()] (1000 bootstrap resamples). `FALSE` computes the C-index only, as cross-validation does
#'   ([compute_ml_survival()]), since its confidence interval is not used there.
#'
#' @details
#' The function attempts predictions using multiple types depending on model support:
#' \itemize{
#'   \item `"linear_pred"` - Linear predictor. `parsnip` returns it so that higher = longer survival (for Cox
#'     models, the log hazard with the sign changed); reversed internally.
#'   \item `"time"` - Expected survival time (higher = longer survival, reversed internally).
#'   \item `"survival"` - Survival probability at the median observed time of `data` (higher = better survival,
#'     reversed internally). Only tried when `outcome_col` and `event_col` are given; none of the default models
#'     needs it.
#' }
#' The C-index is computed before the predictions are reversed, since it expects higher = longer survival. The
#' returned predictions are risk scores: higher = higher risk.
#'
#' Standardizes output into a tibble with a single numeric `.pred` column.
#' Computes the C-index if outcome/event columns are provided, with its 95% confidence interval if `ci = TRUE`
#' (`compute_cindex_ci()`: percentile interval over 1000 bootstrap resamples of the samples, stratified by event,
#' drawn from the random numbers of the session).
#'
#' @return A list containing:
#' \describe{
#'   \item{`preds`}{Tibble with the risk scores in `.pred` (higher = higher risk), one row per sample of `data`.}
#'   \item{`c_index`}{The C-index (`NA` without outcome columns, `NaN` if `data` has no event).}
#'   \item{`c_index_lower`}{Lower bound of the 95% CI of the C-index (`NA` without outcome columns or with
#'     `ci = FALSE`).}
#'   \item{`c_index_upper`}{Upper bound of the 95% CI of the C-index (same).}
#' }
#'
#' @keywords internal
predict_and_evaluate_survival <- function(model_fit,
                                          data,
                                          outcome_col = NULL,
                                          event_col = NULL,
                                          ci = TRUE) {
  ensure_censored()

  # ---------------------------------------------------------------------------
  # Generate predictions on test data
  # ---------------------------------------------------------------------------
  # The code tries different prediction "types" depending on what the fitted model supports.
  #
  # 1. "linear_pred"  -> Risk score or log hazard (e.g., Cox model)
  #      - parsnip returns it with the sign changed for Cox models: higher values = longer survival
  #      - Direction: higher = better outcome (will be reversed later)
  #
  # 2. "time"         -> Expected survival time (e.g., parametric AFT models)
  #      - Higher values = longer expected lifetime
  #      - Direction: higher = better outcome (will be reversed later)
  #
  # 3. "survival"     -> Survival probability at a given evaluation time
  #      - Higher values = more likely to survive (less risk)
  #      - Direction: higher = better outcome (will be reversed later)
  #
  # The try-catch structure ensures the code works for any survival model:
  # - Try risk-based prediction first
  # - If not supported, try time-based prediction
  # - If that fails, fall back to survival probability at a fixed eval_time
  # ---------------------------------------------------------------------------

  # Stacked ensemble (build_stacked_survival()): its linear predictor, with the sign of the other models
  # (higher = longer survival, reversed below)
  if (inherits(model_fit, "pipeml_survival_stack")) {
    preds <- tibble::tibble(.pred = -stack_linear_predictor(model_fit, data))
  } else preds <- tryCatch({
    stats::predict(model_fit, new_data = data, type = "linear_pred")
  }, error = function(e1) {
    tryCatch({
      stats::predict(model_fit, new_data = data, type = "time")
    }, error = function(e2) {
      # Only try "survival" prediction if outcome/event columns exist
      if (!is.null(outcome_col) && !is.null(event_col)) {
        eval_time <- stats::median(data[[outcome_col]], na.rm = TRUE)
        stats::predict(model_fit, new_data = data, type = "survival", eval_time = eval_time)
      } else {
        stop("This model predicts neither a linear predictor nor a survival time, and survival probabilities need ",
             "the observed times (outcome_col and event_col) to choose the evaluation time.")
      }
    })
  })

  # ---------------------------------------------------------------------------
  # When the survival curve of a sample stays above 0.5, its median survival time is not reached: censored >= 0.4.0
  # predicts NA (e.g. bagged trees) and partykit predicts Inf. That sample is expected to survive longer than the
  # follow-up, so it gets the longest observed time of the training samples (the lowest risk). Without this, Inf
  # passes the NA checks and gives NaN wherever the predictions are centred or scaled (e.g. the stacked ensemble).
  if (".pred_time" %in% names(preds) && !all(is.finite(preds$.pred_time))) {
    not_finite <- !is.finite(preds$.pred_time)
    y <- workflows::extract_mold(model_fit)$outcomes[[1]]
    longest <- max(y[, "time"])
    spec <- workflows::extract_spec_parsnip(model_fit)
    warning(sprintf(paste0("%s (%s): median survival time not reached for %d of %d samples (%d NA, %d Inf); ",
                           "replaced by the longest follow-up time of the training samples (%s). These samples are ",
                           "tied at the lowest risk."),
                    class(spec)[1], spec$engine, sum(not_finite), length(not_finite),
                    sum(is.na(preds$.pred_time)), sum(is.infinite(preds$.pred_time)), signif(longest, 4)),
            call. = FALSE)
    preds$.pred_time[not_finite] <- longest
  }

  # Standardize prediction output into a numeric tibble
  # ---------------------------------------------------------------------------
  # Prediction outputs vary by engine:
  #   - Some return numeric vectors (risk scores)
  #   - Others return matrices (e.g., survival curves across time)
  #   - Some may return lists of probabilities
  #
  # This section standardizes all prediction outputs into a tibble with a
  # single numeric column `.pred`, computing the median when multiple
  # predictions per sample exist.
  #
  if ("matrix" %in% class(preds[[1]])) {
    preds <- tibble::tibble(.pred = apply(as.data.frame(preds[[1]]), 1, median, na.rm = TRUE))
  } else if (is.list(preds[[1]])) {
    # type = "survival": one small tibble per sample (.eval_time, .pred_survival) in a list column
    preds <- tibble::tibble(.pred = vapply(preds[[1]], function(x) x$.pred_survival[1], numeric(1)))
  } else if (!is.numeric(preds[[1]])) {
    preds <- tibble::tibble(.pred = apply(as.matrix(preds), 1, median, na.rm = TRUE))
  } else {
    pred_col <- names(preds)[1]
    preds <- preds %>% dplyr::rename(.pred = dplyr::all_of(pred_col))
  }

  # ---------------------------------------------------------------------------
  # Evaluate model performance using the Concordance Index (C-index) only if outcome/event are available
  # ---------------------------------------------------------------------------
  # The C-index measures how well the model ranks survival times relative to
  # true outcomes (i.e., discrimination ability). It ranges from 0.5 (random)
  # to 1 (perfect discrimination).
  #
  # yardstick::concordance_survival_vec() computes it (in compute_cindex_ci() when a confidence interval is
  # requested). It is NaN when data has no event (no comparable pair).
  #

  if (!is.null(outcome_col) && !is.null(event_col) && !ci) {

    # C-index only (cross-validation): no bootstrap
    metric_val <- yardstick::concordance_survival_vec(
      truth = survival::Surv(data[[outcome_col]], data[[event_col]]),
      estimate = preds$.pred
    )
    ci_lower <- NA_real_
    ci_upper <- NA_real_

  } else if (!is.null(outcome_col) && !is.null(event_col)) {

    df_eval <- data
    df_eval$.pred <- preds$.pred

    cindex_res <- compute_cindex_ci(
      data = df_eval,
      time_col = outcome_col,
      event_col = event_col,
      pred_col = ".pred"
    )

    metric_val <- cindex_res$c_index
    ci_lower <- cindex_res$CI_lower
    ci_upper <- cindex_res$CI_upper

  } else {

    metric_val <- NA_real_
    ci_lower <- NA_real_
    ci_upper <- NA_real_

  }

  # ---------------------------------------------------------------------------
  # Ensure direction consistency (higher = higher risk)
  # ---------------------------------------------------------------------------

  # Reverse predictions: every type is returned as "more = better survival" (parsnip also returns linear_pred
  # that way). Done after the C-index, which is computed with "more = better survival"
  preds$.pred <- -preds$.pred

  # ---------------------------------------------------------------------------
  # Return the model name and computed C-index
  # ---------------------------------------------------------------------------
  # The function returns a tibble containing the model name and the computed
  # C-index, making it easy to aggregate and compare across models and folds.
  #
  return(list(preds = preds, c_index = metric_val,
              c_index_lower = ci_lower, c_index_upper = ci_upper))

}

#' Compute Concordance Index with Bootstrap Confidence Interval (Internal)
#'
#' Computes the C-index (concordance index) for survival predictions and
#' estimates a 95% confidence interval via bootstrap resampling (percentile interval of the C-index over
#' \code{n_boot} resamples of the rows). The bootstrap is stratified by event: samples with an event and censored
#' samples are resampled separately, keeping their numbers, so every resample contains events. The predictions must be in the direction "higher = longer survival".
#'
#' @param data Data frame containing survival outcomes and predictions.
#' @param time_col Character. Name of the survival time column (default = `"time"`).
#' @param event_col Character. Name of the event indicator column (default = `"event"`).
#' @param pred_col Character. Name of the prediction column (default = `".pred"`).
#' @param n_boot Integer. Number of bootstrap iterations for CI estimation (default = 1000).
#'
#' @return A tibble with:
#' \describe{
#'   \item{c_index}{Observed C-index on the input data.}
#'   \item{CI_lower}{Lower bound of 95% bootstrap confidence interval.}
#'   \item{CI_upper}{Upper bound of 95% bootstrap confidence interval.}
#' }
#'
#' @keywords internal
compute_cindex_ci <- function(data, time_col = "time", event_col = "event",
                              pred_col = ".pred", n_boot = 1000){

  # The resamples are drawn from the random number state of the session (set.seed() is left to the user)

  # Stratified bootstrap: samples with an event and censored samples are resampled separately, keeping their
  # numbers, so every resample has events (without events the C-index is NaN, and those resamples were dropped)
  ev <- which(data[[event_col]] == 1)
  cens <- which(data[[event_col]] != 1)

  # Observed C-index
  c_index_obs <- yardstick::concordance_survival_vec(
    truth = survival::Surv(data[[time_col]], data[[event_col]]),
    estimate = data[[pred_col]]
  )

  # Bootstrap distribution
  cindex_boot <- replicate(n_boot, {

    idx <- c(ev[sample.int(length(ev), replace = TRUE)], cens[sample.int(length(cens), replace = TRUE)])

    boot_data <- data[idx, ]

    yardstick::concordance_survival_vec(
      truth = survival::Surv(boot_data[[time_col]], boot_data[[event_col]]),
      estimate = boot_data[[pred_col]]
    )

  })

  # Confidence interval
  ci <- stats::quantile(cindex_boot, probs = c(0.025, 0.975), na.rm = TRUE)

  tibble::tibble(
    c_index = c_index_obs,
    CI_lower = ci[1],
    CI_upper = ci[2]
  )
}


#' Time-dependent AUC, Brier score and integrated Brier score of survival predictions (Internal)
#'
#' Evaluates the predicted survival probabilities of a model at given times, with \pkg{yardstick}:
#' \itemize{
#'   \item AUC(t) (\code{yardstick::roc_auc_survival()}): how well the model separates the samples with an event by
#'     time t from those still event-free at t;
#'   \item Brier score at t (\code{yardstick::brier_survival()}): squared difference between the predicted survival
#'     probability at t and the observed status at t (0 = perfect; it measures calibration and discrimination);
#'   \item integrated Brier score (IBS, \code{yardstick::brier_survival_integrated()}): Brier score averaged over a
#'     grid of \code{n_grid} times from 0 to the largest of \code{eval_times}.
#' }
#' Censored samples are weighted by the inverse probability of censoring, estimated on the training samples of the
#' model (\code{parsnip::.censoring_weights_graf()}). The IBS of the Kaplan-Meier curve of the training samples (the
#' same prediction for every sample) is the reference: a useful model has a lower IBS. 95% confidence intervals come
#' from \code{n_boot} bootstrap resamples stratified by event (as \code{compute_cindex_ci()}), drawn from the random
#' numbers of the session.
#'
#' @param model_fit Fitted survival workflow (\code{$finalModel} of a survival model of \code{train_models()}).
#' @param data Data frame with the features and the columns \code{time} and \code{event} of the samples to evaluate.
#' @param train_data Training data of the model (\code{$trainingData}, with \code{time} and \code{event}).
#' @param eval_times Numeric vector of times (in the unit of \code{time}). \code{NULL}: the 25th, 50th and 75th
#'   percentiles of the event times of the training samples.
#' @param n_boot Integer. Number of bootstrap resamples. Default: 1000.
#' @param n_grid Integer. Number of times of the IBS grid. Default: 20.
#'
#' @return A list with \code{time_metrics} (data frame: \code{eval_time}, \code{auc}, \code{auc_lower},
#'   \code{auc_upper}, \code{brier}, \code{brier_lower}, \code{brier_upper}; \code{NaN} at a time without events or
#'   without event-free samples), \code{ibs}, \code{ibs_lower}, \code{ibs_upper} and \code{ibs_reference} (IBS of
#'   the Kaplan-Meier curve of the training samples) and \code{ibs_pvalue} (one-sided paired bootstrap p-value of
#'   the IBS against that reference, \code{(1 + #resamples where the model is not better) / (n_boot + 1)}).
#'
#' @keywords internal
compute_time_dependent_metrics <- function(model_fit, data, train_data, eval_times = NULL, n_boot = 1000,
                                           n_grid = 20) {
  if (is.null(eval_times)) {
    eval_times <- unname(stats::quantile(train_data$time[train_data$event == 1], c(0.25, 0.5, 0.75)))
  }
  eval_times <- sort(unique(eval_times))
  grid <- sort(unique(c(seq(0, max(eval_times), length.out = n_grid + 1)[-1], eval_times)))

  # Predicted survival probabilities at the times of the grid, with the censoring weights of each time (stacked
  # ensemble: from its baseline hazard; the censoring model of its base models, fitted on the same samples)
  if (inherits(model_fit, "pipeml_survival_stack")) {
    pred <- tibble::tibble(.pred = stack_survival(model_fit, data, grid))
    censoring <- model_fit$base[[1]]
  } else {
    pred <- stats::predict(model_fit, new_data = data, type = "survival", eval_time = grid)
    censoring <- model_fit
  }
  pred$surv <- survival::Surv(data$time, data$event)
  pred <- parsnip::.censoring_weights_graf(censoring, pred)

  # Reference: the Kaplan-Meier curve of the training samples, the same prediction for every sample
  km <- summary(survival::survfit(survival::Surv(time, event) ~ 1, data = train_data), times = grid, extend = TRUE)$surv
  reference <- pred
  reference$.pred <- lapply(pred$.pred, function(p) { p$.pred_survival <- km[match(p$.eval_time, grid)]; p })

  metrics <- function(x) {
    at_times <- x
    at_times$.pred <- lapply(x$.pred, function(p) p[p$.eval_time %in% eval_times, ])
    auc <- yardstick::roc_auc_survival(at_times, truth = surv, .pred)
    brier <- yardstick::brier_survival(at_times, truth = surv, .pred)
    ibs <- yardstick::brier_survival_integrated(x, truth = surv, .pred)
    by <- intersect("b", names(auc))
    list(time = dplyr::inner_join(auc[c(by, ".eval_time", ".estimate")], brier[c(by, ".eval_time", ".estimate")],
                                  by = c(by, ".eval_time"), suffix = c("_auc", "_brier")),
         ibs = ibs$.estimate)
  }
  estimate <- metrics(pred)

  # Stratified bootstrap (events and censored samples resampled separately), all resamples in one grouped call
  ev <- which(data$event == 1)
  cens <- which(data$event != 1)
  idx <- lapply(seq_len(n_boot), function(b) c(ev[sample.int(length(ev), replace = TRUE)],
                                               cens[sample.int(length(cens), replace = TRUE)]))
  boot <- pred[unlist(idx), ]
  boot$b <- rep(seq_len(n_boot), lengths(idx))
  boot <- metrics(dplyr::group_by(boot, b))
  # Paired bootstrap of the IBS against the Kaplan-Meier baseline (same resamples): one-sided p-value of the model
  # being no better than the baseline
  boot_reference <- reference[unlist(idx), ]
  boot_reference$b <- rep(seq_len(n_boot), lengths(idx))
  reference_ibs <- yardstick::brier_survival_integrated(dplyr::group_by(boot_reference, b), truth = surv, .pred)$.estimate
  ibs_pvalue <- (1 + sum(boot$ibs - reference_ibs >= 0, na.rm = TRUE)) / (n_boot + 1)
  q <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
  ci <- boot$time %>%
    dplyr::group_by(.eval_time) %>%
    dplyr::summarise(auc_lower = q(.estimate_auc, 0.025), auc_upper = q(.estimate_auc, 0.975),
                     brier_lower = q(.estimate_brier, 0.025), brier_upper = q(.estimate_brier, 0.975))

  time_metrics <- dplyr::inner_join(estimate$time, ci, by = ".eval_time")
  list(time_metrics = data.frame(eval_time = time_metrics$.eval_time,
                                 auc = time_metrics$.estimate_auc,
                                 auc_lower = time_metrics$auc_lower,
                                 auc_upper = time_metrics$auc_upper,
                                 brier = time_metrics$.estimate_brier,
                                 brier_lower = time_metrics$brier_lower,
                                 brier_upper = time_metrics$brier_upper),
       ibs = estimate$ibs,
       ibs_lower = q(boot$ibs, 0.025),
       ibs_upper = q(boot$ibs, 0.975),
       ibs_reference = metrics(reference)$ibs,
       ibs_pvalue = ibs_pvalue)
}

#' Hazard ratio and log-rank test of two risk groups
#'
#' Internal helper of \code{compute_prediction()} (survival).
#'
#' @param time,event Observed outcome of the samples.
#' @param high Logical: \code{TRUE} for the high-risk samples.
#' @param threshold Risk score separating the groups.
#'
#' @return A one-row data frame: \code{Threshold}, \code{N_low}, \code{N_high}, hazard ratio of the high-risk group
#'   (\code{HR}, Cox model) with its 95% confidence interval (\code{HR_lower}, \code{HR_upper}) and log-rank p-value
#'   (\code{Logrank_pvalue}); \code{NA} when a group is empty.
#'
#' @keywords internal
risk_group_metrics <- function(time, event, high, threshold) {
  out <- data.frame(Threshold = threshold, N_low = sum(!high), N_high = sum(high), HR = NA_real_, HR_lower = NA_real_,
                    HR_upper = NA_real_, Logrank_pvalue = NA_real_)
  if (length(unique(high)) < 2 || sum(event) == 0) return(out)
  fit <- tryCatch(suppressWarnings(survival::coxph(survival::Surv(time, event) ~ high)), error = function(e) NULL)
  if (!is.null(fit)) {
    out$HR <- exp(stats::coef(fit)[[1]])
    out[c("HR_lower", "HR_upper")] <- exp(stats::confint(fit))[1, ]
  }
  logrank <- survival::survdiff(survival::Surv(time, event) ~ high)
  out$Logrank_pvalue <- 1 - stats::pchisq(logrank$chisq, df = 1)
  out
}
