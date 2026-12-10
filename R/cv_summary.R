#' @title Internal: Compute Cross-Validated Metrics for ML Models
#'
#' @description
#' Internal function to summarize the cross-validated metrics of a list of trained machine learning models: mean and
#' SD across resamples (each resample weighted equally) of every metric, and optional bar plots.
#'
#' @param models Named list of trained ML models. Each model must contain a \code{$resample} data frame with the
#'   columns of \code{classification_metrics} (and, to save the plots, \code{$trainingData} with the outcome in
#'   \code{.outcome}).
#' @param AUC_type Character. Metric used to select the top-performing model: \code{"AUROC"}, \code{"AUPRC"},
#'   \code{"Brier"} or \code{"LogLoss"}.
#' @param return Logical. If \code{TRUE}, saves barplots of AUROC and AUPRC values in \code{output_dir}
#'   (\code{AUROC_CV_methods.pdf} and \code{AUPRC_CV_methods.pdf}): models sorted from best to worst,
#'   selected model highlighted, error bars of one SD and a dashed line for a random classifier
#'   ([plot_cv_metric()], also used for the survival C-index).
#' @param output_dir Character. Folder of the plots (created if needed). Default: \code{"Results"}.
#'
#' @return A list containing:
#' \describe{
#'   \item{\code{Top_model}}{Character string: the model with the best mean value of \code{AUC_type}.}
#'   \item{\code{CV_metrics}}{Data frame with one row per model: \code{model}, then the mean and SD across resamples of
#'     every metric (\code{Mean_AUROC}, \code{SD_AUROC}, \code{Mean_AUPRC}, ...), sorted by \code{AUC_type} (Brier
#'     and LogLoss: the lower, the better; ties: a base model before the stacked ensemble).}
#' }
#'
#' @keywords internal
compute_cv_AUC = function(models, AUC_type = "AUROC", return = TRUE, output_dir = "Results"){

  if(!(AUC_type %in% classification_metrics)){
    stop("AUC type provided is not one of: ", paste(classification_metrics, collapse = ", "))
  }

  # Metrics of each resample of each model (the resample matrix holds the tuned configuration)
  resamples <- do.call(rbind, lapply(names(models), function(name) {
    data.frame(model = name, models[[name]]$resample[intersect(classification_metrics, names(models[[name]]$resample))])
  }))

  # Mean and SD of every metric across resamples, sorted by AUC_type
  metrics <- intersect(classification_metrics, names(resamples))
  cv_metrics <- resamples %>%
    dplyr::group_by(model) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(metrics),
                                   list(Mean = ~ mean(.x, na.rm = TRUE), SD = ~ stats::sd(.x, na.rm = TRUE)),
                                   .names = "{.fn}_{.col}")) %>%
    dplyr::select(model, dplyr::all_of(as.vector(rbind(paste0("Mean_", metrics), paste0("SD_", metrics)))))
  sort_by <- cv_metrics[[paste0("Mean_", AUC_type)]]
  cv_metrics <- cv_metrics[order(if (AUC_type %in% c("Brier", "LogLoss")) sort_by else -sort_by,
                                 cv_metrics$model == "STACK"), ] # ties: the base model before the stacked ensemble
  cv_metrics <- as.data.frame(cv_metrics)
  top_model <- cv_metrics$model[1]

  if(return){
    n_resamples <- nrow(models[[1]]$resample)
    sorted <- function(metric) cv_metrics[order(-cv_metrics[[paste0("Mean_", metric)]], cv_metrics$model == "STACK"), ]

    grDevices::pdf(output_file(output_dir, "AUROC_CV_methods.pdf"), width = 10)
    plot(plot_cv_metric(sorted("AUROC"), "AUROC", chance = 0.5, selected_model = top_model, selected_by = AUC_type,
                        n_resamples = n_resamples))
    grDevices::dev.off()

    # A random classifier has an AUPRC equal to the proportion of positive samples
    grDevices::pdf(output_file(output_dir, "AUPRC_CV_methods.pdf"), width = 10)
    plot(plot_cv_metric(sorted("AUPRC"), "AUPRC", chance = mean(models[[1]]$trainingData$.outcome == "yes"),
                        selected_model = top_model, selected_by = AUC_type, n_resamples = n_resamples))
    grDevices::dev.off()
  }

  return(list("Top_model" = top_model, "CV_metrics" = cv_metrics))

}

#' Bar plot of the cross-validation performance of each model
#'
#' Internal helper used by \code{compute_cv_AUC()} (AUROC, AUPRC) and \code{compute_cv_CINDEX()} (C-index), so the
#' cross-validation plots of classification and survival look the same: models sorted from best to worst, the
#' selected model in blue, the mean of each model written above its bar, error bars of one SD (cut at 0 and 1,
#' the limits of the metrics) and a dashed line for the performance of a random prediction.
#'
#' @param res Data frame with one row per model, sorted from best to worst: \code{model},
#'   \code{Mean_<metric>} and \code{SD_<metric>}.
#' @param metric Character. Suffix of the mean and SD columns of \code{res} (\code{"AUROC"}, \code{"AUPRC"} or
#'   \code{"CINDEX"}).
#' @param chance Numeric. Value of a random prediction (dashed line).
#' @param selected_model Character. Name of the selected model (blue bar).
#' @param selected_by Character. Metric used to select the model, shown in the subtitle.
#' @param n_resamples Integer. Number of cross-validation resamples, shown in the subtitle.
#' @param label Character. Name of the metric in the title and axis. Default: \code{metric}.
#' @param wrap_names Logical. If \code{TRUE}, the model names are split at \code{"_"} over several lines (long
#'   survival model names).
#' @param chance_label Character. Name of the random prediction in the caption. Default:
#'   \code{"random classifier"}.
#'
#' @return A ggplot object.
#' @keywords internal
plot_cv_metric <- function(res, metric, chance, selected_model, selected_by, n_resamples, label = metric,
                           wrap_names = FALSE, chance_label = "random classifier") {
  df <- data.frame(model = factor(res$model, levels = res$model),
                   mean = res[[paste0("Mean_", metric)]],
                   sd = res[[paste0("SD_", metric)]])
  df$selected <- ifelse(df$model == selected_model, "selected", "other")
  df$lower <- pmax(0, df$mean - df$sd)
  df$upper <- pmin(1, df$mean + df$sd)

  ggplot2::ggplot(df, ggplot2::aes(x = .data$model, y = .data$mean)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$selected), width = 0.55) +
    ggplot2::geom_hline(yintercept = chance, linetype = "dashed", linewidth = 0.4, colour = "#52514e") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), width = 0.15, linewidth = 0.4, colour = "#0b0b0b") +
    ggplot2::geom_text(ggplot2::aes(y = .data$upper, label = sprintf("%.2f", .data$mean)), vjust = -0.7, size = 3.3, colour = "#52514e") +
    ggplot2::scale_fill_manual(values = c(selected = "#2a78d6", other = "#c3c2b7"), guide = "none") +
    ggplot2::scale_x_discrete(labels = if (wrap_names) function(x) gsub("_", "\n", x) else ggplot2::waiver()) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, by = 0.1), expand = c(0, 0)) +
    ggplot2::coord_cartesian(ylim = c(0, 1.08)) +
    ggplot2::labs(title = paste0("Cross-validation ", label, " of each model"),
                  subtitle = paste0("Mean across ", n_resamples, " resamples (error bars: +/- SD). ",
                                    "Selected model, by ", selected_by, ", in blue: ", selected_model),
                  caption = paste0("Dashed line: ", chance_label, " (", sprintf("%.2f", chance), ")"),
                  x = NULL,
                  y = paste0("Mean ", label)) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   plot.title.position = "plot",
                   plot.subtitle = ggplot2::element_text(colour = "#52514e"),
                   plot.caption = ggplot2::element_text(colour = "#52514e"),
                   panel.grid.major.x = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_line(colour = "#e1e0d9", linewidth = 0.3),
                   axis.text = ggplot2::element_text(colour = "#52514e"),
                   axis.text.x = ggplot2::element_text(size = 11))
}

#' Aggregate Cross-Validation Results for Classification or Survival Tasks
#'
#' Aggregates performance metrics from cross-validation experiments for
#' either **classification** or **survival** models.
#' This function takes the resampled predictions (per fold and
#' hyperparameter combination) and computes overall performance summaries,
#' identifies the best hyperparameter configuration, and collates
#' per-resample metrics for detailed inspection.
#'
#' @param all_loaded A nested list containing the results of cross-validation runs.
#'   Each element corresponds to a fold (resample) and holds the results of every model:
#'   \itemize{
#'     \item For classification (output of `compute_custom_k_fold_CV()`): `all_loaded[[fold]][[param]][[model]][[1]]`
#'       is a data frame with one row per test sample and hyperparameter configuration (`rowIndex`, `Resample`,
#'       `obs`, `pred`, the class probabilities, the hyperparameter values and, with tunable arguments, the
#'       feature parameters), and `[[2]]` the **names** of the model hyperparameters.
#'     \item For survival: `all_loaded[[fold]][[param]][[model]]` is a data frame with one row per test sample
#'       and hyperparameter configuration: `predictions`, the C-index of the fold repeated on each row
#'       (`c_index`), `Resample`, `model`, the hyperparameter values and, with tunable arguments, the feature
#'       parameters. A failed fit gives a single row with its error message in `fit_error`.
#'   }
#'   The `[[param]]` level only exists when the custom fold construction function has tunable
#'   arguments; otherwise the structure is `all_loaded[[fold]][[model]]`.
#' @param task Character string specifying the task type.
#'   Must be one of: `"classification"` or `"survival"`.
#'
#' @details
#' The function detects from the nesting of `all_loaded` whether the custom fold construction function had
#' tunable arguments (`has_params`). The model hyperparameters are always there; the feature parameters
#' (tunable arguments) are then handled as extra hyperparameter columns.
#'
#' For **classification** tasks:
#' \itemize{
#'   \item Binds the predictions of all folds and computes Accuracy and Kappa per resample and configuration.
#'   \item Computes their mean and SD across resamples.
#'   \item Selects the configuration with the highest mean Accuracy. This `bestTune` is only provisional:
#'     `compute_k_fold_CV()` selects it again by AUROC or AUPRC with `calculate_cv_metrics()`.
#' }
#'
#' For **survival** tasks:
#' \itemize{
#'   \item Binds the C-index rows of all folds and configurations.
#'   \item Reports the fits that failed, and the resamples where the C-index could not be computed (`NA`, e.g. a
#'     held-out fold without events), and excludes every configuration with a failed fit or an `NA` C-index in
#'     at least one resample, so all configurations are compared over the same resamples. A model without any
#'     configuration left is `NULL`.
#'   \item Computes the mean and SD of the per-resample C-index of each configuration (each resample weighted
#'     equally, as for classification).
#'   \item Selects the configuration with the highest mean C-index.
#' }
#'
#' The function is compatible with results produced by
#' [`compute_k_fold_CV_survival()`] and analogous classification CV pipelines.
#'
#' @return A list of length equal to the number of models evaluated.
#' Each element (`NULL` for a survival model without any configuration left) contains:
#' \describe{
#'   \item{`Prediction_folds`}{The rows of all folds and configurations bound together (see `all_loaded`).}
#'   \item{`Results_folds`}{One row per configuration: classification `Accuracy`, `Kappa`, `AccuracySD`,
#'     `KappaSD` (mean and SD across resamples); survival `c_index_mean` and `c_index_sd`.}
#'   \item{`bestTune`}{The selected configuration: model hyperparameters plus, with tunable arguments, the feature
#'     parameters.}
#'   \item{`Resample_matrix`}{Results of the selected configuration: classification, `Accuracy` and `Kappa` per
#'     resample; survival, its rows of `Prediction_folds` (one per test sample, with the C-index of the fold).}
#' }
#'
#'
#' @keywords internal
#'
aggregate_results <- function(all_loaded, task = c("classification", "survival")) {

  # Detect structure (whether has tunable parameters or not)
  if(task == "classification"){
    # With tunable arguments, each fold holds one list of models per parameter set; without them, one list
    # (predictions, hyperparameter names) per model. Before 2026-12-07 this was `length(all_loaded[[1]][[1]]) > 3`,
    # which was wrong with 3 models or fewer (`methods`)
    has_params <- !is.data.frame(all_loaded[[1]][[1]][[1]])
  }else{
    # With fold construction parameters, each fold holds one list of models per parameter set; without them,
    # each fold holds one data frame of results per model
    has_params <- is.list(all_loaded[[1]][[1]]) && !is.data.frame(all_loaded[[1]][[1]])
  }

  n_folds  <- length(all_loaded)
  n_models <- if (has_params) length(all_loaded[[1]][[1]]) else length(all_loaded[[1]])
  n_params <- if (has_params) length(all_loaded[[1]]) else 1

  results <- vector("list", n_models)

  # ============================================================
  # === CLASSIFICATION =========================================
  # ============================================================
  if (task == "classification") {

    for (m in seq_len(n_models)) {

      all_preds   <- NULL
      hp_cols_all <- character()

      # ---- Gather predictions across folds ----
      for (f in seq_len(n_folds)) {
        if (has_params) {
          for (p in seq_len(n_params)) {
            preds <- all_loaded[[f]][[p]][[m]][[1]]
            hp    <- all_loaded[[f]][[p]][[m]][[2]]

            if (is.null(all_preds)) {
              all_preds <- preds
            } else {
              all_preds <- dplyr::bind_rows(all_preds, preds)
            }

            hp_cols_all <- union(hp_cols_all, hp)
          }
        } else {
          preds <- all_loaded[[f]][[m]][[1]]
          hp    <- all_loaded[[f]][[m]][[2]]

          if (is.null(all_preds)) {
            all_preds <- preds
          } else {
            all_preds <- dplyr::bind_rows(all_preds, preds)
          }

          hp_cols_all <- union(hp_cols_all, hp)
        }
      }

      rownames(all_preds) <- NULL

      if(has_params){
        # Add any extra columns if present
        extra_cols <- setdiff(
          names(all_preds),
          c("rowIndex", "Resample", "obs", "pred", "no", "yes", hp_cols_all)
        )
        if (length(extra_cols) > 0) {
          hp_cols_all <- c(hp_cols_all, extra_cols)
        }
      }

      # ---- Compute metrics per resample ----
      results_matrix <- all_preds %>%
        dplyr::group_by(dplyr::across(dplyr::all_of(hp_cols_all)), Resample) %>%
        dplyr::summarise(
          metrics = list(calculate_accuracy_kappa_resample(obs, pred)),
          .groups = "drop"
        ) %>%
        tidyr::unnest_wider(metrics) %>%
        dplyr::group_by(dplyr::across(dplyr::all_of(hp_cols_all))) %>%
        dplyr::summarise(
          Accuracy   = mean(.data$Accuracy_resample),
          Kappa      = mean(.data$Kappa_resample),
          AccuracySD = stats::sd(.data$Accuracy_resample),
          KappaSD    = stats::sd(.data$Kappa_resample),
          .groups = "keep"
        )

      # ---- Select best hyperparameters ----
      best_row <- results_matrix %>%
        dplyr::ungroup() %>%
        dplyr::arrange(dplyr::desc(Accuracy)) %>%
        dplyr::slice_max(Accuracy, n = 1, with_ties = FALSE)

      besttune <- best_row %>% dplyr::select(dplyr::all_of(hp_cols_all))

      # ---- Compute resample summaries for besttune ----
      resample_df <- all_preds %>%
        dplyr::inner_join(besttune, by = hp_cols_all) %>%
        dplyr::group_by(Resample) %>%
        dplyr::summarise(
          metrics = list(calculate_accuracy_kappa_resample(obs, pred)),
          .groups = "drop"
        ) %>%
        tidyr::unnest_wider(metrics) %>%
        dplyr::rename(
          Accuracy = Accuracy_resample,
          Kappa = Kappa_resample
        ) %>%
        dplyr::select(Accuracy, Kappa, Resample) %>%
        dplyr::arrange(Resample)

      results[[m]] <- list(
        Prediction_folds = all_preds,
        Results_folds    = results_matrix,
        bestTune         = besttune,
        Resample_matrix  = resample_df
      )
    }

    return(results)
  }

  # ============================================================
  # === SURVIVAL ===============================================
  # ============================================================
  if (task == "survival") {

    for (m in seq_len(n_models)) {

      all_preds   <- NULL
      hp_cols_all <- character()

      # ---- Gather predictions ----
      for (f in seq_len(n_folds)) {
        if (has_params) {
          for (p in seq_len(n_params)) {
            preds <- all_loaded[[f]][[p]][[m]]
            hp_cols <- setdiff(names(preds), c("predictions", "Resample", "rowIndex", "model", "c_index", "fit_error"))
            all_preds <- dplyr::bind_rows(all_preds, preds)
            hp_cols_all <- union(hp_cols_all, hp_cols)
          }
        } else {
          preds <- all_loaded[[f]][[m]]
          hp_cols <- setdiff(names(preds), c("predictions", "Resample",  "rowIndex", "model", "c_index", "fit_error"))
          all_preds <- dplyr::bind_rows(all_preds, preds)
          hp_cols_all <- union(hp_cols_all, hp_cols)
        }
      }

      rownames(all_preds) <- NULL

      # A C-index that could not be computed (NA, e.g. no event in the held-out fold) is handled as a failed fit
      if (!is.null(all_preds) && nrow(all_preds) > 0) {
        if (!"fit_error" %in% names(all_preds)) all_preds$fit_error <- NA_character_
        all_preds$fit_error[is.na(all_preds$fit_error) & is.na(all_preds$c_index)] <-
          "C-index is NA (e.g. no event in the held-out fold)"
      }

      # Failed fits (compute_ml_survival() returned an error, or NA C-index): report them, and exclude every
      # configuration that failed in at least one resample, since its C-index would be summarized over fewer resamples
      if (!is.null(all_preds) && "fit_error" %in% names(all_preds)) {
        failed <- all_preds[!is.na(all_preds$fit_error), , drop = FALSE]
        if (nrow(failed) > 0) {
          if (length(hp_cols_all) > 0) {
            failed_configs <- dplyr::distinct(failed, dplyr::across(dplyr::all_of(hp_cols_all)))
            all_preds <- dplyr::anti_join(all_preds, failed_configs, by = hp_cols_all)
          } else {
            failed_configs <- failed[1, , drop = FALSE]
            all_preds <- all_preds[0, , drop = FALSE]
          }
          n_failed <- nrow(dplyr::distinct(failed, Resample, dplyr::across(dplyr::all_of(hp_cols_all)))) # fits, not rows
          message(sprintf("Model %s: %d fit(s) failed; %d hyperparameter configuration(s) excluded%s. Error: %s",
                          failed$model[1], n_failed, nrow(failed_configs),
                          if (nrow(all_preds) == 0) " (no configuration left: model excluded)" else "",
                          paste(utils::head(unique(failed$fit_error), 3), collapse = " | ")))
        }
        all_preds$fit_error <- NULL
      }

      if (!is.null(all_preds) && nrow(all_preds) > 0){
        # ---- Summarize performance per hyperparameter configuration ----
        # One C-index per resample, then the mean across resamples: every fold weighs the same
        results_matrix <- all_preds %>%
          dplyr::distinct(dplyr::across(dplyr::all_of(hp_cols_all)), Resample, c_index) %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(hp_cols_all))) %>%
          dplyr::summarise(c_index_mean = mean(c_index), c_index_sd = stats::sd(c_index), .groups = "drop") %>%
          dplyr::arrange(dplyr::desc(c_index_mean))

        # ---- Select best configuration (first row: results_matrix is sorted) ----
        best_row <- results_matrix[1, , drop = FALSE]

        besttune <- best_row %>% dplyr::select(dplyr::all_of(hp_cols_all))

        # ---- Compute per-fold for best config ----
        if(length(hp_cols_all)>0){
          resample_df <- all_preds %>%
            dplyr::inner_join(besttune, by = hp_cols_all) %>%
            dplyr::arrange(Resample)
        }else{
          resample_df = all_preds %>%
            dplyr::arrange(Resample)
        }

        # ---- Store results ----
        results[[m]] <- list(
          Prediction_folds = all_preds,
          Results_folds    = results_matrix,
          bestTune         = besttune,
          Resample_matrix  = resample_df
        )
      }else{
        results[m] <- list(NULL) # results[[m]] <- NULL would delete the element and shift the next models
      }
    }

    return(results)
  }
}


#' Summarize and Visualize C-index from Survival Model Cross-Validation (Internal)
#'
#' Aggregates and visualizes C-index (concordance index) results from
#' cross-validation of multiple survival models. Computes the mean and SD of
#' the per-resample C-index of each model, identifies the top-performing model,
#' and optionally generates a bar plot summarizing performance.
#'
#' @param models Named list of survival model objects (from [aggregate_results()]). Each element contains
#'   a `Resample_matrix` data frame with one row per test sample of each resample (for the selected
#'   configuration), with columns:
#'   \describe{
#'     \item{`c_index`}{C-index of the resample, repeated on each of its rows.}
#'     \item{`Resample`}{Resample identifier (e.g., "Fold1.Rep1").}
#'   }
#'   Excluded models are `NULL` and are ignored.
#' @param output_dir Character. Folder of the plot (created if needed). Default: \code{"Results"}.
#' @param plot_results Logical (default = TRUE). If `TRUE`, saves a bar plot of the mean C-index +/- SD
#'   of each model, with the same layout as the classification AUROC/AUPRC plots ([plot_cv_metric()]): models
#'   sorted from best to worst, selected model in blue, values above the bars and a dashed line at 0.5 (random
#'   prediction).
#'
#' @details
#' - The mean and SD are computed over one C-index per resample, so every resample weighs the same, as for the
#'   classification metrics.
#' - Models without cross-validation results (excluded because they could not be fitted) are ignored.
#' - The optional plot displays model performance with error bars +/- SD (see `plot_results`).
#'
#' @return A list with:
#' \describe{
#'   \item{`CINDEX_summary`}{Tibble with one row per model (`model`, `Mean_CINDEX`, `SD_CINDEX`), sorted from
#'     best to worst.}
#'   \item{`All_folds`}{Tibble with the rows of all models (`model`, `c_index`, `Resample`): one row per test sample
#'     of each resample.}
#'   \item{`Top_model`}{Character string of the model with the highest mean C-index.}
#' }
#'
#' @seealso [aggregate_results()], [predict_and_evaluate_survival()]
#' @keywords internal
compute_cv_CINDEX <- function(models, plot_results = TRUE, output_dir = "Results"){
  # Step 1: Extract C-index values per fold from all models
  # ---------------------------------------------------------------------------
  # Each element in `models` must contain $resample with columns:
  #   - CINDEX: C-index of each resample (e.g., per fold)
  #   - Resample: fold identifier (e.g., "Fold1", "Fold2", ...)
  #
  res_cindex <- purrr::map_df(names(models), function(m) {
    model_obj <- models[[m]]
    if (!is.null(model_obj$resample) && "CINDEX" %in% colnames(model_obj$resample)) {
      tibble::tibble(
        model = m,
        c_index = model_obj$resample$CINDEX,
        Resample = model_obj$resample$Resample
      )
    } else {
      tibble::tibble(model = m, c_index = NA_real_, Resample = NA_character_)
    }
  })

  # Remove missing values (in case some models failed)
  res_cindex <- res_cindex %>% dplyr::filter(!is.na(c_index))

  # ---------------------------------------------------------------------------
  # Step 2: Summarize performance statistics per model
  # ---------------------------------------------------------------------------
  # One C-index per resample, then the mean across resamples
  summary_cindex <- res_cindex %>%
    dplyr::distinct(model, Resample, c_index) %>%
    dplyr::group_by(model) %>%
    dplyr::summarise(Mean_CINDEX = mean(c_index), SD_CINDEX = stats::sd(c_index), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(Mean_CINDEX), model == "STACK")

  # ---------------------------------------------------------------------------
  # Step 3: Optional plotting
  # ---------------------------------------------------------------------------
  if (plot_results) {

    # Same plot as the classification AUROC/AUPRC plots (plot_cv_metric()); a random prediction has a C-index of 0.5
    grDevices::pdf(output_file(output_dir, "CINDEX_CV_methods.pdf"), width = 10)
    plot(plot_cv_metric(summary_cindex, "CINDEX", chance = 0.5, selected_model = summary_cindex$model[1],
                        selected_by = "C-index", n_resamples = length(unique(res_cindex$Resample)),
                        label = "C-index", wrap_names = TRUE, chance_label = "random prediction"))
    grDevices::dev.off()
  }

  # ---------------------------------------------------------------------------
  # Step 4: Identify top-performing model
  # ---------------------------------------------------------------------------
  top_model <- summary_cindex$model[1] # sorted by decreasing C-index

  # ---------------------------------------------------------------------------
  # Step 5: Return structured summary
  # ---------------------------------------------------------------------------
  return(list(CINDEX_summary = summary_cindex, All_folds = res_cindex, Top_model = top_model))
}


#' Compare the cross-validation performance of the trained models
#'
#' Leaderboard of the models trained by \code{train_models()}, with the uncertainty of their cross-validation
#' performance: is the selected model really better than the others, and is each model better than chance?
#'
#' @param res Output of \code{train_models()}.
#' @param metric Character (classification). Metric compared across models: one of \code{"AUROC"}, \code{"AUPRC"},
#'   \code{"Brier"} or \code{"LogLoss"} (see \code{train_models()}). \code{NULL} (default): the metric used to select the model. Survival models are compared
#'   by their C-index.
#'
#' @details
#' \strong{Difference with the selected model.} For each resample, the metric of each model minus that of the model
#' selected by \code{train_models()} (\code{res$Model}, or the one chosen with \code{select_model()}). The resamples
#' share most of their training samples, so their values are correlated and a paired t-test would be too optimistic:
#' the corrected resampled t-test of Nadeau and Bengio (2003) multiplies the variance of the mean difference by
#' \code{1/J + n_test/n_train} instead of \code{1/J} (\code{J} resamples, \code{n_test} and \code{n_train} the mean
#' number of validation and training samples of a resample). A p-value above 0.05 means the data cannot tell the two
#' models apart.
#'
#' \strong{Chance level.} AUROC (survival: C-index) of the out-of-fold predictions of each model (with its selected
#' hyperparameters, mean over the repeats for each sample), compared with the same predictions after shuffling the
#' outcomes 1000 times. \code{Chance_pvalue} is the share of the shuffles in which the best of all the models reaches
#' the observed value (max-T), so it accounts for picking the best of the models. It is always computed on the AUROC
#' (survival: C-index), whatever \code{metric}. The predictions are kept fixed, so the permutations do not repeat the
#' selection of the hyperparameters on the same resamples: some optimism remains.
#'
#' @return A data frame with one row per model, sorted from best to worst by the mean of the metric: the mean and SD
#'   of the metric across resamples (\code{Mean_<metric>}, \code{SD_<metric>}; survival \code{Mean_CINDEX},
#'   \code{SD_CINDEX}), the p-value of its difference with the selected model (\code{Difference_pvalue}; \code{NA}
#'   for the selected model; above 0.05 the data cannot tell the two models apart; the size of the difference is
#'   that of the \code{Mean_<metric>} columns), and \code{Chance_pvalue}, the permutation p-value of the model
#'   against chance (see Details).
#'
#' @references Nadeau C, Bengio Y (2003). Inference for the generalization error. Machine Learning 52, 239-281.
#'
#' @examples
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123)
#' res <- train_models(features_train = X, target_var = y, task_type = "classification",
#'                     positive_class = "1", methods = c("LASSO", "CART", "KNN"),
#'                     k_folds = 3, n_rep = 2)
#' compute_leaderboard(res)
#'
#' @export
compute_leaderboard <- function(res, metric = NULL) {
  if (!inherits(res, "pipeml_fit")) stop("`res` must be the output of train_models().\n")
  models <- res$ML_Models
  survival <- attr(res, "task_type") == "survival"
  selected <- selected_model_name(res)

  if (survival) {
    metric <- "CINDEX"
    # C-index of each model in each resample, and its out-of-fold risk scores at the selected configuration
    values <- sapply(models, function(m) {
      stats::setNames(m$resample$CINDEX, m$resample$Resample)[sort(unique(m$resample$Resample))]
    })
    oof <- sapply(models, function(m) {
      p <- oof_rows(m)
      tapply(p$risk, p$rowIndex, mean)
    })
    rows <- unique(oof_rows(models[[selected]])[c("Resample", "rowIndex")])
    training <- models[[selected]]$trainingData
    observed <- survival::Surv(training$time, training$event)[as.integer(rownames(oof))]
  } else {
    if (is.null(metric)) metric <- attr(res, "metric")
    if (!(length(metric) == 1 && metric %in% classification_metrics)) {
      stop("`metric` must be one of: ", paste(classification_metrics, collapse = ", "), ".\n")
    }
    # Metric of each model in each resample (all models have the same resamples, in the same order)
    values <- sapply(models, function(m) m$resample[[metric]])
    # Out-of-fold predictions of each model with its selected hyperparameters (and feature parameters), mean over the
    # repeats for each sample
    oof <- sapply(models, function(m) {
      p <- oof_rows(m)
      tapply(p$yes, p$rowIndex, mean)
    })
    rows <- unique(oof_rows(models[[selected]])[c("Resample", "rowIndex")])
    observed <- res$Model$trainingData$.outcome[as.integer(rownames(oof))] == "yes"
  }
  if (!is.matrix(values) || !is.matrix(oof)) stop("The models were not evaluated on the same resamples.\n")

  # Corrected resampled t-test (Nadeau and Bengio 2003) of the difference with the selected model
  n_resamples <- nrow(values)
  n_test <- mean(table(rows$Resample))
  n_train <- length(unique(rows$rowIndex)) - n_test
  difference <- values - values[, selected]
  se <- sqrt((1 / n_resamples + n_test / n_train) * apply(difference, 2, stats::var))
  p_value <- 2 * stats::pt(-abs(colMeans(difference) / se), df = n_resamples - 1)
  p_value[selected] <- NA

  chance <- compute_permutation_chance(oof, observed, n_perm = 1000)
  out <- data.frame(Model = names(models),
                    Mean = colMeans(values),
                    SD = apply(values, 2, stats::sd),
                    Difference_pvalue = p_value,
                    Chance_pvalue = chance$p_adjusted,
                    row.names = NULL)
  names(out)[2:3] <- paste0(c("Mean_", "SD_"), metric)
  # The selected model first (the reference of the differences), then the others by the metric
  out <- out[order(out$Model != selected, if (metric %in% c("Brier", "LogLoss")) out[[2]] else -out[[2]]), ]
  rownames(out) <- NULL
  out
}

#' Out-of-fold predictions of a model at its selected configuration
#'
#' Internal helper: the rows of the cross-validation predictions of a model (\code{$pred} of a caret model, or
#' \code{$pred} of a survival model) with its selected hyperparameters (\code{bestTune}) and feature
#' parameters (\code{Feature_parameters}), in every repeat.
#'
#' @param model A model of \code{res$ML_Models}.
#'
#' @return A data frame (classification: \code{yes}, \code{rowIndex}, \code{Resample}, ...; survival:
#'   \code{risk} (risk score), \code{rowIndex}, \code{Resample}, ...).
#'
#' @keywords internal
oof_rows <- function(model) {
  tune <- as.data.frame(model$bestTune)
  if (!is.null(model$Feature_parameters)) tune <- cbind(tune, model$Feature_parameters)
  pred <- as.data.frame(model$pred)
  if (ncol(tune) == 0) return(pred)
  dplyr::semi_join(pred, tune, by = names(tune))
}
