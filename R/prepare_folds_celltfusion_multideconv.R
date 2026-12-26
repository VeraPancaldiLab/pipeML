# Pre-built features computed inside each fold (added 2026-12-11), made with fold_features(). multideconv's own
# prepare_multideconv_folds() was removed (2026-12-17): this one replaces it. CellTFusion's old fold function is kept
# there for now.

#' Deconvolution subgroups computed inside each fold (multideconv)
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the cell type subgroups of
#' \code{multideconv::compute.deconvolution.analysis()} (deconvolution features from several methods and signatures
#' grouped by correlation), learned on the training samples of each fold, and the subgroup scores of the other
#' samples computed with \code{multideconv::replicate_deconvolution_subgroups()}. Requires the multideconv package
#' (\code{pak::pkg_install("VeraPancaldiLab/multideconv")}).
#'
#' The features are the deconvolution matrix (samples x deconvolution features, e.g. the output of
#' \code{multideconv::compute.deconvolution()}). With \code{batch_var}, it is given as \code{batch} to
#' \code{compute.deconvolution.analysis()}.
#'
#' @param cells_extra,corr,corr_type,zero_thr,cv_thr Arguments of \code{multideconv::compute.deconvolution.analysis()}:
#'   \code{cells_extra} character vector, \code{corr_type} character, the others numbers.
#' @param tunable Named list of candidate values of these arguments (e.g. \code{list(corr = c(0.6, 0.7, 0.8))}),
#'   tuned with the models (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model (\code{res$Custom_output}) has \code{features} (subgroup scores of the training
#'   samples) and \code{subgroups} (the \code{compute.deconvolution.analysis()} result on all the training samples).
#'
#' @examples
#' \dontrun{
#' res <- train_models(deconvolution, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_multideconv_folds(corr = 0.7))
#' compute_prediction(res, deconvolution_test, target_var = response_test)
#' }
#'
#' @export
prepare_multideconv_folds <- function(cells_extra = NULL, corr = 0.7, corr_type = "spearman", zero_thr = 0.9,
                                      cv_thr = 0.1, tunable = list()) {
  require_package("multideconv", "VeraPancaldiLab/multideconv")
  check_tunable(tunable, c("corr", "corr_type", "zero_thr", "cv_thr"), "prepare_multideconv_folds")
  fixed <- list(cells_extra = cells_extra, corr = corr, corr_type = corr_type, zero_thr = zero_thr, cv_thr = cv_thr)
  fixed <- fixed[setdiff(names(fixed), names(tunable))]
  fold_features(
    fit = function(x, cohort = NULL, cells_extra, corr, corr_type, zero_thr, cv_thr) {
      subgroups <- multideconv::compute.deconvolution.analysis(
        deconvolution = x, corr = corr, corr_type = corr_type, zero_thr = zero_thr, cv_thr = cv_thr,
        batch = cohort, cells_extra = cells_extra, return = FALSE, verbose = FALSE)
      list(features = subgroups[[1]], subgroups = subgroups)
    },
    project = function(fitted, x) multideconv::replicate_deconvolution_subgroups(fitted$subgroups, x),
    fixed = fixed, tunable = tunable)
}

#' CellTFusion cell groups computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the cell groups of
#' \code{CellTFusion::CellTFusion()} (cell types grouped by deconvolution and transcription factor activity), learned
#' on the training samples of each fold, and the cell group scores of the other samples computed with
#' \code{CellTFusion::compute.test.set()}. Requires the CellTFusion package
#' (\code{pak::pkg_install("VeraPancaldiLab/CellTFusion")}).
#'
#' The features are the deconvolution of the samples (samples x cell-type features, e.g. the output of
#' \code{multideconv::compute.deconvolution()}). \code{raw_counts} is only needed for training: the test samples of
#' \code{compute_prediction()} need only their deconvolution. With \code{batch_var}, it is given as \code{batch} to \code{CellTFusion()}, and the validation samples of each cohort
#' are scored on their own means and SDs (unreliable with fewer than about 10 samples per cohort and fold: prefer
#' \code{inner_cv = "leave_one_cohort_out"}).
#'
#' @param raw_counts Matrix or data frame of raw counts (genes x samples) of the training samples, with the sample names (row names of the
#'   features) as column names. Used to compute the transcription factor and pathway activities in each fold.
#' @param tfs (Optional) TF activity matrix, samples x TFs, not scaled: \code{TFs_matrix} of \code{CellTFusion()}
#'   run without \code{batch}, or \code{CellTFusion::compute.TFs.activity(scale = FALSE)}. Given, it is not computed
#'   in every fold; with \code{batch_var}, each fold z-scores it within its training cohorts, as \code{CellTFusion()}
#'   does. It must be computed from each sample alone (not z-scored on the dataset, not ARACNE without a \code{mor}
#'   column), otherwise the validation samples leak into the features.
#' @param pathways (Optional) Pathway activity matrix, samples x pathways (\code{Pathways_scores} of
#'   \code{CellTFusion()}). Only returned in the custom output: it changes no feature.
#' @param normalized,TF.collection,method,min_targets_size,universe,cancer_type Arguments of \code{CellTFusion()}
#'   for the expression and the TF activities (ignored for the TF activities when \code{tfs} is given): see
#'   \code{?CellTFusion::CellTFusion}. Same defaults.
#' @param min_module_size,corr_mod,soft_power,consensus_quantile,clustering_method Arguments of \code{CellTFusion()}
#'   for the TF network. Same defaults.
#' @param corr,corr_type,cells_extra,pval,padj,min_cluster_size Arguments of \code{CellTFusion()} for the cell
#'   groups. Same defaults.
#' @param tunable Named list of candidate values of the arguments of the TF network and of the cell groups (not
#'   \code{cells_extra}), tuned with the models (see \code{fold_features()}), e.g. \code{list(corr = c(0.6, 0.7))}.
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model (\code{res$Custom_output}) has \code{features} (cell group scores of the training
#'   samples) and \code{celltfusion} (the \code{CellTFusion()} result on all the training samples).
#'
#' @examples
#' \dontrun{
#' res <- train_models(deconv, target_var = response, task_type = "classification", positive_class = "PD",
#'                     custom_features = prepare_celltfusion_folds(raw_counts = raw_counts))
#' compute_prediction(res, deconv_test, target_var = response_test)
#' }
#'
#' @export
prepare_celltfusion_folds <- function(raw_counts, tfs = NULL, pathways = NULL, normalized = TRUE,
                                      TF.collection = "CollecTRI", method = "ulm", min_targets_size = 5,
                                      universe = NULL, cancer_type = NULL, min_module_size = 5, corr_mod = 0.9,
                                      soft_power = NULL, consensus_quantile = 0, clustering_method = "ward.D2",
                                      corr = 0.7, corr_type = "spearman", cells_extra = NULL, pval = 0.05,
                                      padj = FALSE, min_cluster_size = 3, tunable = list()) {
  require_package("CellTFusion", "VeraPancaldiLab/CellTFusion")
  check_tunable(tunable, c("min_module_size", "corr_mod", "soft_power", "consensus_quantile", "clustering_method",
                           "corr", "corr_type", "pval", "padj", "min_cluster_size"), "prepare_celltfusion_folds")
  if (!is.null(tfs) && (!is.data.frame(tfs) && !is.matrix(tfs))) {
    stop("`tfs` must be one matrix (samples x TFs) of activities not scaled, not a list per cohort.\n")
  }
  fixed <- list(normalized = normalized, TF.collection = TF.collection, method = method,
                min_targets_size = min_targets_size, universe = universe, cancer_type = cancer_type,
                min_module_size = min_module_size, corr_mod = corr_mod, soft_power = soft_power,
                consensus_quantile = consensus_quantile, clustering_method = clustering_method, corr = corr,
                corr_type = corr_type, cells_extra = cells_extra, pval = pval, padj = padj,
                min_cluster_size = min_cluster_size)
  fixed <- c(fixed[setdiff(names(fixed), names(tunable))],
             list(compute_factors = FALSE, return = FALSE, verbose = FALSE)) # latent factors are not features
  fold_features(
    fit = function(x, raw_counts, tfs = NULL, pathways = NULL, cohort = NULL, ...) {
      # With cohorts, CellTFusion() z-scores the TF activities within each cohort: done here on the training samples
      if (!is.null(tfs) && length(unique(cohort)) > 1) {
        tfs <- lapply(split.data.frame(as.data.frame(tfs), factor(cohort, levels = unique(cohort))),
                      function(t) if (nrow(t) < 3) t else as.data.frame(scale(t)))
      }
      result <- CellTFusion::CellTFusion(raw_counts = raw_counts, deconv = x, batch = cohort, tfs = tfs, pathways = pathways, ...)
      list(features = data.frame(result$Cell_groups$Cell_groups), celltfusion = result)
    },
    project = function(fitted, x, cohort = NULL) {
      groups <- if (is.null(cohort)) rep("all", nrow(x)) else as.character(cohort)
      scored <- lapply(split(seq_len(nrow(x)), groups), function(i) {
        CellTFusion::compute.test.set(fitted$celltfusion$Processed_deconvolution, fitted$celltfusion$Cell_groups,
                                      deconv_test = x[i, , drop = FALSE])
      })
      data.frame(do.call(rbind, unname(scored))[rownames(x), , drop = FALSE])
    },
    fixed = fixed, tunable = tunable,
    sample_data = c(list(raw_counts = raw_counts), if (!is.null(tfs)) list(tfs = tfs), if (!is.null(pathways)) list(pathways = pathways)))
}

#' Stop if an argument that takes no single value is given in tunable
#'
#' Internal helper of the \code{prepare_*_folds()} functions.
#'
#' @param tunable Named list given as \code{tunable}.
#' @param can_tune Names of the arguments that can be tuned.
#' @param fun Name of the function, for the error message.
#'
#' @return \code{TRUE}, invisibly.
#'
#' @keywords internal
check_tunable <- function(tunable, can_tune, fun) {
  not_tunable <- setdiff(names(tunable), can_tune)
  if (length(not_tunable) > 0) {
    stop("Not tunable in ", fun, "(): ", paste(not_tunable, collapse = ", "), ". Tunable: ",
         paste(can_tune, collapse = ", "), ".\n", call. = FALSE)
  }
  invisible(TRUE)
}

#' Stop if a suggested package is not installed
#'
#' @param package Package name.
#' @param repo GitHub repository to install it from.
#'
#' @return \code{TRUE}, invisibly.
#'
#' @keywords internal
require_package <- function(package, repo) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop("Package '", package, "' is required. Install it with pak::pkg_install(\"", repo, "\").\n", call. = FALSE)
  }
  invisible(TRUE)
}
