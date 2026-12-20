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
#' The features given to \code{train_models()} are the deconvolution matrix (samples x deconvolution features, e.g.
#' the output of \code{multideconv::compute.deconvolution()}). With \code{batch_var}, it is given as \code{batch} to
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
#' The features given to \code{train_models()} are the deconvolution of the samples (samples x cell types); the
#' features of new samples in \code{compute_prediction()} are computed from their deconvolution only. With
#' \code{batch_var}, it is given as \code{batch} to \code{CellTFusion()}, and the validation samples of each cohort
#' are scored on their own means and SDs (unreliable with fewer than about 10 samples per cohort and fold: prefer
#' \code{inner_cv = "leave_one_cohort_out"}).
#'
#' @param raw_counts Matrix or data frame of raw counts (genes x samples) of the training samples, with the sample names (row names of the
#'   features) as column names. Used to compute the transcription factor and pathway activities in each fold.
#' @param tunable Named list of candidate values of arguments of \code{CellTFusion()}, tuned with the models (see
#'   \code{fold_features()}).
#' @param ... Other arguments of \code{CellTFusion()} (e.g. \code{normalized}, \code{TF.collection},
#'   \code{min_module_size}, \code{corr}). \code{deconv}, \code{batch}, \code{dt}, \code{tfs} and \code{pathways}
#'   are not allowed (computed within each fold or given by pipeML). The latent factors are not computed
#'   (\code{compute_factors = FALSE}) unless given, and nothing is saved (\code{return = FALSE}).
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
prepare_celltfusion_folds <- function(raw_counts, tunable = list(), ...) {
  require_package("CellTFusion", "VeraPancaldiLab/CellTFusion")
  fixed <- list(...)
  not_allowed <- intersect(c("deconv", "batch", "dt", "tfs", "pathways", "raw_counts"), c(names(fixed), names(tunable)))
  if (length(not_allowed) > 0) {
    stop("Not allowed in prepare_celltfusion_folds(): ", paste(not_allowed, collapse = ", "),
         " (computed within each fold or given by pipeML).\n")
  }
  if (is.null(fixed$compute_factors)) fixed$compute_factors <- FALSE
  fixed$return <- FALSE
  if (is.null(fixed$verbose)) fixed$verbose <- FALSE
  fold_features(
    fit = function(x, raw_counts, cohort = NULL, ...) {
      result <- CellTFusion::CellTFusion(raw_counts = raw_counts, deconv = x, batch = cohort, ...)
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
    fixed = fixed, tunable = tunable, sample_data = list(raw_counts = raw_counts))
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
