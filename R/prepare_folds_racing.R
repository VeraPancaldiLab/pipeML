# Cell-cell communication features of RaCInG computed inside each fold (added 2026-12-11). RaCInG estimates one
# expression profile per cell type by NNLS across the samples of the cohort and keeps the ligand-receptor pairs
# expressed above a threshold in these profiles; the rest (cell fractions, ligand-receptor values, kernel) is per
# sample. Here the profiles, hence the pairs, are learned on the training samples.

#' Cell-cell communication (RaCInG kernel) computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the direct communication
#' features of RaCInG's kernel method (\code{Dir_<cell type>_<cell type>}). RaCInG estimates the expression profile
#' of each cell type by non-negative least squares of the bulk expression on the cell fractions across the samples
#' of the cohort, keeps the ligand-receptor pairs whose ligand and receptor reach \code{expr_threshold} in these
#' profiles, and drops the features that are zero in a fraction \code{zero_threshold} of the samples. These steps
#' use the other samples, so they are learned on the training samples of each fold; the features of each sample are
#' then computed from its own cell fractions and ligand-receptor expression (\code{RaCInG::prepare_input_files()}
#' with the training profiles, \code{RaCInG::compute_racing_kernel()}). Requires the RaCInG package
#' (\code{pak::pkg_install("VeraPancaldiLab/RaCInG_package")}) and its dependencies.
#'
#' The features are gene expression in linear TPM, samples x genes (HGNC symbols).
#'
#' @param deconv Matrix or data frame of cell fractions of the samples (one composition, e.g. quanTIseq), samples x cell types, with the
#'   sample names as row names: it must include the new samples given to \code{compute_prediction()}. Or a function
#'   of the TPM (samples x genes) returning them, computed sample by sample (e.g. quanTIseq).
#' @param cc_network Data frame, ligand-receptor network with columns \code{source_genesymbol}, \code{target_genesymbol}; \code{NULL}:
#'   RaCInG's default (OmniPath curated, cached).
#' @param expr_threshold Number. Minimum expression (TPM) of a ligand and a receptor in the cell type profiles. Default 10.
#' @param zero_threshold Number between 0 and 1. A feature is dropped if it is zero in this fraction of the training samples or more.
#'   Default 1 (features zero in all the training samples).
#' @param tunable Named list of candidate values of \code{expr_threshold} or \code{zero_threshold}, tuned with the
#'   models (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features} and \code{profile} (expression profile of each cell type in the
#'   training samples).
#'
#' @examples
#' \dontrun{
#' res <- train_models(tpm, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_racing_folds(deconv = quantiseq_fractions))
#' compute_prediction(res, tpm_test, target_var = response_test) # quantiseq_fractions includes the test samples
#' }
#'
#' @export
prepare_racing_folds <- function(deconv, cc_network = NULL, expr_threshold = 10, zero_threshold = 1, tunable = list()) {
  check_tunable(tunable, c("expr_threshold", "zero_threshold"), "prepare_racing_folds")
  require_package("RaCInG", "VeraPancaldiLab/RaCInG_package")
  require_package("nnls", "nnls")
  if (!is.function(deconv) && (is.null(dim(deconv)) || is.null(rownames(deconv)))) {
    stop("`deconv` must be a matrix of cell fractions with the sample names as row names, or a function.")
  }
  fixed <- list(expr_threshold = expr_threshold, zero_threshold = zero_threshold)
  fractions <- function(x) {
    d <- if (is.function(deconv)) deconv(x) else {
      missing <- setdiff(rownames(x), rownames(deconv))
      if (length(missing) > 0) stop("`deconv` has no row for ", length(missing), " samples, e.g. ", missing[1], ".")
      deconv[rownames(x), , drop = FALSE]
    }
    as.matrix(d)[rownames(x), , drop = FALSE]
  }
  project <- function(fitted, x) {
    out <- racing_direct(x, fractions(x), fitted$profile, cc_network, fitted$expr_threshold)
    missing <- setdiff(fitted$columns, colnames(out))
    if (length(missing) > 0) out[missing] <- 0
    out[, fitted$columns, drop = FALSE]
  }
  fold_features(
    fit = function(x, expr_threshold, zero_threshold) {
      d <- fractions(x)
      tpm <- t(as.matrix(x))
      # RaCInG's NNLS profile of each cell type, on the training samples
      profile <- matrix(0, nrow(tpm), ncol(d), dimnames = list(rownames(tpm), colnames(d)))
      for (g in seq_len(nrow(tpm))) profile[g, ] <- stats::coef(nnls::nnls(d, tpm[g, ]))
      out <- racing_direct(x, d, as.data.frame(profile), cc_network, expr_threshold)
      columns <- colnames(out)[colMeans(out == 0) < zero_threshold]
      if (length(columns) == 0) stop("No RaCInG feature is left (all zero in the training samples).")
      list(features = out[, columns, drop = FALSE], profile = as.data.frame(profile), columns = columns,
           expr_threshold = expr_threshold)
    },
    project = project,
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' Direct communication features of RaCInG's kernel with given cell type profiles
#'
#' Internal helper of \code{prepare_racing_folds()}: \code{RaCInG::prepare_input_files()} (files in a temporary
#' folder) and \code{RaCInG::compute_racing_kernel()}, keeping every feature.
#'
#' @param x TPM (samples x genes).
#' @param d Cell fractions (samples x cell types).
#' @param profile Expression profile of each cell type (genes x cell types).
#' @param cc_network Ligand-receptor network or \code{NULL}.
#' @param expr_threshold Expression threshold of the ligands and receptors.
#'
#' @return Data frame (samples x features).
#'
#' @keywords internal
racing_direct <- function(x, d, profile, cc_network, expr_threshold) {
  n <- nrow(x)
  if (n == 1) { # RaCInG needs two samples or more; each sample is computed alone, so a copy changes nothing
    x <- rbind(x, x)
    rownames(x) <- c("sample_1", "sample_1_copy")
    d <- rbind(d, d)
    rownames(d) <- rownames(x)
  }
  dir <- tempfile("racing_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  tpm <- t(as.matrix(x))
  utils::capture.output(res <- suppressMessages(suppressWarnings({
    # through getExportedValue(): RaCInG is not declared in DESCRIPTION (checked by prepare_racing_folds())
    input <- getExportedValue("RaCInG", "prepare_input_files")(tpm, output_folder = dir, deconv = d, cc_network = cc_network,
                                                               cell_expr_profile = profile, already_normalized = TRUE,
                                                               expr_threshold = expr_threshold)
    getExportedValue("RaCInG", "compute_racing_kernel")(input_data = input, communication_type = "D", zero_threshold = Inf)
  })))
  out <- as.data.frame(res$features, check.names = FALSE)[seq_len(n), , drop = FALSE]
  rownames(out) <- rownames(x)[seq_len(n)]
  out
}
