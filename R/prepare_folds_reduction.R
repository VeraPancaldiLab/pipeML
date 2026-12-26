# Dimension reduction and co-expression modules computed inside each fold (added 2026-12-11): PCA, NMF, WGCNA and
# WTCNA (CellTFusion's TF co-activity modules). All are made with fold_features().

#' Principal components computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the principal components
#' of the features, learned on the training samples of each fold (\code{stats::prcomp()}; features constant in these
#' samples are left out), and the other samples
#' projected on them. Computed on all the samples before the cross-validation, the components would be defined with
#' the validation samples too.
#'
#' The features are numeric, samples x features.
#'
#' @param n_components Integer. Number of components kept. Default 5.
#' @param scale Logical; whether each feature is scaled to unit variance (with the SD of the training samples) before
#'   the PCA. Default TRUE.
#' @param tunable Named list of candidate values of \code{n_components} or \code{scale}, tuned with the models (see
#'   \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features} and \code{pca} (the \code{prcomp} object).
#'
#' @examples
#' \donttest{
#' data <- pipeML::data_example_classification
#' X <- data[, setdiff(colnames(data), "target")]
#' train <- seq_len(400)
#' set.seed(123)
#' res <- train_models(X[train, ], target_var = data$target[train], task_type = "classification",
#'                     positive_class = "1", methods = "LASSO", k_folds = 3, n_rep = 1,
#'                     custom_features = prepare_pca_folds(n_components = 3))
#' compute_prediction(res, X[-train, ], target_var = data$target[-train])
#' }
#'
#' @export
prepare_pca_folds <- function(n_components = 5, scale = TRUE, tunable = list()) {
  check_tunable(tunable, c("n_components", "scale"), "prepare_pca_folds")
  fixed <- list(n_components = n_components, scale = scale)
  fold_features(
    fit = function(x, n_components, scale) {
      x <- as.matrix(x)
      x <- x[, apply(x, 2, stats::sd) > 0, drop = FALSE]   # features constant in the training samples left out
      pca <- stats::prcomp(x, center = TRUE, scale. = scale)
      n <- min(n_components, ncol(pca$x))
      list(features = pca$x[, seq_len(n), drop = FALSE], pca = pca)
    },
    project = function(fitted, x) {
      stats::predict(fitted$pca, as.matrix(x[, rownames(fitted$pca$rotation), drop = FALSE]))[, colnames(fitted$features), drop = FALSE]
    },
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' Non-negative matrix factorization computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the factors of a
#' non-negative matrix factorization (\code{NMF::nmf()}) learned on the training samples of each fold. The basis
#' (features x factors) is learned on the training samples; the factor scores of every sample (training and others)
#' are its non-negative least squares coefficients on that basis (\code{nnls::nnls()}), so the training and the new
#' samples are scored the same way. Requires the NMF and nnls packages.
#'
#' The features (samples x features) must be non-negative (e.g. expression in TPM or log2(TPM + 1), cell type proportions). Features that
#' are 0 in all the training samples of a fold are left out of its factorization.
#'
#' @param rank Integer. Number of factors. Default 5.
#' @param method Character. NMF algorithm (\code{method} of \code{NMF::nmf()}). Default \code{"brunet"}.
#' @param nrun Integer. Number of runs of the algorithm (the best fit is kept). Default 1.
#' @param seed Integer. Seed of the random starting point of NMF, the same in every fit, so that the factors do not depend on
#'   the random numbers of the session. Default 123.
#' @param tunable Named list of candidate values of \code{rank}, \code{method} or \code{nrun}, tuned with the models
#'   (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features} and \code{basis} (features x factors).
#'
#' @examples
#' \dontrun{
#' res <- train_models(tpm, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_nmf_folds(rank = 5))
#' compute_prediction(res, tpm_test, target_var = response_test)
#' }
#'
#' @export
prepare_nmf_folds <- function(rank = 5, method = "brunet", nrun = 1, seed = 123, tunable = list()) {
  check_tunable(tunable, c("rank", "method", "nrun"), "prepare_nmf_folds")
  require_package("NMF", "NMF")
  require_package("nnls", "nnls")
  fixed <- list(rank = rank, method = method, nrun = nrun, seed = seed)
  nmf_scores <- function(basis, x) {
    x <- as.matrix(x[, rownames(basis), drop = FALSE])
    if (any(x < 0, na.rm = TRUE)) stop("NMF needs non-negative features.")
    scores <- t(apply(x, 1, function(v) nnls::nnls(basis, v)$x))
    if (ncol(basis) == 1) scores <- t(scores)
    colnames(scores) <- colnames(basis)
    scores
  }
  fold_features(
    fit = function(x, rank, method, nrun, seed) {
      x <- as.matrix(x)
      if (any(x < 0, na.rm = TRUE)) stop("NMF needs non-negative features.")
      x <- x[, colSums(x) > 0, drop = FALSE]
      model <- NMF::nmf(t(x), rank = rank, method = method, nrun = nrun, seed = seed, .options = "-p")
      basis <- NMF::basis(model)
      colnames(basis) <- paste0("NMF_", seq_len(ncol(basis)))
      list(features = nmf_scores(basis, x), basis = basis)
    },
    project = function(fitted, x) nmf_scores(fitted$basis, x),
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' WGCNA co-expression modules computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the eigengenes of the
#' co-expression modules of WGCNA (\code{WGCNA::blockwiseModules()}), learned on the training samples of each fold.
#' The genes kept (the \code{n_genes} most variable), the modules and the eigengenes (first principal component of
#' the genes of each module, standardized with the means and SDs of the training samples) are learned on the
#' training samples; the other samples are projected on them. Requires the WGCNA package.
#'
#' The features are gene expression values on a log scale (e.g. log2(TPM + 1)), samples in rows.
#'
#' @param power Number or \code{NULL}. Soft-thresholding power. \code{NULL}: the lowest power whose scale-free fit R^2 reaches 0.85 on the
#'   training samples (\code{WGCNA::pickSoftThreshold()}), or the best one if none does. Default 6.
#' @param n_genes Integer. Number of most variable genes (in the training samples) used to build the network. Default 5000.
#' @param min_module_size,merge_cut_height,deep_split,network_type Arguments of \code{WGCNA::blockwiseModules()}
#'   (\code{minModuleSize}, \code{mergeCutHeight}, \code{deepSplit}, \code{networkType}): numbers, \code{network_type}
#'   character. Defaults 30, 0.25, 2 and
#'   \code{"signed"}.
#' @param tunable Named list of candidate values of these arguments, tuned with the models (see
#'   \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features}, \code{modules} (genes of each module) and \code{eigengenes}
#'   (what is needed to project new samples).
#'
#' @examples
#' \dontrun{
#' res <- train_models(log_expression, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_wgcna_folds(n_genes = 5000))
#' compute_prediction(res, log_expression_test, target_var = response_test)
#' }
#'
#' @export
prepare_wgcna_folds <- function(power = 6, n_genes = 5000, min_module_size = 30, merge_cut_height = 0.25,
                                deep_split = 2, network_type = "signed", tunable = list()) {
  check_tunable(tunable, c("power", "n_genes", "min_module_size",
                           "merge_cut_height", "deep_split", "network_type"), "prepare_wgcna_folds")
  require_package("WGCNA", "WGCNA")
  fixed <- list(power = power, n_genes = n_genes, min_module_size = min_module_size,
                merge_cut_height = merge_cut_height, deep_split = deep_split, network_type = network_type)
  fold_features(
    fit = function(x, power, n_genes, min_module_size, merge_cut_height, deep_split, network_type) {
      x <- as.matrix(x)
      variances <- apply(x, 2, stats::var)
      x <- x[, order(variances, decreasing = TRUE)[seq_len(min(n_genes, sum(variances > 0)))], drop = FALSE]
      if (is.null(power)) power <- soft_power(x, network_type)
      cor <- WGCNA::cor # blockwiseModules() finds "cor" in the caller's environment, else stats::cor
      net <-WGCNA::blockwiseModules(x, power = power, networkType = network_type, TOMType = network_type,
                                     minModuleSize = min_module_size, mergeCutHeight = merge_cut_height,
                                     deepSplit = deep_split, numericLabels = TRUE, maxBlockSize = ncol(x) + 1,
                                     saveTOMs = FALSE, verbose = 0)
      modules <- split(colnames(x), net$colors)
      modules <- modules[names(modules) != "0"] # module 0: genes in no module
      if (length(modules) == 0) stop("WGCNA found no module.")
      names(modules) <- paste0("Module_", names(modules))
      eigengenes <- fit_eigengenes(x, modules)
      list(features = project_eigengenes(eigengenes, x), modules = modules, eigengenes = eigengenes, power = power)
    },
    project = function(fitted, x) project_eigengenes(fitted$eigengenes, x),
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' TF co-activity modules (WTCNA) computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the TF modules of
#' \code{CellTFusion::compute.WTCNA()} (weighted TF co-activity network analysis), learned on the training samples
#' of each fold, and their eigengenes (first principal component of the TF activities of each module, standardized
#' with the means and SDs of the training samples), computed the same way for the training and the other samples.
#' Requires the CellTFusion package.
#'
#' The features are TF activities (samples x TFs), computed sample by sample (e.g. with decoupleR and CollecTRI),
#' which does not need to be done inside the folds. With \code{batch_var}, it is given as \code{batch} to
#' \code{compute.WTCNA()} (consensus modules across the cohorts).
#'
#' @param min_module_size,corr_mod,corr_type,soft_power,network_type,clustering_method Arguments of
#'   \code{CellTFusion::compute.WTCNA()}: \code{corr_type}, \code{network_type} and \code{clustering_method} character,
#'   the others numbers (\code{soft_power} may be \code{NULL}). Defaults 5, 0.9, \code{"spearman"}, \code{NULL} (chosen on the training
#'   samples), \code{"signed"} and \code{"ward.D2"}.
#' @param tunable Named list of candidate values of these arguments, tuned with the models (see
#'   \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features}, \code{modules} (TFs of each module), \code{eigengenes} and
#'   \code{network} (the \code{compute.WTCNA()} result).
#'
#' @examples
#' \dontrun{
#' res <- train_models(tf_activities, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_wtcna_folds())
#' compute_prediction(res, tf_activities_test, target_var = response_test)
#' }
#'
#' @export
prepare_wtcna_folds <- function(min_module_size = 5, corr_mod = 0.9, corr_type = "spearman", soft_power = NULL,
                                network_type = "signed", clustering_method = "ward.D2", tunable = list()) {
  check_tunable(tunable, c("min_module_size", "corr_mod", "corr_type", "soft_power", "network_type",
                           "clustering_method"), "prepare_wtcna_folds")
  require_package("CellTFusion", "VeraPancaldiLab/CellTFusion")
  fixed <- list(min_module_size = min_module_size, corr_mod = corr_mod, corr_type = corr_type,
                soft_power = soft_power, network_type = network_type, clustering_method = clustering_method)
  fold_features(
    fit = function(x, cohort = NULL, min_module_size, corr_mod, corr_type, soft_power, network_type,
                   clustering_method) {
      network <- CellTFusion::compute.WTCNA(tfs = as.matrix(x), batch = cohort, network_type = network_type,
                                            clustering_method = clustering_method, min_module_size = min_module_size,
                                            corr_mod = corr_mod, corr_type = corr_type, soft_power = soft_power,
                                            verbose = FALSE, return = FALSE)
      modules <- network[["TFs per module"]]
      if (length(modules) == 0) stop("compute.WTCNA() found no TF module.")
      names(modules) <- paste0("TF_module_", names(modules))
      eigengenes <- fit_eigengenes(as.matrix(x), modules)
      list(features = project_eigengenes(eigengenes, x), modules = modules, eigengenes = eigengenes,
           network = network)
    },
    project = function(fitted, x) project_eigengenes(fitted$eigengenes, x),
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' Learn the eigengene of each module on the training samples
#'
#' Internal helper of \code{prepare_wgcna_folds()} and \code{prepare_wtcna_folds()}: for each module, the means and
#' SDs of its features in the training samples and the loadings of the first principal component of the
#' standardized features, with the sign that makes the eigengene positively correlated with the mean of the module.
#'
#' @param x Matrix (samples x features) of the training samples.
#' @param modules Named list of feature names.
#'
#' @return A list with \code{center}, \code{scale} (named vectors) and \code{loadings} (list per module).
#'
#' @keywords internal
fit_eigengenes <- function(x, modules) {
  genes <- unique(unlist(modules))
  center <- colMeans(x[, genes, drop = FALSE])
  scale <- apply(x[, genes, drop = FALSE], 2, stats::sd)
  scale[!is.finite(scale) | scale == 0] <- 1
  z <- sweep(sweep(x[, genes, drop = FALSE], 2, center), 2, scale, "/")
  loadings <- lapply(modules, function(m) {
    pc <- stats::prcomp(z[, m, drop = FALSE], center = FALSE, scale. = FALSE)$rotation[, 1]
    if (stats::cor(z[, m, drop = FALSE] %*% pc, rowMeans(z[, m, drop = FALSE])) < 0) pc <- -pc
    pc
  })
  list(center = center, scale = scale, loadings = loadings)
}

#' Eigengenes of samples with the loadings learned on the training samples
#'
#' Internal helper of \code{prepare_wgcna_folds()} and \code{prepare_wtcna_folds()}.
#'
#' @param eigengenes Output of \code{fit_eigengenes()}.
#' @param x Matrix or data frame (samples x features).
#'
#' @return Matrix (samples x modules).
#'
#' @keywords internal
project_eigengenes <- function(eigengenes, x) {
  genes <- names(eigengenes$center)
  missing <- setdiff(genes, colnames(x))
  if (length(missing) > 0) stop(length(missing), " features of the modules are missing, e.g. ", missing[1], ".")
  z <- sweep(sweep(as.matrix(x[, genes, drop = FALSE]), 2, eigengenes$center), 2, eigengenes$scale, "/")
  out <- vapply(eigengenes$loadings, function(l) as.numeric(z[, names(l), drop = FALSE] %*% l), numeric(nrow(z)))
  if (!is.matrix(out)) out <- matrix(out, nrow = nrow(z), dimnames = list(NULL, names(eigengenes$loadings)))
  rownames(out) <- rownames(x)
  out
}

#' Soft-thresholding power of a WGCNA network
#'
#' Internal helper of \code{prepare_wgcna_folds()}: the lowest power whose scale-free fit R^2 reaches 0.85, or the
#' power with the best fit.
#'
#' @param x Matrix (samples x genes).
#' @param network_type Network type.
#'
#' @return A number.
#'
#' @keywords internal
soft_power <- function(x, network_type) {
  powers <- c(1:10, seq(12, 20, 2))
  utils::capture.output(fit <- suppressWarnings(WGCNA::pickSoftThreshold(x, powerVector = powers,
                                                                         networkType = network_type,
                                                                         verbose = 0))$fitIndices)
  r2 <- -sign(fit$slope) * fit$SFT.R.sq
  if (any(r2 >= 0.85, na.rm = TRUE)) fit$Power[which(r2 >= 0.85)[1]] else fit$Power[which.max(r2)]
}
