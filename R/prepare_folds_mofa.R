# MOFA factors computed inside each fold (added 2026-12-11). MOFA2 learns the factors on the training samples;
# every sample (training and new) gets the posterior mean of its factors given the learned weights.

#' MOFA factors computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the factors of a
#' multi-omics factor analysis (MOFA2) of one or several views (omics layers) of the features, learned on the
#' training samples of each fold. MOFA learns the weights of each view (features x factors) on the training samples,
#' with the features centred on the training means (and each view scaled with \code{scale_views}). The factor values
#' of every sample, training or new, are then the posterior mean of its factors given these weights,
#' \code{(W'TW + I)^-1 W'T x}, where \code{x} are its centred features and \code{T} the precision of each feature
#' (inverse of the variance of its training residuals): the same computation for all the samples, and a new sample
#' does not depend on the others. Missing values are allowed (left out of the sums). Requires the MOFA2 package
#' (which runs mofapy2 through basilisk).
#'
#' The features are numeric, samples x features (all the views side by side).
#'
#' @param views Named list of character vectors: column names of the features, one element per view (e.g.
#'   \code{list(rna = genes, methylation = cpgs)}). Default: one view with all the features.
#' @param n_factors Integer. Maximum number of factors (MOFA drops the factors that explain little variance). Default 10.
#' @param scale_views Logical; whether each view is scaled to unit variance (\code{scale_views} of MOFA). Default
#'   FALSE.
#' @param tunable Named list of candidate values of \code{n_factors} or \code{scale_views}, tuned with the models
#'   (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features}, \code{weights} (features x factors), \code{center},
#'   \code{scale}, \code{precision} and \code{Z} (MOFA's factors of the training samples).
#'
#' @examples
#' \dontrun{
#' res <- train_models(cbind(rna, methylation), target_var = response, task_type = "classification",
#'                     positive_class = "R",
#'                     custom_features = prepare_mofa_folds(views = list(rna = colnames(rna),
#'                                                                       methylation = colnames(methylation))))
#' compute_prediction(res, cbind(rna_test, methylation_test), target_var = response_test)
#' }
#'
#' @export
prepare_mofa_folds <- function(views = NULL, n_factors = 10, scale_views = FALSE, tunable = list()) {
  check_tunable(tunable, c("n_factors", "scale_views"), "prepare_mofa_folds")
  require_package("MOFA2", "MOFA2")
  if (!is.null(views) && (!is.list(views) || is.null(names(views)) || any(duplicated(unlist(views))))) {
    stop("`views` must be a named list of column names, each column in one view only.")
  }
  fixed <- list(n_factors = n_factors, scale_views = scale_views)
  fold_features(
    fit = function(x, n_factors, scale_views) {
      x <- as.matrix(x)
      v <- if (is.null(views)) list(view1 = colnames(x)) else views
      missing <- setdiff(unlist(v), colnames(x))
      if (length(missing) > 0) stop(length(missing), " columns of `views` are not features, e.g. ", missing[1], ".")
      x <- x[, unlist(v), drop = FALSE]
      center <- colMeans(x, na.rm = TRUE)
      xc <- sweep(x, 2, center)
      scale <- stats::setNames(rep(1, ncol(x)), colnames(x))
      if (scale_views) for (m in names(v)) scale[v[[m]]] <- stats::sd(xc[, v[[m]]], na.rm = TRUE)
      xs <- sweep(xc, 2, scale, "/")
      obj <- MOFA2::create_mofa(lapply(v, function(cols) t(xs[, cols, drop = FALSE])))
      data_opts <- MOFA2::get_default_data_options(obj)
      model_opts <- MOFA2::get_default_model_options(obj)
      model_opts$num_factors <- n_factors
      train_opts <- MOFA2::get_default_training_options(obj)
      train_opts$seed <- sample.int(1e6, 1)
      train_opts$verbose <- FALSE
      utils::capture.output(model <- suppressMessages(suppressWarnings({
        obj <- MOFA2::prepare_mofa(obj, data_options = data_opts, model_options = model_opts,
                                   training_options = train_opts)
        MOFA2::run_mofa(obj, outfile = tempfile(fileext = ".hdf5"), use_basilisk = TRUE)
      })))
      W <- do.call(rbind, MOFA2::get_expectations(model, "W"))[colnames(x), , drop = FALSE]
      Z <- MOFA2::get_expectations(model, "Z")[[1]][rownames(x), , drop = FALSE]
      resid <- xs - Z %*% t(W)
      precision <- 1 / pmax(apply(resid, 2, stats::var, na.rm = TRUE), 1e-8)
      fitted <- list(weights = W, center = center, scale = scale, precision = precision, Z = Z)
      list(features = mofa_project(fitted, x), weights = W, center = center, scale = scale, precision = precision,
           Z = Z)
    },
    project = function(fitted, x) mofa_project(fitted, x),
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' Factor values of samples given MOFA weights learned on the training samples
#'
#' Internal helper of \code{prepare_mofa_folds()}: posterior mean of the factors of each sample (prior N(0, 1)),
#' with its non-missing features.
#'
#' @param fitted List with \code{weights}, \code{center}, \code{scale}, \code{precision}.
#' @param x Matrix or data frame (samples x features).
#'
#' @return Matrix (samples x factors).
#'
#' @keywords internal
mofa_project <- function(fitted, x) {
  W <- fitted$weights
  missing <- setdiff(rownames(W), colnames(x))
  if (length(missing) > 0) stop(length(missing), " features of the MOFA views are missing, e.g. ", missing[1], ".")
  xs <- sweep(sweep(as.matrix(x[, rownames(W), drop = FALSE]), 2, fitted$center), 2, fitted$scale, "/")
  out <- t(apply(xs, 1, function(v) {
    ok <- !is.na(v)
    Wt <- W[ok, , drop = FALSE] * fitted$precision[ok]
    solve(crossprod(W[ok, , drop = FALSE], Wt) + diag(ncol(W)), crossprod(Wt, v[ok]))
  }))
  if (ncol(W) == 1) out <- t(out)
  dimnames(out) <- list(rownames(x), colnames(W))
  out
}
