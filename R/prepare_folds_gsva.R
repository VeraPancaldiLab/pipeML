# Gene set scores of GSVA, ssGSEA, z-score and PLAGE computed inside each fold (added 2026-12-11). The GSVA package
# scores each sample against the other samples of the matrix it is given; here the reference is the training samples
# of the fold, so a new sample is scored against them only. Checked against GSVA::gsva() on the training samples.

#' Gene set scores (GSVA, ssGSEA, z-score, PLAGE) computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: one score per gene set and
#' sample, with the methods of the GSVA package. These scores use the other samples of the matrix (GSVA: each gene's
#' kernel density; ssGSEA: normalization by the range of the scores; z-score and PLAGE: each gene's mean and SD,
#' and PLAGE's singular vectors), so computed on all the samples at once they use the validation samples. Here they
#' are learned on the training samples of each fold, and every other sample is scored against the training samples
#' only. On the training samples the scores are those of \code{GSVA::gsva()} (default arguments, Gaussian kernel;
#' ssGSEA \code{alpha = 0.25}, normalized); GSVA scores differ by less than 0.002, because the GSVA package reads the
#' normal distribution from a table.
#'
#' The features are gene expression values on a log scale (e.g. log2(TPM + 1)), samples x genes. Genes constant in
#' the training samples are left out, as in GSVA; a gene set is scored if it has between \code{min_size} and
#' \code{max_size} of the remaining genes. The GSVA package is not needed.
#'
#' @param gene_sets Named list of gene sets (gene names as in the features).
#' @param method \code{"gsva"} (default), \code{"ssgsea"}, \code{"zscore"} or \code{"plage"}.
#' @param min_size,max_size Smallest and largest number of genes of a set. Defaults 5 and 500.
#' @param tunable Named list of candidate values of \code{method}, \code{min_size} or \code{max_size}, tuned with
#'   the models (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features} and what is needed to score new samples (\code{reference}: the
#'   training expression for GSVA; \code{range} for ssGSEA; \code{center}, \code{scale} for z-score and PLAGE;
#'   \code{loadings} for PLAGE).
#'
#' @examples
#' \dontrun{
#' res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_gsva_folds(hallmarks, method = "gsva"))
#' }
#'
#' @export
prepare_gsva_folds <- function(gene_sets, method = "gsva", min_size = 5, max_size = 500, tunable = list()) {
  if (!is.list(gene_sets) || is.null(names(gene_sets))) stop("`gene_sets` must be a named list of gene sets.")
  if (!all(unique(c(method, tunable$method)) %in% c("gsva", "ssgsea", "zscore", "plage"))) {
    stop("`method` must be \"gsva\", \"ssgsea\", \"zscore\" or \"plage\".")
  }
  fixed <- list(method = method, min_size = min_size, max_size = max_size)
  fold_features(
    fit = function(x, method, min_size, max_size) {
      x <- as.matrix(x)
      x <- x[, apply(x, 2, stats::sd) > 0, drop = FALSE]
      sets <- lapply(gene_sets, function(s) unique(intersect(s, colnames(x))))
      sets <- sets[lengths(sets) >= min_size & lengths(sets) <= max_size]
      if (length(sets) == 0) stop("No gene set has between ", min_size, " and ", max_size, " of the genes.")
      fitted <- list(method = method, genes = colnames(x), sets = sets)
      if (method == "gsva") fitted$reference <- x
      if (method %in% c("zscore", "plage")) {
        fitted$center <- colMeans(x)
        fitted$scale <- apply(x, 2, stats::sd)
      }
      if (method == "plage") {
        z <- standardize(x, fitted$center, fitted$scale)
        fitted$loadings <- lapply(sets, function(s) {
          sv <- svd(t(z[, s, drop = FALSE]), nu = 1, nv = 1)
          sv$u[, 1] / sv$d[1] # sample scores = right singular vector = z %*% u / d
        })
      }
      if (method == "ssgsea") {
        es <- ssgsea_scores(x, sets)
        fitted$range <- diff(range(es))
        return(c(list(features = es / fitted$range), fitted))
      }
      c(list(features = score_sets(fitted, x)), fitted)
    },
    project = function(fitted, x) score_sets(fitted, x),
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' Score gene sets with what was learned on the training samples
#'
#' Internal helper of \code{prepare_gsva_folds()}.
#'
#' @param fitted The fitted list of \code{prepare_gsva_folds()}.
#' @param x Matrix or data frame (samples x genes).
#'
#' @return Matrix (samples x gene sets).
#'
#' @keywords internal
score_sets <- function(fitted, x) {
  missing <- setdiff(fitted$genes, colnames(x))
  if (length(missing) > 0) stop(length(missing), " genes of the training samples are missing, e.g. ", missing[1], ".")
  x <- as.matrix(x[, fitted$genes, drop = FALSE])
  out <- switch(fitted$method,
    gsva = gsva_scores(x, fitted$reference, fitted$sets),
    ssgsea = ssgsea_scores(x, fitted$sets) / fitted$range,
    zscore = {
      z <- standardize(x, fitted$center, fitted$scale)
      vapply(fitted$sets, function(s) rowSums(z[, s, drop = FALSE]) / sqrt(length(s)), numeric(nrow(x)))
    },
    plage = {
      z <- standardize(x, fitted$center, fitted$scale)
      vapply(names(fitted$sets), function(s) as.numeric(z[, fitted$sets[[s]], drop = FALSE] %*% fitted$loadings[[s]]),
             numeric(nrow(x)))
    })
  if (!is.matrix(out)) out <- matrix(out, nrow = nrow(x), dimnames = list(NULL, names(fitted$sets)))
  dimnames(out) <- list(rownames(x), names(fitted$sets))
  out
}

#' Standardize genes with given means and SDs
#'
#' @param x Matrix (samples x genes).
#' @param center,scale Named vectors.
#'
#' @return Matrix.
#'
#' @keywords internal
standardize <- function(x, center, scale) {
  sweep(sweep(x[, names(center), drop = FALSE], 2, center), 2, scale, "/")
}

#' GSVA scores against reference samples
#'
#' Internal helper of \code{prepare_gsva_folds()}: the method of \code{GSVA::gsva()} (Gaussian kernel, bandwidth =
#' SD / 4, \code{tau = 1}, \code{mx.diff = TRUE}), with each gene's cumulative distribution estimated on the
#' reference samples.
#'
#' @param x Matrix (samples x genes) of the samples to score.
#' @param reference Matrix (samples x genes) of the training samples, same genes.
#' @param sets Named list of gene names.
#'
#' @return Matrix (samples x sets).
#'
#' @keywords internal
gsva_scores <- function(x, reference, sets) {
  p <- ncol(x)
  # kernel estimate of each gene's cumulative distribution at each sample, then log odds
  density <- vapply(seq_len(p), function(g) {
    ref <- reference[, g]
    f <- rowMeans(stats::pnorm(outer(x[, g], ref, "-") / (stats::sd(ref) / 4)))
    log(f / (1 - f))
  }, numeric(nrow(x)))
  if (!is.matrix(density)) density <- matrix(density, nrow = nrow(x))
  set_idx <- lapply(sets, match, colnames(x))
  rank_score <- abs(p - seq_len(p) + 1 - p / 2) # score of the gene at each position of the decreasing order
  out <- t(vapply(seq_len(nrow(x)), function(j) {
    pos <- integer(p)
    pos[order(density[j, ], decreasing = TRUE)] <- seq_len(p)
    vapply(set_idx, function(s) {
      k <- length(s)
      step <- rep(-1 / (p - k), p)
      w <- rank_score[pos[s]]
      step[pos[s]] <- w / sum(w)
      walk <- cumsum(step)
      max(0, walk) + min(0, walk)
    }, numeric(1))
  }, numeric(length(sets))))
  if (length(sets) == 1) out <- t(out)
  out
}

#' ssGSEA scores of each sample (not normalized)
#'
#' Internal helper of \code{prepare_gsva_folds()}: the method of \code{GSVA::gsva(method = "ssgsea")}
#' (\code{alpha = 0.25}), computed sample by sample.
#'
#' @param x Matrix (samples x genes).
#' @param sets Named list of gene names.
#'
#' @return Matrix (samples x sets).
#'
#' @keywords internal
ssgsea_scores <- function(x, sets) {
  n <- ncol(x)
  set_idx <- lapply(sets, match, colnames(x))
  out <- t(apply(x, 1, function(v) {
    r <- as.integer(rank(v, ties.method = "average"))
    ra <- abs(r)^0.25
    ranking <- order(r, decreasing = TRUE)
    pos <- integer(n)
    pos[ranking] <- seq_len(n)
    vapply(set_idx, function(s) {
      idx <- sort.int(pos[s])
      genes <- ranking[idx]
      sum(ra[genes] * (n - idx + 1)) / sum(ra[genes]) - (n * (n + 1) / 2 - sum(n - idx + 1)) / (n - length(s))
    }, numeric(1))
  }))
  if (length(sets) == 1) out <- t(out)
  colnames(out) <- names(sets)
  out
}
