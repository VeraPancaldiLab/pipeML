# Gene set scores of GSVA, ssGSEA, z-score and PLAGE computed inside each fold (added 2026-12-11). The GSVA package
# scores each sample against the other samples of the matrix it is given; here the reference is the training samples
# of the fold, so a new sample is scored against them only. method = "gsva" calls GSVA::gsva() (training samples
# alone, then the training samples plus one new sample at a time; user's decision, 2026-12-11); the other methods are
# computed here with the training values. Checked against GSVA::gsva() on the training samples.

#' Gene set scores (GSVA, ssGSEA, z-score, PLAGE) computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: one score per gene set and
#' sample, with the methods of the GSVA package. These scores use the other samples of the matrix (GSVA: each gene's
#' kernel density; ssGSEA: normalization by the range of the scores; z-score and PLAGE: each gene's mean and SD,
#' and PLAGE's singular vectors), so computed on all the samples at once they use the validation samples. Here they
#' are learned on the training samples of each fold, and every other sample is scored against the training samples
#' only:
#' \itemize{
#'   \item \code{"gsva"}: \code{GSVA::gsva()} (Gaussian kernel) on the training samples gives their scores; each
#'     other sample is scored by \code{GSVA::gsva()} on the training samples plus that sample alone, so its score
#'     does not depend on the other new samples (one GSVA run per new sample). Requires the GSVA package.
#'   \item \code{"ssgsea"}, \code{"zscore"}, \code{"plage"}: computed here, with the training range of the ssGSEA
#'     scores, the training mean and SD of each gene, and PLAGE's singular vectors of the training samples. On the
#'     training samples the scores are those of \code{GSVA::gsva()} (ssGSEA \code{alpha = 0.25}, normalized).
#' }
#'
#' The features are gene expression values on a log scale (e.g. log2(TPM + 1)), samples x genes. Genes constant in
#' the training samples are left out, as in GSVA; a gene set is scored if it has between \code{min_size} and
#' \code{max_size} of the remaining genes.
#'
#' @param gene_sets A named list of gene sets (your own; gene names as in the features), or the name of a collection
#'   of human gene sets with HGNC symbols: \code{"KEGG"}, \code{"REACTOME"} or \code{"Hallmark"} (MSigDB, from the
#'   msigdbr package; KEGG is MSigDB's KEGG legacy collection) or \code{"PROGENy"} (the 500 top genes of each
#'   PROGENy pathway, \code{decoupleR::get_progeny()}; their weights are not used).
#' @param method Character. \code{"gsva"} (default), \code{"ssgsea"}, \code{"zscore"} or \code{"plage"}.
#' @param min_size,max_size Integers. Smallest and largest number of genes of a set. Defaults 5 and 500.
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
#' compute_prediction(res, expression_test, target_var = response_test)
#' }
#'
#' @export
prepare_gsva_folds <- function(gene_sets, method = "gsva", min_size = 5, max_size = 500, tunable = list()) {
  check_tunable(tunable, c("method", "min_size", "max_size"), "prepare_gsva_folds")
  gene_sets <- load_gene_sets(gene_sets) # a named list, or a collection loaded once, before the folds
  if (!all(unique(c(method, tunable$method)) %in% c("gsva", "ssgsea", "zscore", "plage"))) {
    stop("`method` must be \"gsva\", \"ssgsea\", \"zscore\" or \"plage\".")
  }
  if ("gsva" %in% c(method, tunable$method)) require_package("GSVA", "GSVA")
  fixed <- list(method = method, min_size = min_size, max_size = max_size)
  fold_features(
    fit = function(x, method, min_size, max_size) {
      x <- as.matrix(x)
      x <- x[, apply(x, 2, stats::sd) > 0, drop = FALSE]
      sets <- lapply(gene_sets, function(s) unique(intersect(s, colnames(x))))
      sets <- sets[lengths(sets) >= min_size & lengths(sets) <= max_size]
      if (length(sets) == 0) stop("No gene set has between ", min_size, " and ", max_size, " of the genes.")
      fitted <- list(method = method, genes = colnames(x), sets = sets)
      if (method == "gsva") {
        fitted$reference <- x
        return(c(list(features = run_gsva(x, sets)), fitted)) # GSVA on the training samples alone
      }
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
    gsva = gsva_against_reference(x, fitted$reference, fitted$sets),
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

#' GSVA scores with GSVA::gsva()
#'
#' Internal helper of \code{prepare_gsva_folds()}: \code{GSVA::gsva()} (Gaussian kernel, other arguments by default)
#' on the samples given, which are also its reference.
#'
#' @param x Matrix (samples x genes).
#' @param sets Named list of gene names.
#'
#' @return Matrix (samples x sets).
#'
#' @keywords internal
run_gsva <- function(x, sets) {
  param <- GSVA::gsvaParam(t(x), sets, kcdf = "Gaussian")
  utils::capture.output(out <- suppressMessages(suppressWarnings(GSVA::gsva(param, verbose = FALSE))))
  out <- t(as.matrix(out))[, names(sets), drop = FALSE] # GSVA 2 adds a geneSets attribute: dropped by as.matrix()/t()
  attr(out, "geneSets") <- NULL
  out
}

#' GSVA scores of new samples against the training samples
#'
#' Internal helper of \code{prepare_gsva_folds()}: each sample is scored by \code{GSVA::gsva()} on the training
#' samples plus that sample alone, so its score does not depend on the other samples scored.
#'
#' @param x Matrix (samples x genes) of the samples to score.
#' @param reference Matrix (samples x genes) of the training samples, same genes.
#' @param sets Named list of gene names.
#'
#' @return Matrix (samples x sets).
#'
#' @keywords internal
gsva_against_reference <- function(x, reference, sets) {
  rownames(reference) <- paste0("reference_", seq_len(nrow(reference))) # never the name of the new sample
  out <- t(vapply(seq_len(nrow(x)), function(j) {
    one <- x[j, , drop = FALSE]
    rownames(one) <- "new_sample"
    run_gsva(rbind(reference, one), sets)["new_sample", ]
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
