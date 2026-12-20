# Immune response scores of easier (Lapuente-Santana et al. 2021) computed inside each fold (added 2026-12-11).
# Most scores use one sample at a time and are computed by easier once, before the folds (per_sample of
# build_fold_features(), found by sample_independent()); chemokines (PCA), Davoli_IS (ranks across
# samples) and RIR (genes centred on the cohort mean, random gene sets binned by the cohort means) use the other
# samples, so they are learned on the training samples here.

#' easier immune response scores computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the hallmarks of the
#' immune response of easier (\code{easier::compute_scores_immune_response()}). CYT, Roh_IS, IFNy, Ayers_expIS,
#' Tcell_inflamed, TLS, IMPRES and MSI use each sample alone and are computed by easier. Three scores use the other
#' samples of the cohort: chemokines (first principal component of the chemokine genes), Davoli_IS (rank of each
#' sample among the samples, per gene) and RIR (genes centred on the mean of the cohort; random gene sets matched
#' on the expression bins of the cohort). They are learned on the training samples of each fold: a new sample is
#' projected on the training principal component, ranked among the training samples, and centred and compared with
#' random gene sets drawn on the training samples. The scores of one sample alone are computed once on all the
#' training samples, before the cross-validation (they are found by computing the scores on a synthetic matrix
#' and on half of its samples: a score is of one sample alone if no sample changes); with
#' \code{scores} in \code{tunable}, those of all the candidates are always included. On the training samples the scores are those of easier (genes
#' matched by name). Requires the easier and easierData packages.
#'
#' The features are gene expression in TPM (not log-transformed), samples x genes, with HGNC symbols as column
#' names. RIR gives three features (\code{resF_down}, \code{resF_up}, \code{resF}).
#'
#' @param scores Character vector. Names of the easier scores. Default: those of \code{easier::compute_scores_immune_response()}
#'   (CYT, Roh_IS, chemokines, Davoli_IS, IFNy, Ayers_expIS, Tcell_inflamed, RIR, TLS); IMPRES and MSI can be added.
#' @param num_rounds Integer. Number of random gene sets of RIR. Default 1000, as easier.
#' @param tunable Named list of candidate values of \code{scores} or \code{num_rounds}, tuned with the models (see
#'   \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features} and what is needed to score new samples.
#'
#' @examples
#' \dontrun{
#' res <- train_models(tpm, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_easier_folds())
#' }
#'
#' @export
prepare_easier_folds <- function(scores = c("CYT", "Roh_IS", "chemokines", "Davoli_IS", "IFNy", "Ayers_expIS",
                                            "Tcell_inflamed", "RIR", "TLS"),
                                 num_rounds = 1000, tunable = list()) {
  require_package("easier", "easier")
  require_package("easierData", "easierData")
  known <- c("CYT", "Roh_IS", "chemokines", "Davoli_IS", "IFNy", "Ayers_expIS", "Tcell_inflamed", "RIR", "TLS",
             "IMPRES", "MSI")
  unknown <- setdiff(unlist(c(scores, tunable$scores)), known)
  if (length(unknown) > 0) stop("Unknown easier scores: ", paste(unknown, collapse = ", "), ".")
  signatures <- suppressMessages(easierData::get_scores_signature_genes())
  fixed <- list(scores = scores, num_rounds = num_rounds)
  # scores of one sample alone, found on a synthetic TPM matrix (computed by easier, once, before the folds)
  all_scores <- if (is.null(tunable$scores)) scores else unique(unlist(tunable$scores))
  genes <- unique(c(unlist(signatures), paste0("RND", 1:200)))
  genes <- genes[!grepl("^[0-9.]+$", genes) & genes != ""]
  synthetic <- withr::with_seed(1, matrix(2^stats::rnorm(10 * length(genes), 3, 2), 10,
                                          dimnames = list(paste0("S", 1:10), genes)))
  one_sample <- intersect(all_scores, sample_independent(function(x) run_easier(x, all_scores), synthetic))
  build_fold_features(
    fit = function(x, scores, num_rounds) {
      tpm <- t(as.matrix(x))
      log_tpm <- log2(tpm + 1)
      fitted <- list(scores = setdiff(scores, one_sample))
      if ("chemokines" %in% scores) {
        genes <- intersect(unlist(signatures$chemokines), rownames(tpm))
        pca <- stats::prcomp(t(log_tpm[genes, , drop = FALSE]), center = TRUE, scale. = TRUE)
        fitted$chemokines <- list(center = pca$center, scale = pca$scale, rotation = pca$rotation[, 1])
      }
      if ("Davoli_IS" %in% scores) {
        genes <- intersect(unlist(signatures$Davoli_IS), rownames(tpm))
        fitted$davoli <- t(log_tpm[genes, , drop = FALSE]) # training samples x genes, the reference of the ranks
      }
      if ("RIR" %in% scores) fitted$rir <- fit_rir(log_tpm, signatures$RIR, num_rounds)
      c(list(features = easier_scores(fitted, x, training = TRUE)), fitted)
    },
    project = function(fitted, x) easier_scores(fitted, x),
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable,
    per_sample = if (length(one_sample) > 0) function(x) run_easier(x, one_sample))
}

#' easier scores computed by easier
#'
#' Internal helper of \code{prepare_easier_folds()}: \code{easier::compute_scores_immune_response()}.
#'
#' @param x TPM (samples x genes).
#' @param scores Names of easier scores.
#'
#' @return Data frame (samples x scores).
#'
#' @keywords internal
run_easier <- function(x, scores) {
  tpm <- t(as.matrix(x))
  n <- ncol(tpm)
  if (n == 1) tpm <- cbind(tpm, tpm) # easier's functions need two samples or more (results of the first kept)
  utils::capture.output(s <- suppressMessages(easier::compute_scores_immune_response(
    RNA_tpm = tpm, selected_scores = scores, verbose = FALSE)))
  s <- as.data.frame(s)
  rownames(s) <- NULL
  s <- s[seq_len(n), intersect(scores, colnames(s)), drop = FALSE]
  rownames(s) <- rownames(x)
  s
}

#' easier scores of samples with what was learned on the training samples
#'
#' Internal helper of \code{prepare_easier_folds()}.
#'
#' @param fitted The fitted list of \code{prepare_easier_folds()}.
#' @param x TPM (samples x genes).
#' @param training Whether \code{x} are the training samples (Davoli_IS: ranks among themselves, as easier).
#'
#' @return Data frame (samples x scores).
#'
#' @keywords internal
easier_scores <- function(fitted, x, training = FALSE) {
  tpm <- t(as.matrix(x))
  n <- ncol(tpm)
  if (n == 1) tpm <- cbind(tpm, tpm) # easier's functions need two samples or more (results of the first kept)
  log_tpm <- log2(tpm + 1)
  out <- list()
  if (!is.null(fitted$chemokines)) {
    p <- fitted$chemokines
    z <- sweep(sweep(t(log_tpm[names(p$center), , drop = FALSE]), 2, p$center), 2, p$scale, "/")
    out$chemokines <- data.frame(chemokines = as.numeric(z %*% p$rotation))
  }
  if (!is.null(fitted$davoli)) {
    ref <- fitted$davoli
    v <- t(log_tpm[colnames(ref), , drop = FALSE])
    rank_norm <- if (training) {
      (apply(v, 2, rank) - 1) / (nrow(v) - 1)
    } else {
      # position of each sample among the training samples, per gene
      vapply(colnames(ref), function(g) {
        vapply(v[, g], function(a) (sum(ref[, g] < a) + 0.5 * sum(ref[, g] == a)) / nrow(ref), numeric(1))
      }, numeric(nrow(v)))
    }
    out$davoli <- data.frame(Davoli_IS = rowMeans(matrix(rank_norm, nrow = nrow(v))))
  }
  if (!is.null(fitted$rir)) out$rir <- score_rir(fitted$rir, log_tpm)
  if (length(out) == 0) return(data.frame(row.names = rownames(x)))
  out <- do.call(cbind, unname(lapply(out, function(d) { rownames(d) <- NULL; d })))
  out <- out[seq_len(n), intersect(c(fitted$scores, "resF_down", "resF_up", "resF"), colnames(out)), drop = FALSE]
  rownames(out) <- rownames(x)
  out
}

#' Learn RIR (resistance program) scoring on the training samples
#'
#' Internal helper of \code{prepare_easier_folds()}: easier's \code{get_OE_bulk()}, with the gene means, the
#' expression bins and the random gene sets of the training samples. The mean of the random gene set scores of a
#' sample is a weighted mean of its centred genes; the weights are kept.
#'
#' @param log_tpm log2(TPM + 1), genes x training samples.
#' @param programs Named list of gene programs (\code{easierData::get_scores_signature_genes()$RIR}).
#' @param num_rounds Number of random gene sets.
#'
#' @return List with \code{mean} (gene means) and, per program, \code{genes} and \code{random} (weights).
#'
#' @keywords internal
fit_rir <- function(log_tpm, programs, num_rounds) {
  genes_mean <- rowMeans(log_tpm)
  q1 <- stats::quantile(genes_mean, seq(from = 1 / 50, to = 1, by = 1 / 50)) # easier's discretize(n_cat = 50)
  bins <- rep(NA_integer_, length(genes_mean))
  for (i in 2:50) bins[(genes_mean >= q1[i - 1]) & (genes_mean < q1[i])] <- i
  programs <- lapply(programs, function(p) {
    b_sign <- is.element(rownames(log_tpm), p)
    if (sum(b_sign) < 2) return(NULL)
    sign_q <- table(bins[b_sign])
    B <- matrix(FALSE, nrow = length(bins), ncol = num_rounds)
    for (i in seq_along(sign_q)) {
      idx <- which(is.element(bins, names(sign_q)[i]))
      for (j in seq_len(num_rounds)) B[sample(idx, sign_q[i]), j] <- TRUE
    }
    w <- rowSums(sweep(B, 2, colSums(B), "/")) / num_rounds
    list(genes = rownames(log_tpm)[b_sign], random = stats::setNames(w[w > 0], rownames(log_tpm)[w > 0]))
  })
  list(mean = genes_mean, programs = programs)
}

#' RIR scores of samples
#'
#' Internal helper of \code{prepare_easier_folds()}: the scores of easier's \code{compute_RIR()}, with the genes
#' centred on the training means.
#'
#' @param rir Output of \code{fit_rir()}.
#' @param log_tpm log2(TPM + 1), genes x samples.
#'
#' @return Data frame with \code{resF_down}, \code{resF_up}, \code{resF}.
#'
#' @keywords internal
score_rir <- function(rir, log_tpm) {
  genes <- unique(unlist(lapply(rir$programs, function(p) c(p$genes, names(p$random)))))
  missing <- setdiff(genes, rownames(log_tpm))
  if (length(missing) > 0) stop(length(missing), " genes of the RIR programs are missing, e.g. ", missing[1], ".")
  z <- log_tpm[genes, , drop = FALSE] - rir$mean[genes]
  s <- vapply(rir$programs, function(p) {
    if (is.null(p)) return(rep(0, ncol(z)))
    colMeans(z[p$genes, , drop = FALSE]) - as.numeric(p$random %*% z[names(p$random), , drop = FALSE])
  }, numeric(ncol(z)))
  if (!is.matrix(s)) s <- matrix(s, nrow = ncol(z), dimnames = list(NULL, names(rir$programs)))
  res_up <- rowMeans(s[, c("trt.up", "exc.up", "exc.seed.up"), drop = FALSE])
  res_down <- rowMeans(s[, c("trt.down", "exc.down", "exc.seed.down"), drop = FALSE])
  up <- res_up + s[, "fnc.up"]
  down <- res_down + s[, "fnc.down"]
  data.frame(resF_down = down, resF_up = up, resF = up - down)
}
