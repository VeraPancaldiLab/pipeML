# Features chosen by the outcome inside each fold (added 2026-12-11): differentially expressed genes (optionally
# summarized by ORA or GSEA gene sets) and master regulators (msVIPER). All are made with fold_features().

#' Differentially expressed genes computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()} (classification): the
#' genes differentially expressed between the two classes in the training samples of each fold (limma, edgeR or
#' DESeq2), or the gene sets enriched in them (over-representation analysis or GSEA), scored in every sample. Chosen
#' with the outcome of all the samples before the cross-validation, these features would make the cross-validated
#' performance optimistic.
#'
#' \code{method = "limma"} takes expression on a log scale (e.g. log2(TPM + 1)); \code{"edgeR"} and
#' \code{"DESeq2"} take raw counts (samples x genes, all the genes: the library size of each sample is the sum of its
#' counts). With counts, the features are the log-CPM of each sample, \code{log2((count + 0.5) / (library size + 1) *
#' 1e6)}, computed from that sample only.
#'
#' With \code{enrichment = "none"}, the features are the expression of the \code{n_genes} genes with the smallest
#' p-values. With \code{"ORA"}, the \code{n_sets} gene sets with the smallest hypergeometric p-values among these
#' genes; with \code{"GSEA"}, the \code{n_sets} gene sets with the smallest \code{fgsea::fgsea()} p-values on the
#' ranking of all the genes by the DE statistic. A gene set is scored in a sample as the mean, over its DE genes
#' (ORA) or its leading-edge genes (GSEA), of the gene's expression standardized with the means and SDs of the
#' training samples, multiplied by the sign of its fold change (higher score = more like the positive class).
#'
#' @param method \code{"limma"} (default), \code{"edgeR"} or \code{"DESeq2"} (packages of the same names).
#' @param n_genes Number of DE genes (smallest p-values) used as features or for ORA. Default 50.
#' @param enrichment \code{"none"} (default), \code{"ORA"} or \code{"GSEA"} (fgsea package).
#' @param gene_sets Named list of gene sets (gene names as in the features), required with \code{enrichment}, e.g.
#'   from msigdbr. Sets with fewer than 5 of the tested genes are ignored.
#' @param n_sets Number of gene sets kept. Default 10.
#' @param tunable Named list of candidate values of \code{n_genes}, \code{n_sets}, \code{method} or
#'   \code{enrichment}, tuned with the models (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features}, \code{de} (the DE table of all the training samples),
#'   \code{genes} or \code{sets} (the genes of each set and their signs).
#'
#' @examples
#' \dontrun{
#' res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_deg_folds(enrichment = "ORA", gene_sets = hallmarks))
#' }
#'
#' @export
prepare_deg_folds <- function(method = "limma", n_genes = 50, enrichment = "none", gene_sets = NULL, n_sets = 10,
                              tunable = list()) {
  for (m in unique(c(method, tunable$method))) {
    if (!m %in% c("limma", "edgeR", "DESeq2")) stop("`method` must be \"limma\", \"edgeR\" or \"DESeq2\".")
    require_package(m, m)
  }
  enrichments <- unique(c(enrichment, tunable$enrichment))
  if (!all(enrichments %in% c("none", "ORA", "GSEA"))) stop("`enrichment` must be \"none\", \"ORA\" or \"GSEA\".")
  if (any(enrichments != "none") && (!is.list(gene_sets) || is.null(names(gene_sets)))) {
    stop("`gene_sets` (a named list of gene sets) is required with `enrichment`.")
  }
  if ("GSEA" %in% enrichments) require_package("fgsea", "fgsea")
  fixed <- list(method = method, n_genes = n_genes, enrichment = enrichment, n_sets = n_sets)
  project <- function(fitted, x) {
    expr <- if (fitted$method == "limma") as.matrix(x) else log_cpm(x, fitted$all_genes)
    if (is.null(fitted$sets)) return(expr[, fitted$genes, drop = FALSE])
    score_gene_sets(fitted, expr)
  }
  fold_features(
    fit = function(x, y, method, n_genes, enrichment, n_sets) {
      if (inherits(y, "Surv")) stop("prepare_deg_folds() is for classification.")
      de <- deg_table(as.matrix(x), y, method)
      expr <- if (method == "limma") as.matrix(x) else log_cpm(x, colnames(x))
      fitted <- list(method = method, all_genes = colnames(x), de = de)
      top <- de$gene[seq_len(min(n_genes, nrow(de)))]
      if (enrichment == "none") {
        fitted$genes <- top
      } else {
        sets <- lapply(gene_sets, intersect, de$gene)
        sets <- sets[lengths(sets) >= 5]
        if (length(sets) == 0) stop("No gene set has 5 or more of the tested genes.")
        if (enrichment == "ORA") {
          n <- nrow(de)
          p <- vapply(sets, function(s) {
            stats::phyper(length(intersect(s, top)) - 1, length(s), n - length(s), length(top), lower.tail = FALSE)
          }, numeric(1))
          keep <- names(sort(p))[seq_len(min(n_sets, length(p)))]
          genes <- lapply(sets[keep], intersect, top)
        } else {
          gsea <- suppressWarnings(fgsea::fgsea(sets, stats::setNames(de$stat, de$gene), minSize = 5))
          gsea <- gsea[order(gsea$pval), ][seq_len(min(n_sets, nrow(gsea))), ]
          genes <- stats::setNames(gsea$leadingEdge, gsea$pathway)
        }
        genes <- genes[lengths(genes) > 0]
        if (length(genes) == 0) stop("No DE gene in the gene sets.")
        names(genes) <- make.names(names(genes), unique = TRUE)
        all <- unique(unlist(genes))
        fitted$sets <- lapply(genes, function(g) stats::setNames(sign(de$logFC[match(g, de$gene)]), g))
        fitted$center <- colMeans(expr[, all, drop = FALSE])
        fitted$scale <- apply(expr[, all, drop = FALSE], 2, stats::sd)
        fitted$scale[!is.finite(fitted$scale) | fitted$scale == 0] <- 1
      }
      c(list(features = project(fitted, x)), fitted)
    },
    project = project,
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' Master regulators (msVIPER) computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()} (classification): the
#' transcription factors whose targets are most differentially expressed between the two classes in the training
#' samples of each fold (\code{viper::msviper()} on the t statistics of the genes, null model from \code{n_perm}
#' permutations of the training samples), and their activity in every sample (\code{viper::viper()}, sample by
#' sample, on the genes standardized with the means and SDs of the training samples). Requires the viper package.
#'
#' The features are gene expression values on a log scale (e.g. log2(TPM + 1)), samples x genes.
#'
#' @param network Data frame of the regulatory network, with columns \code{source} (TF), \code{target} (gene) and
#'   \code{mor} (mode of regulation, -1 to 1), e.g. \code{decoupleR::get_collectri()}.
#' @param n_tfs Number of TFs kept (smallest msVIPER p-values). Default 20.
#' @param n_perm Number of permutations of the null model. Default 1000.
#' @param min_size Minimum number of targets of a TF among the genes. Default 10.
#' @param tunable Named list of candidate values of \code{n_tfs}, \code{n_perm} or \code{min_size}, tuned with the
#'   models (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features}, \code{msviper} (NES and p-value of every TF on all the training
#'   samples) and \code{regulon} (the targets of the TFs kept).
#'
#' @examples
#' \dontrun{
#' res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_msviper_folds(network = decoupleR::get_collectri()))
#' }
#'
#' @export
prepare_msviper_folds <- function(network, n_tfs = 20, n_perm = 1000, min_size = 10, tunable = list()) {
  require_package("viper", "viper")
  if (!is.data.frame(network) || !all(c("source", "target", "mor") %in% colnames(network))) {
    stop("`network` must be a data frame with columns source, target and mor.")
  }
  fixed <- list(n_tfs = n_tfs, n_perm = n_perm, min_size = min_size)
  project <- function(fitted, x) {
    genes <- names(fitted$center)
    z <- sweep(sweep(as.matrix(x[, genes, drop = FALSE]), 2, fitted$center), 2, fitted$scale, "/")
    act <- viper::viper(t(z), fitted$regulon, method = "none", minsize = 1, verbose = FALSE)
    t(act)[, names(fitted$regulon), drop = FALSE]
  }
  fold_features(
    fit = function(x, y, n_tfs, n_perm, min_size) {
      if (inherits(y, "Surv")) stop("prepare_msviper_folds() is for classification.")
      x <- as.matrix(x)
      regulon <- as_regulon(network, colnames(x), min_size)
      if (length(regulon) == 0) stop("No TF of `network` has ", min_size, " or more targets among the genes.")
      pos <- t(x[y == "yes", , drop = FALSE])
      neg <- t(x[y == "no", , drop = FALSE])
      signature <- viper::rowTtest(pos, neg)$statistic[, 1]
      null <- viper::ttestNull(pos, neg, per = n_perm, repos = TRUE, verbose = FALSE)
      mr <- viper::msviper(signature, regulon, null, minsize = min_size, verbose = FALSE)
      table <- data.frame(TF = names(mr$es$nes), NES = mr$es$nes, pvalue = mr$es$p.value[names(mr$es$nes)])
      table <- table[order(table$pvalue), ]
      tfs <- table$TF[seq_len(min(n_tfs, nrow(table)))]
      genes <- unique(unlist(lapply(regulon[tfs], function(r) names(r$tfmode))))
      scale <- apply(x[, genes, drop = FALSE], 2, stats::sd)
      scale[!is.finite(scale) | scale == 0] <- 1
      fitted <- list(msviper = table, regulon = regulon[tfs], center = colMeans(x[, genes, drop = FALSE]),
                     scale = scale)
      c(list(features = project(fitted, x)), fitted)
    },
    project = project,
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' Differential expression between the two classes
#'
#' Internal helper of \code{prepare_deg_folds()}.
#'
#' @param x Matrix (samples x genes): log expression (limma) or raw counts (edgeR, DESeq2).
#' @param y Factor with levels \code{"no"}, \code{"yes"}.
#' @param method \code{"limma"}, \code{"edgeR"} or \code{"DESeq2"}.
#'
#' @return Data frame with \code{gene}, \code{logFC}, \code{stat} (signed statistic), \code{pvalue}, sorted by
#'   p-value.
#'
#' @keywords internal
deg_table <- function(x, y, method) {
  y <- factor(y, levels = c("no", "yes"))
  design <- stats::model.matrix(~ y)
  if (method != "limma") {
    if (any(x < 0) || any(abs(x - round(x)) > 1e-6)) stop(method, " needs raw counts (non-negative integers).")
    x <- round(x)
  }
  if (method == "limma") {
    fit <- limma::eBayes(limma::lmFit(t(x), design))
    tt <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
    de <- data.frame(gene = rownames(tt), logFC = tt$logFC, stat = tt$t, pvalue = tt$P.Value)
  } else if (method == "edgeR") {
    d <- edgeR::DGEList(t(x))
    d <- d[edgeR::filterByExpr(d, design), , keep.lib.sizes = FALSE]
    d <- edgeR::estimateDisp(edgeR::calcNormFactors(d), design)
    tt <- edgeR::glmQLFTest(edgeR::glmQLFit(d, design), coef = 2)$table
    de <- data.frame(gene = rownames(tt), logFC = tt$logFC, stat = sign(tt$logFC) * sqrt(tt$F), pvalue = tt$PValue)
  } else {
    dds <- DESeq2::DESeqDataSetFromMatrix(t(x), data.frame(y = y), ~ y)
    dds <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))
    tt <- as.data.frame(DESeq2::results(dds, name = "y_yes_vs_no"))
    de <- data.frame(gene = rownames(tt), logFC = tt$log2FoldChange, stat = tt$stat, pvalue = tt$pvalue)
    de <- de[!is.na(de$stat), ]
    de$pvalue[is.na(de$pvalue)] <- 1
  }
  de <- de[order(de$pvalue), ]
  rownames(de) <- NULL
  de
}

#' log-CPM of each sample from its own counts
#'
#' Internal helper of \code{prepare_deg_folds()}.
#'
#' @param x Counts (samples x genes).
#' @param genes All the genes of the training samples (library size = sum of their counts).
#'
#' @return Matrix (samples x genes).
#'
#' @keywords internal
log_cpm <- function(x, genes) {
  missing <- setdiff(genes, colnames(x))
  if (length(missing) > 0) stop(length(missing), " genes of the training samples are missing, e.g. ", missing[1], ".")
  x <- as.matrix(x[, genes, drop = FALSE])
  log2((x + 0.5) / (rowSums(x) + 1) * 1e6)
}

#' Score gene sets in each sample
#'
#' Internal helper of \code{prepare_deg_folds()}: mean of the standardized expression of the genes of each set,
#' multiplied by the sign of their fold change.
#'
#' @param fitted List with \code{sets} (named sign vectors), \code{center}, \code{scale}.
#' @param expr Matrix (samples x genes).
#'
#' @return Matrix (samples x sets).
#'
#' @keywords internal
score_gene_sets <- function(fitted, expr) {
  genes <- names(fitted$center)
  z <- sweep(sweep(expr[, genes, drop = FALSE], 2, fitted$center), 2, fitted$scale, "/")
  out <- vapply(fitted$sets, function(s) as.numeric(z[, names(s), drop = FALSE] %*% s) / length(s), numeric(nrow(z)))
  if (!is.matrix(out)) out <- matrix(out, nrow = nrow(z), dimnames = list(NULL, names(fitted$sets)))
  rownames(out) <- rownames(expr)
  out
}

#' Regulatory network as a viper regulon
#'
#' Internal helper of \code{prepare_msviper_folds()}.
#'
#' @param network Data frame with \code{source}, \code{target}, \code{mor}.
#' @param genes Genes measured.
#' @param min_size Minimum number of measured targets.
#'
#' @return A \code{regulon} object (list per TF of \code{tfmode} and \code{likelihood}).
#'
#' @keywords internal
as_regulon <- function(network, genes, min_size) {
  network <- network[network$target %in% genes & !duplicated(network[, c("source", "target")]), ]
  regulon <- lapply(split(network, network$source), function(n) {
    list(tfmode = stats::setNames(as.numeric(n$mor), n$target), likelihood = rep(1, nrow(n)))
  })
  regulon <- regulon[vapply(regulon, function(r) length(r$tfmode), numeric(1)) >= min_size]
  class(regulon) <- "regulon"
  regulon
}
