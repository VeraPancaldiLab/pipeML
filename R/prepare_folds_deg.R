# Features chosen by the outcome inside each fold (added 2026-12-11): differentially expressed genes (optionally
# summarized by ORA or GSEA gene sets) and differentially active TFs (decoupleR scores of the DE signature,
# permutation p-values). All are made with fold_features().

#' Differentially expressed genes computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()} (classification): the
#' genes differentially expressed between the two classes in the training samples of each fold (limma, edgeR or
#' DESeq2), or the gene sets enriched in them (over-representation analysis or GSEA), scored in every sample. Chosen
#' with the outcome of all the samples before the cross-validation, these features would make the cross-validated
#' performance optimistic.
#'
#' The features are gene expression, samples x genes. \code{method = "limma"} takes expression on a log scale (e.g. log2(TPM + 1)); \code{"voom"}, \code{"edgeR"} and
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
#' @param method Character. \code{"limma"} (default), \code{"voom"} (limma-voom with TMM factors; limma and edgeR packages),
#'   \code{"edgeR"} or \code{"DESeq2"} (packages of the same names).
#' @param n_genes Integer. Number of DE genes (smallest p-values) used as features or for ORA. Default 50.
#' @param enrichment Character. \code{"none"} (default), \code{"ORA"} or \code{"GSEA"} (fgsea package).
#' @param gene_sets Gene sets, required with \code{enrichment}: a named list of gene sets (your own; gene names as
#'   in the features), or the name of a collection of human gene sets with HGNC symbols: \code{"KEGG"},
#'   \code{"REACTOME"} or \code{"Hallmark"} (MSigDB, from the msigdbr package; KEGG is MSigDB's KEGG legacy
#'   collection) or \code{"PROGENy"} (the 500 top genes of each PROGENy pathway, \code{decoupleR::get_progeny()};
#'   their weights are not used, only which genes belong to each pathway). Sets with fewer than 5 of the tested genes
#'   are ignored.
#' @param n_sets Integer. Number of gene sets kept. Default 10.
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
#' compute_prediction(res, expression_test, target_var = response_test)
#' }
#'
#' @export
prepare_deg_folds <- function(method = "limma", n_genes = 50, enrichment = "none", gene_sets = NULL, n_sets = 10,
                              tunable = list()) {
  check_tunable(tunable, c("method", "n_genes", "enrichment", "n_sets"), "prepare_deg_folds")
  check_deg_methods(unique(c(method, tunable$method)))
  enrichments <- unique(c(enrichment, tunable$enrichment))
  if (!all(enrichments %in% c("none", "ORA", "GSEA"))) stop("`enrichment` must be \"none\", \"ORA\" or \"GSEA\".")
  if (any(enrichments != "none")) {
    if (is.null(gene_sets)) stop("`gene_sets` is required with `enrichment`.")
    gene_sets <- load_gene_sets(gene_sets) # once, before the folds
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

#' Differentially active transcription factors computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()} (classification), computed
#' as \code{compute.TFs.activity.DEG()} and \code{compute.TFs.activity()} of the BioinfoTools package. On the
#' training samples of each fold:
#' \enumerate{
#'   \item the differential expression statistic of every gene between the two classes (\code{method}; the t
#'     statistic for limma and voom) is the signature;
#'   \item the signature is scored as one sample with decoupleR (\code{decoupleR::decouple()}, \code{statistic}) on
#'     the TF-target network: the activity of each TF in the comparison;
#'   \item a null distribution is made by shuffling which gene gets which signature value \code{n_perm} times and
#'     scoring each shuffled signature; the p-value of a TF is two-sided, the fraction of null scores at least as
#'     large in absolute value as the observed one;
#'   \item the \code{n_tfs} TFs with the smallest p-values (ties: largest absolute score) are kept.
#' }
#' The features of a sample (training or new) are the activities of these TFs in that sample, computed by decoupleR
#' with the same statistic from the sample's own expression (log expression, or log-CPM for counts). Requires the
#' decoupleR package (and limma, edgeR or DESeq2 for \code{method}).
#'
#' The default statistic, \code{"consensus"} (decoupleR's mlm, ulm and normalized wsum), takes about 90 s for 1000
#' permutations with 5000 genes and CollecTRI in each fold; \code{"ulm"} about 15 s. The normalized wsum of
#' \code{"consensus"} uses random permutations: the activities of a sample change slightly between calls unless
#' \code{set.seed()} is called before. \code{"gsva"} is not offered: it scores a sample against the other samples.
#'
#' The features are gene expression, samples x genes: log scale for \code{method = "limma"}, raw counts otherwise.
#'
#' @param network TF-target network: \code{"CollecTRI"} (default, \code{decoupleR::get_collectri(split_complexes =
#'   FALSE)}) or a data frame with columns \code{source} (TF), \code{target} (gene) and \code{mor} (mode of
#'   regulation).
#' @param method Character. Differential expression method: \code{"limma"} (default; log expression, e.g. log2(TPM + 1)),
#'   \code{"voom"} (limma-voom with TMM factors, as \code{run_deg_analysis()} of BioinfoTools), \code{"edgeR"} or
#'   \code{"DESeq2"} (these three take raw counts; see \code{prepare_deg_folds()}).
#' @param statistic Character. decoupleR statistic: \code{"consensus"} (default), \code{"ulm"}, \code{"mlm"}, \code{"wmean"},
#'   \code{"wsum"}, \code{"viper"}, \code{"aucell"}, \code{"udt"}, \code{"mdt"}, \code{"ora"} or \code{"fgsea"}.
#' @param n_tfs Integer. Number of TFs kept (smallest p-values). Default 20.
#' @param n_perm Integer. Number of permutations of the null distribution. Default 1000.
#' @param min_size Integer. Minimum number of targets of a TF among the genes. Default 5.
#' @param tunable Named list of candidate values of \code{method}, \code{statistic}, \code{n_tfs}, \code{n_perm} or
#'   \code{min_size}, tuned with the models (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features}, \code{tf_deg} (score and p-value of every TF on all the
#'   training samples) and \code{tfs} (the TFs kept).
#'
#' @examples
#' \dontrun{
#' res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_differential_TFs_folds())
#' compute_prediction(res, expression_test, target_var = response_test)
#' }
#'
#' @export
prepare_differential_TFs_folds <- function(network = "CollecTRI", method = "limma", statistic = "consensus", n_tfs = 20,
                                  n_perm = 1000, min_size = 5, tunable = list()) {
  check_tunable(tunable, c("method", "statistic", "n_tfs", "n_perm", "min_size"), "prepare_differential_TFs_folds")
  network <- check_tf_options(network, method, statistic, tunable)
  fixed <- list(method = method, statistic = statistic, n_tfs = n_tfs, n_perm = n_perm, min_size = min_size)
  project <- function(fitted, x) {
    acts <- tf_scores(t(log_expression(x, fitted$all_genes, fitted$method)), network, fitted$statistic, fitted$min_size)
    acts[, fitted$tfs, drop = FALSE]
  }
  fold_features(
    fit = function(x, y, method, statistic, n_tfs, n_perm, min_size) {
      if (inherits(y, "Surv")) stop("prepare_differential_TFs_folds() is for classification.")
      x <- as.matrix(x)
      table <- differential_tfs(x, y, network, method, statistic, n_perm, min_size)
      fitted <- list(method = method, statistic = statistic, min_size = min_size, all_genes = colnames(x),
                     tf_deg = table, tfs = table$TF[seq_len(min(n_tfs, nrow(table)))])
      c(list(features = project(fitted, x)), fitted)
    },
    project = project,
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' Differentially active TFs of the training samples
#'
#' Internal helper of \code{prepare_differential_TFs_folds()} and \code{prepare_moon_folds()}, as
#' \code{compute.TFs.activity.DEG()} of BioinfoTools: the differential expression statistic of each gene
#' (\code{deg_table()}) scored with decoupleR (\code{tf_scores()}); two-sided p-values from \code{n_perm} shuffles of
#' the signature among the genes.
#'
#' @param x Expression (samples x genes): log scale for \code{"limma"}, counts otherwise.
#' @param y Factor with levels \code{"no"}, \code{"yes"}.
#' @param network Data frame with \code{source}, \code{target}, \code{mor}.
#' @param method,statistic,n_perm,min_size See \code{prepare_differential_TFs_folds()}.
#'
#' @return Data frame with \code{TF}, \code{score} and \code{p_value}, sorted by p-value, then absolute score.
#'
#' @keywords internal
differential_tfs <- function(x, y, network, method, statistic, n_perm, min_size) {
  de <- deg_table(x, y, method)
  signature <- stats::setNames(de$stat, de$gene)
  signature <- signature[is.finite(signature)]
  observed <- tf_scores(matrix(signature, ncol = 1, dimnames = list(names(signature), "signature")), network,
                        statistic, min_size)[1, ]
  observed <- observed[!is.na(observed)]
  if (length(observed) == 0) stop("No TF of `network` has ", min_size, " or more targets among the genes.")
  # null distribution: the signature values shuffled among the genes, scored in batches of 100
  null <- NULL
  done <- 0
  while (done < n_perm) {
    k <- min(100, n_perm - done)
    perm <- replicate(k, sample(signature))
    dimnames(perm) <- list(names(signature), paste0("perm", done + seq_len(k)))
    scores <- tf_scores(perm, network, statistic, min_size)
    pad <- matrix(NA_real_, k, length(observed), dimnames = list(NULL, names(observed)))
    common <- intersect(colnames(scores), names(observed))
    pad[, common] <- scores[, common]
    null <- rbind(null, pad)
    done <- done + k
  }
  p_value <- vapply(names(observed), function(tf) {
    v <- stats::na.omit(null[, tf])
    if (length(v) == 0) return(NA_real_)
    (sum(abs(v) >= abs(observed[[tf]])) + 1) / (length(v) + 1)
  }, numeric(1))
  table <- data.frame(TF = names(observed), score = unname(observed), p_value = unname(p_value))
  table <- table[order(table$p_value, -abs(table$score)), ]
  rownames(table) <- NULL
  table
}

#' Check the options of the differentially active TFs and load the network
#'
#' Internal helper of \code{prepare_differential_TFs_folds()} and \code{prepare_moon_folds()}.
#'
#' @param network \code{"CollecTRI"} or a data frame with \code{source}, \code{target}, \code{mor}.
#' @param method,statistic,tunable See \code{prepare_differential_TFs_folds()}.
#'
#' @return The network: data frame with \code{source}, \code{target}, \code{mor}.
#'
#' @keywords internal
check_tf_options <- function(network, method, statistic, tunable) {
  require_package("decoupleR", "decoupleR")
  check_deg_methods(unique(c(method, tunable$method)))
  statistics <- c("consensus", "ulm", "mlm", "wmean", "wsum", "viper", "aucell", "udt", "mdt", "ora", "fgsea")
  unknown <- setdiff(unique(c(statistic, tunable$statistic)), statistics)
  if (length(unknown) > 0) {
    stop("`statistic` must be one of ", paste0("\"", statistics, "\"", collapse = ", "), " (not ", unknown[1], ").")
  }
  if (identical(network, "CollecTRI")) {
    network <- suppressMessages(decoupleR::get_collectri(organism = "human", split_complexes = FALSE))
  }
  if (!is.data.frame(network) || !all(c("source", "target", "mor") %in% colnames(network))) {
    stop("`network` must be \"CollecTRI\" or a data frame with columns source, target and mor.")
  }
  as.data.frame(network)[, c("source", "target", "mor")]
}

#' Expression of samples on a log scale
#'
#' Internal helper: the genes of the training samples, as given for \code{"limma"} (already on a log scale), as
#' log-CPM of each sample (\code{log_cpm()}) for the methods on counts.
#'
#' @param x Expression (samples x genes).
#' @param genes Genes of the training samples.
#' @param method \code{"limma"}, \code{"voom"}, \code{"edgeR"} or \code{"DESeq2"}.
#'
#' @return Matrix (samples x genes).
#'
#' @keywords internal
log_expression <- function(x, genes, method) {
  if (method != "limma") return(log_cpm(x, genes))
  missing <- setdiff(genes, colnames(x))
  if (length(missing) > 0) stop(length(missing), " genes of the training samples are missing, e.g. ", missing[1], ".")
  as.matrix(x[, genes, drop = FALSE])
}

#' TF activities with a decoupleR statistic
#'
#' Internal helper of \code{prepare_differential_TFs_folds()}: \code{decoupleR::decouple()} on each column (sample or
#' signature) alone, as \code{compute.TFs.activity()} of BioinfoTools.
#'
#' @param mat Matrix (genes x samples).
#' @param network Data frame with \code{source}, \code{target}, \code{mor}.
#' @param statistic decoupleR statistic, or \code{"consensus"}.
#' @param min_size Minimum number of targets of a TF among the genes.
#'
#' @return Matrix (columns of \code{mat} x TFs).
#'
#' @keywords internal
tf_scores <- function(mat, network, statistic, min_size) {
  if (is.null(colnames(mat))) colnames(mat) <- paste0("Sample", seq_len(ncol(mat)))
  res <- suppressMessages(decoupleR::decouple(mat = mat, network = network, .source = "source", .target = "target",
                                              statistics = if (statistic == "consensus") NULL else statistic,
                                              consensus_score = statistic == "consensus", minsize = min_size))
  res <- res[res$statistic == statistic, ]
  tfs <- sort(unique(res$source))
  out <- matrix(NA_real_, ncol(mat), length(tfs), dimnames = list(colnames(mat), tfs))
  out[cbind(match(res$condition, colnames(mat)), match(res$source, tfs))] <- res$score
  out
}

#' Check differential expression methods
#'
#' Internal helper of \code{prepare_deg_folds()} and \code{prepare_differential_TFs_folds()}.
#'
#' @param methods Methods asked for (including tunable candidates).
#'
#' @return \code{NULL}, invisibly.
#'
#' @keywords internal
check_deg_methods <- function(methods) {
  for (m in methods) {
    if (!m %in% c("limma", "voom", "edgeR", "DESeq2")) {
      stop("`method` must be \"limma\", \"voom\", \"edgeR\" or \"DESeq2\".")
    }
    for (p in switch(m, limma = "limma", voom = c("limma", "edgeR"), edgeR = "edgeR", DESeq2 = "DESeq2")) {
      require_package(p, p)
    }
  }
  invisible(NULL)
}

#' Gene sets given by the user or by the name of a collection
#'
#' Internal helper of \code{prepare_deg_folds()}.
#'
#' @param gene_sets A named list of gene sets, or \code{"KEGG"}, \code{"REACTOME"}, \code{"Hallmark"} or
#'   \code{"PROGENy"} (human, HGNC symbols).
#'
#' @return Named list of gene sets.
#'
#' @keywords internal
load_gene_sets <- function(gene_sets) {
  collections <- c("KEGG", "REACTOME", "Hallmark", "PROGENy")
  if (is.list(gene_sets)) {
    if (is.null(names(gene_sets)) || any(names(gene_sets) == "")) stop("`gene_sets` must be a named list of gene sets.")
    return(gene_sets)
  }
  if (!is.character(gene_sets) || length(gene_sets) != 1 || !gene_sets %in% collections) {
    stop("`gene_sets` must be a named list of gene sets or one of \"KEGG\", \"REACTOME\", \"Hallmark\", \"PROGENy\".")
  }
  if (gene_sets == "PROGENy") {
    require_package("decoupleR", "decoupleR")
    net <- suppressMessages(decoupleR::get_progeny(organism = "human", top = 500))
    return(lapply(split(net$target, net$source), unique))
  }
  require_package("msigdbr", "msigdbr")
  # msigdbr >= 10 names the arguments collection/subcollection and the KEGG collection CP:KEGG_LEGACY
  new_api <- "collection" %in% names(formals(msigdbr::msigdbr))
  category <- if (gene_sets == "Hallmark") "H" else "C2"
  subcategory <- switch(gene_sets, KEGG = if (new_api) "CP:KEGG_LEGACY" else "CP:KEGG", REACTOME = "CP:REACTOME",
                        Hallmark = NULL)
  sets <- if (new_api) {
    msigdbr::msigdbr(species = "Homo sapiens", collection = category, subcollection = subcategory)
  } else {
    msigdbr::msigdbr(species = "Homo sapiens", category = category, subcategory = subcategory)
  }
  lapply(split(sets$gene_symbol, sets$gs_name), unique)
}

#' Differential expression between the two classes
#'
#' Internal helper of \code{prepare_deg_folds()}.
#'
#' @param x Matrix (samples x genes): log expression (limma) or raw counts (edgeR, DESeq2).
#' @param y Factor with levels \code{"no"}, \code{"yes"}.
#' @param method \code{"limma"}, \code{"voom"}, \code{"edgeR"} or \code{"DESeq2"}.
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
  } else if (method == "voom") {
    # as run_deg_analysis() of BioinfoTools: filterByExpr, TMM, voom, limma
    d <- edgeR::DGEList(t(x))
    d <- edgeR::calcNormFactors(d[edgeR::filterByExpr(d, design), , keep.lib.sizes = FALSE])
    fit <- limma::eBayes(limma::lmFit(limma::voom(d, design), design))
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
