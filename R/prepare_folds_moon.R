# Upstream regulators found by COSMOS/MOON computed inside each fold (added 2026-12-11): the differentially active
# TFs of the training samples (as prepare_differential_TFs_folds()) are the anchors, the prior knowledge network is
# pruned backward from them as in CellTBool's MOON_network.qmd, and the MOON scores of each sample are the features.
# Made with fold_features().

#' Upstream regulators (COSMOS/MOON) computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()} (classification). On the
#' training samples of each fold:
#' \enumerate{
#'   \item the differentially active TFs between the two classes are found as in
#'     \code{prepare_differential_TFs_folds()}: differential expression (\code{method}), the signature scored with
#'     decoupleR (\code{statistic}) and permutation p-values; the \code{n_tfs} TFs with the smallest p-values that
#'     are in the network are the anchors, with their scores;
#'   \item the prior knowledge network is pruned to the genes measured and to the nodes upstream of the anchors
#'     within \code{n_steps} steps, and compressed (cosmosR's \code{meta_network_cleanup()},
#'     \code{keep_observable_neighbours()}, \code{compress_same_children()}), as CellTBool's MOON analysis;
#'   \item \code{cosmosR::moon()} is run with the scores of the anchors, and the \code{n_nodes} upstream nodes with
#'     the largest absolute MOON scores are kept.
#' }
#' The features of a sample (training or new) are its MOON scores of the anchors and of these nodes: the activities
#' of the anchors in this sample (decoupleR, \code{statistic}, on its genes standardized with the means and SDs of the
#' training samples, so relative to the training samples) given to \code{moon()} on the network learned on the
#' training samples. Requires the cosmosR and decoupleR packages (and limma, edgeR or DESeq2 for \code{method}).
#'
#' One \code{moon()} run per sample, in each fold and for new samples; with \code{statistic = "consensus"}, the
#' permutations take about 90 s per fold for 1000 permutations and 5000 genes (\code{"ulm"}: about 15 s).
#'
#' The features are gene expression, samples x genes: log scale for \code{method = "limma"}, raw counts otherwise.
#'
#' @param network Prior knowledge network: \code{"CollecTRI"} (default) or a data frame with \code{source},
#'   \code{target} and \code{mor} (or \code{interaction}), e.g. a multilayer network of COSMOS.
#' @param tf_network Regulons used for the TF activities: \code{"CollecTRI"} or a data frame with columns \code{source},
#'   \code{target}, \code{mor}. Default: \code{network}.
#' @param method,statistic,n_perm,min_size Differential expression method, decoupleR statistic, number of
#'   permutations and minimum number of targets: see \code{prepare_differential_TFs_folds()}. \code{"limma"} takes
#'   log expression (e.g. log2(TPM + 1)); \code{"voom"}, \code{"edgeR"} and \code{"DESeq2"} take raw counts (the
#'   activities of the samples are then computed on their log-CPM).
#' @param n_tfs Integer. Number of TF anchors. Default 20.
#' @param n_nodes Integer. Number of upstream nodes kept. Default 20.
#' @param n_steps Integer. Number of steps upstream of the anchors (\code{n_layers} of \code{moon()}). Default 7, as CellTBool.
#' @param tunable Named list of candidate values of \code{method}, \code{statistic}, \code{n_tfs}, \code{n_nodes},
#'   \code{n_steps}, \code{n_perm} or \code{min_size}, tuned with the models (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features}, \code{tf_deg} (score and p-value of every TF), \code{anchors}
#'   (their scores), \code{moon} (MOON scores of the contrast on all the training samples) and the compressed
#'   network.
#'
#' @examples
#' \dontrun{
#' res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_moon_folds())
#' compute_prediction(res, expression_test, target_var = response_test)
#' }
#'
#' @export
prepare_moon_folds <- function(network = "CollecTRI", tf_network = network, method = "limma",
                               statistic = "consensus", n_tfs = 20, n_nodes = 20, n_steps = 7, n_perm = 1000,
                               min_size = 5, tunable = list()) {
  check_tunable(tunable, c("method", "statistic", "n_tfs", "n_nodes",
                           "n_steps", "n_perm", "min_size"), "prepare_moon_folds")
  require_package("cosmosR", "cosmosR")
  if (!"moon" %in% getNamespaceExports("cosmosR")) {
    stop("prepare_moon_folds() needs cosmosR >= 1.19.1 (Bioconductor >= 3.23, R >= 4.6), which exports moon(). Install ",
         "it with pak::pkg_install(\"saezlab/cosmosR\").\n", call. = FALSE)
  }
  tf_network <- check_tf_options(tf_network, method, statistic, tunable)
  network <- if (identical(network, "CollecTRI")) tf_network else as.data.frame(network)
  if (is.null(network$interaction)) network$interaction <- network$mor
  if (!all(c("source", "target", "interaction") %in% colnames(network))) {
    stop("`network` must be \"CollecTRI\" or have columns source, target and mor (or interaction).")
  }
  pkn <- network[, c("source", "interaction", "target")]
  fixed <- list(method = method, statistic = statistic, n_tfs = n_tfs, n_nodes = n_nodes, n_steps = n_steps,
                n_perm = n_perm, min_size = min_size)
  project <- function(fitted, x) {
    acts <- tf_activity(fitted, x, tf_network)
    out <- t(vapply(seq_len(nrow(acts)), function(i) {
      scores <- run_moon(fitted, acts[i, names(fitted$anchors)])
      v <- scores[fitted$nodes]
      v[is.na(v)] <- 0
      v
    }, numeric(length(fitted$nodes))))
    if (length(fitted$nodes) == 1) out <- t(out)
    dimnames(out) <- list(rownames(x), fitted$nodes)
    out
  }
  fold_features(
    fit = function(x, y, method, statistic, n_tfs, n_nodes, n_steps, n_perm, min_size) {
      if (inherits(y, "Surv")) stop("prepare_moon_folds() is for classification.")
      x <- as.matrix(x)
      # 1. differentially active TFs of the training samples (as prepare_differential_TFs_folds())
      tf_deg <- differential_tfs(x, y, tf_network, method, statistic, n_perm, min_size)
      # genes standardized with the training means and SDs for the activities of each sample
      expr <- log_expression(x, colnames(x), method)
      scale <- apply(expr, 2, stats::sd)
      scale[!is.finite(scale) | scale == 0] <- 1
      fitted <- list(method = method, statistic = statistic, min_size = min_size, center = colMeans(expr),
                     scale = scale, n_steps = n_steps, tf_deg = tf_deg)
      # 2. network pruned backward from the anchors, as CellTBool's MOON_network.qmd
      ns <- asNamespace("cosmosR")
      quiet <- function(expr) { utils::capture.output(v <- suppressMessages(suppressWarnings(expr))); v }
      meta <- quiet(cosmosR::meta_network_cleanup(pkn))
      meta <- quiet(get("filter_pkn_expressed_genes", ns)(colnames(x), meta_pkn = meta))
      candidates <- stats::setNames(tf_deg$score, tf_deg$TF)
      in_network <- quiet(get("filter_input_nodes_not_in_pkn", ns)(candidates, meta))
      anchors <- candidates[intersect(names(candidates), names(in_network))][seq_len(min(n_tfs, length(in_network)))]
      meta <- quiet(get("keep_observable_neighbours", ns)(meta, n_steps, names(anchors)))
      anchors <- quiet(get("filter_input_nodes_not_in_pkn", ns)(anchors, meta))
      if (length(anchors) == 0) stop("No TF anchor is in the network.")
      compressed <- quiet(cosmosR::compress_same_children(meta, sig_input = NULL, metab_input = anchors))
      fitted$compressed <- compressed
      fitted$network <- quiet(cosmosR::meta_network_cleanup(compressed$compressed_network))
      fitted$anchors <- anchors
      # 3. MOON on the contrast: the upstream nodes that explain the anchors
      contrast <- run_moon(fitted, anchors)
      upstream <- setdiff(names(contrast), names(anchors))
      upstream <- upstream[order(abs(contrast[upstream]), decreasing = TRUE)][seq_len(min(n_nodes, length(upstream)))]
      fitted$moon <- contrast
      fitted$nodes <- c(names(anchors), upstream)
      c(list(features = project(fitted, x)), fitted)
    },
    project = project,
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' TF activities of samples with genes standardized with the training means and SDs
#'
#' Internal helper of \code{prepare_moon_folds()}: decoupleR (\code{tf_scores()}), a sample at a time, on the log
#' expression (\code{log_expression()}) of each sample standardized with the training means and SDs.
#'
#' @param fitted List with \code{method}, \code{statistic}, \code{min_size}, \code{center}, \code{scale}.
#' @param x Matrix or data frame (samples x genes).
#' @param tf_network Regulons (\code{source}, \code{target}, \code{mor}).
#'
#' @return Matrix (samples x TFs).
#'
#' @keywords internal
tf_activity <- function(fitted, x, tf_network) {
  expr <- log_expression(x, names(fitted$center), fitted$method)
  z <- sweep(sweep(expr, 2, fitted$center), 2, fitted$scale, "/")
  if (is.null(rownames(z))) rownames(z) <- paste0("Sample", seq_len(nrow(z)))
  tf_scores(t(z), tf_network, fitted$statistic, fitted$min_size)
}

#' MOON scores of the nodes of the network learned on the training samples
#'
#' Internal helper of \code{prepare_moon_folds()}.
#'
#' @param fitted List with \code{compressed}, \code{network}, \code{n_steps}.
#' @param anchors Named vector of anchor values.
#'
#' @return Named vector of MOON scores (original node names).
#'
#' @keywords internal
run_moon <- function(fitted, anchors) {
  utils::capture.output(res <- suppressMessages(suppressWarnings({
    # through getExportedValue(): cosmosR before 1.19.1 does not export moon() (checked by prepare_moon_folds())
    r <- getExportedValue("cosmosR", "moon")(upstream_input = NULL, downstream_input = anchors, meta_network = fitted$network,
                       n_layers = fitted$n_steps, statistic = "ulm")
    # nothing merged by compress_same_children(): names unchanged (decompress_moon_result() would then keep the
    # leaves only, as -which() of no match drops every row)
    if (length(fitted$compressed$duplicated_signatures) == 0) transform(r, source_original = source)
    else getExportedValue("cosmosR", "decompress_moon_result")(r, fitted$compressed, fitted$network)
  })))
  stats::setNames(res$score, res$source_original)
}
