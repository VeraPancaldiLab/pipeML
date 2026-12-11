# Upstream regulators found by COSMOS/MOON computed inside each fold (added 2026-12-11), as in CellTBool's
# MOON_network.qmd: TF anchors chosen with the outcome, the prior knowledge network pruned backward from them, and
# MOON scores of the upstream nodes. Made with fold_features().

#' Upstream regulators (COSMOS/MOON) computed inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()} (classification). On the
#' training samples of each fold:
#' \enumerate{
#'   \item the TF activity of each sample is computed with decoupleR's \code{run_ulm()} on its genes standardized
#'     with the means and SDs of the training samples (a sample at a time);
#'   \item the \code{n_tfs} TFs whose activity differs most between the two classes (largest absolute Welch t
#'     statistic) are the anchors;
#'   \item the prior knowledge network is pruned to the genes measured and to the nodes upstream of the anchors
#'     within \code{n_steps} steps, and compressed (cosmosR's \code{meta_network_cleanup()},
#'     \code{keep_observable_neighbours()}, \code{compress_same_children()});
#'   \item \code{cosmosR::moon()} is run with the t statistics of the anchors, and the \code{n_nodes} upstream nodes
#'     with the largest absolute MOON scores are kept.
#' }
#' The features of a sample (training or new) are the MOON scores of the anchors and of these nodes when MOON is run
#' on this sample's TF activities, in the network learned on the training samples. Requires the cosmosR and
#' decoupleR packages.
#'
#' The features are gene expression values on a log scale (e.g. log2(TPM + 1)), samples x genes.
#'
#' @param network Prior knowledge network: data frame with \code{source}, \code{target} and \code{mor} (or
#'   \code{interaction}), e.g. \code{decoupleR::get_collectri()}, or a multilayer network of COSMOS.
#' @param tf_network Regulons used for the TF activities (\code{source}, \code{target}, \code{mor}). Default: \code{network}.
#' @param n_tfs Number of TF anchors. Default 20.
#' @param n_nodes Number of upstream nodes kept. Default 20.
#' @param n_steps Number of steps upstream of the anchors (\code{n_layers} of \code{moon()}). Default 7, as CellTBool.
#' @param tunable Named list of candidate values of \code{n_tfs}, \code{n_nodes} or \code{n_steps}, tuned with the
#'   models (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features}, \code{anchors} (t statistics), \code{moon} (MOON scores of the
#'   contrast on all the training samples) and the compressed network.
#'
#' @examples
#' \dontrun{
#' res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_moon_folds(network = decoupleR::get_collectri()))
#' }
#'
#' @export
prepare_moon_folds <- function(network, tf_network = network, n_tfs = 20, n_nodes = 20, n_steps = 7,
                               tunable = list()) {
  require_package("cosmosR", "cosmosR")
  if (!"moon" %in% getNamespaceExports("cosmosR")) {
    stop("prepare_moon_folds() needs cosmosR >= 1.19.1 (Bioconductor >= 3.23, R >= 4.6), which exports moon(). Install ",
         "it with pak::pkg_install(\"saezlab/cosmosR\").\n", call. = FALSE)
  }
  require_package("decoupleR", "decoupleR")
  network <- as.data.frame(network)
  if (is.null(network$interaction)) network$interaction <- network$mor
  if (!all(c("source", "target", "interaction") %in% colnames(network))) {
    stop("`network` must have columns source, target and mor (or interaction).")
  }
  pkn <- network[, c("source", "interaction", "target")]
  tf_network <- as.data.frame(tf_network)
  if (!all(c("source", "target", "mor") %in% colnames(tf_network))) {
    stop("`tf_network` must have columns source, target and mor.")
  }
  fixed <- list(n_tfs = n_tfs, n_nodes = n_nodes, n_steps = n_steps)
  project <- function(fitted, x) {
    acts <- tf_activity(fitted, x)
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
    fit = function(x, y, n_tfs, n_nodes, n_steps) {
      if (inherits(y, "Surv")) stop("prepare_moon_folds() is for classification.")
      x <- as.matrix(x)
      scale <- apply(x, 2, stats::sd)
      scale[!is.finite(scale) | scale == 0] <- 1
      fitted <- list(center = colMeans(x), scale = scale, tf_network = tf_network, n_steps = n_steps)
      acts <- tf_activity(fitted, x)
      pos <- acts[y == "yes", , drop = FALSE]
      neg <- acts[y == "no", , drop = FALSE]
      t_stat <- (colMeans(pos) - colMeans(neg)) /
        sqrt(apply(pos, 2, stats::var) / nrow(pos) + apply(neg, 2, stats::var) / nrow(neg))
      t_stat <- t_stat[is.finite(t_stat)]
      anchors <- t_stat[order(abs(t_stat), decreasing = TRUE)][seq_len(min(n_tfs, length(t_stat)))]
      # network pruned backward from the anchors, as CellTBool's MOON_network.qmd
      ns <- asNamespace("cosmosR")
      quiet <- function(expr) { utils::capture.output(v <- suppressMessages(suppressWarnings(expr))); v }
      meta <- quiet(cosmosR::meta_network_cleanup(pkn))
      meta <- quiet(get("filter_pkn_expressed_genes", ns)(colnames(x), meta_pkn = meta))
      anchors <- quiet(get("filter_input_nodes_not_in_pkn", ns)(anchors, meta))
      meta <- quiet(get("keep_observable_neighbours", ns)(meta, n_steps, names(anchors)))
      anchors <- quiet(get("filter_input_nodes_not_in_pkn", ns)(anchors, meta))
      if (length(anchors) == 0) stop("No TF anchor is in the network.")
      compressed <- quiet(cosmosR::compress_same_children(meta, sig_input = NULL, metab_input = anchors))
      fitted$compressed <- compressed
      fitted$network <- quiet(cosmosR::meta_network_cleanup(compressed$compressed_network))
      fitted$anchors <- anchors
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
#' Internal helper of \code{prepare_moon_folds()}: decoupleR's \code{run_ulm()}, a sample at a time.
#'
#' @param fitted List with \code{center}, \code{scale}, \code{tf_network}.
#' @param x Matrix or data frame (samples x genes).
#'
#' @return Matrix (samples x TFs).
#'
#' @keywords internal
tf_activity <- function(fitted, x) {
  genes <- names(fitted$center)
  missing <- setdiff(genes, colnames(x))
  if (length(missing) > 0) stop(length(missing), " genes of the training samples are missing, e.g. ", missing[1], ".")
  z <- sweep(sweep(as.matrix(x[, genes, drop = FALSE]), 2, fitted$center), 2, fitted$scale, "/")
  if (is.null(rownames(z))) rownames(z) <- paste0("Sample", seq_len(nrow(z)))
  acts <- suppressMessages(decoupleR::run_ulm(t(z), fitted$tf_network, .source = "source", .target = "target",
                                              .mor = "mor", minsize = 5))
  out <- matrix(NA_real_, nrow(z), length(unique(acts$source)), dimnames = list(rownames(z), sort(unique(acts$source))))
  out[cbind(match(acts$condition, rownames(z)), match(acts$source, colnames(out)))] <- acts$score
  out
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
