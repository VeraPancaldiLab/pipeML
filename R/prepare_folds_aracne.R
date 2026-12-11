# TF activity from a regulatory network inferred by ARACNe-AP inside each fold (added 2026-12-11). As in
# Bioinfo-tools' compute.TFs.activity(TF.collection = "ARACNE"): the mode of regulation of each edge is the sign of
# the Spearman correlation between the TF and its target, and the TF activities are scored sample by sample with
# decoupleR. Both the network and the modes of regulation are learned on the training samples here.

#' TF activity from an ARACNe network inferred inside each fold
#'
#' Features for \code{custom_features} of \code{train_models()} and \code{compute_lodo()}: the activity of the
#' transcription factors in a regulatory network inferred by ARACNe-AP (Lachmann et al. 2016) on the training samples
#' of each fold. The network (mutual information, data processing inequality, \code{bootstraps} bootstraps
#' consolidated) and the mode of regulation of each edge (sign of the Spearman correlation between the TF and its
#' target in the training samples) are learned on the training samples; the activity of every sample is then
#' computed alone with decoupleR (\code{statistic}). Inferred on all the samples, the network would use the
#' validation samples. Requires the decoupleR package, java and the ARACNe-AP jar
#' (\url{https://github.com/califano-lab/ARACNe-AP}).
#'
#' The features are gene expression values on a log scale (e.g. log2(TPM + 1)), samples x genes. ARACNe-AP is run on
#' all the genes given: restrict them beforehand (e.g. the most variable genes) to limit its run time.
#'
#' @param aracne_jar Path to \code{aracne.jar}.
#' @param tfs Names of the candidate regulators (e.g. TFs of CollecTRI).
#' @param p_value P-value threshold of the mutual information. Default 1e-8.
#' @param bootstraps Number of bootstraps. Default 100.
#' @param statistic decoupleR method scoring each sample (\code{"ulm"}, \code{"mlm"}, \code{"wmean"}, \code{"wsum"},
#'   \code{"viper"}, ...; one that scores a sample alone). Default \code{"ulm"}.
#' @param min_size Minimum number of targets of a TF. Default 5.
#' @param threads Number of threads of ARACNe-AP. Default 1.
#' @param java_memory Memory of java (\code{-Xmx}). Default \code{"5G"}.
#' @param tunable Named list of candidate values of \code{p_value}, \code{bootstraps}, \code{statistic} or
#'   \code{min_size}, tuned with the models (see \code{fold_features()}).
#'
#' @return The \code{custom_features} argument of \code{train_models()} (see \code{fold_features()}). The custom
#'   output of the final model has \code{features} and \code{network} (\code{source}, \code{target}, \code{mor},
#'   \code{MI}, inferred on all the training samples).
#'
#' @examples
#' \dontrun{
#' res <- train_models(expression, target_var = response, task_type = "classification", positive_class = "R",
#'                     custom_features = prepare_aracne_folds("ARACNe-AP/dist/aracne.jar",
#'                                                            tfs = unique(decoupleR::get_collectri()$source)))
#' }
#'
#' @export
prepare_aracne_folds <- function(aracne_jar, tfs, p_value = 1e-8, bootstraps = 100, statistic = "ulm",
                                 min_size = 5, threads = 1, java_memory = "5G", tunable = list()) {
  require_package("decoupleR", "decoupleR")
  if (!file.exists(aracne_jar)) stop("`aracne_jar` not found: ", aracne_jar)
  if (!nzchar(Sys.which("java"))) stop("java is required to run ARACNe-AP.")
  aracne_jar <- normalizePath(aracne_jar)
  fixed <- list(p_value = p_value, bootstraps = bootstraps, statistic = statistic, min_size = min_size)
  project <- function(fitted, x) {
    missing <- setdiff(fitted$genes, colnames(x))
    if (length(missing) > 0) stop(length(missing), " genes of the network are missing, e.g. ", missing[1], ".")
    m <- t(as.matrix(x[, fitted$genes, drop = FALSE]))
    if (is.null(colnames(m))) colnames(m) <- paste0("Sample", seq_len(ncol(m)))
    run <- getExportedValue("decoupleR", paste0("run_", fitted$statistic))
    acts <- suppressMessages(run(m, fitted$network, .source = "source", .target = "target", .mor = "mor",
                                 minsize = fitted$min_size))
    acts <- acts[acts$statistic == fitted$statistic, ]
    out <- matrix(0, ncol(m), length(fitted$tfs), dimnames = list(rownames(x), fitted$tfs))
    i <- cbind(match(acts$condition, colnames(m)), match(acts$source, fitted$tfs))
    keep <- !is.na(i[, 2])
    out[i[keep, , drop = FALSE]] <- acts$score[keep]
    out
  }
  fold_features(
    fit = function(x, p_value, bootstraps, statistic, min_size) {
      x <- as.matrix(x)
      x <- x[, apply(x, 2, stats::sd) > 0, drop = FALSE]
      net <- run_aracne(x, intersect(tfs, colnames(x)), aracne_jar, p_value, bootstraps, threads, java_memory)
      if (nrow(net) == 0) stop("ARACNe-AP found no edge.")
      # mode of regulation: sign of the Spearman correlation in the training samples
      rho <- suppressWarnings(stats::cor(x[, unique(net$source), drop = FALSE], x[, unique(net$target), drop = FALSE],
                                         method = "spearman"))
      net$mor <- sign(rho[cbind(net$source, net$target)])
      net <- net[!is.na(net$mor) & net$mor != 0, ]
      sizes <- table(net$source)
      tfs_kept <- sort(names(sizes)[sizes >= min_size])
      if (length(tfs_kept) == 0) stop("No TF has ", min_size, " or more targets in the ARACNe network.")
      net <- net[net$source %in% tfs_kept, ]
      fitted <- list(network = net, tfs = tfs_kept, genes = colnames(x), statistic = statistic, min_size = min_size)
      c(list(features = project(fitted, x)), fitted)
    },
    project = project,
    fixed = fixed[setdiff(names(fixed), names(tunable))], tunable = tunable)
}

#' Run ARACNe-AP
#'
#' Internal helper of \code{prepare_aracne_folds()}: threshold, bootstraps (seeds drawn from the session's random
#' numbers) and consolidation, in a temporary folder.
#'
#' @param x Matrix (samples x genes).
#' @param tfs Candidate regulators among the genes.
#' @param jar Path to \code{aracne.jar}.
#' @param p_value,bootstraps,threads,java_memory ARACNe-AP settings.
#'
#' @return Data frame with \code{source}, \code{target}, \code{MI}.
#'
#' @keywords internal
run_aracne <- function(x, tfs, jar, p_value, bootstraps, threads, java_memory) {
  if (length(tfs) == 0) stop("None of `tfs` is among the genes.")
  dir <- tempfile("aracne_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  expr_file <- file.path(dir, "matrix.txt")
  tfs_file <- file.path(dir, "tfs.txt")
  out <- file.path(dir, "out")
  utils::write.table(data.frame(gene = colnames(x), t(x), check.names = FALSE), expr_file, sep = "\t",
                     quote = FALSE, row.names = FALSE)
  writeLines(tfs, tfs_file)
  java <- function(...) {
    status <- system2("java", c(paste0("-Xmx", java_memory), "-jar", shQuote(jar), ...), stdout = FALSE, stderr = FALSE)
    if (status != 0) stop("ARACNe-AP failed (java exit status ", status, ").")
  }
  seeds <- sample.int(1e6, bootstraps + 1)
  common <- c("-e", shQuote(expr_file), "-o", shQuote(out), "--tfs", shQuote(tfs_file), "--pvalue", format(p_value))
  java(common, "--seed", seeds[1], "--calculateThreshold")
  for (b in seq_len(bootstraps)) java(common, "--seed", seeds[b + 1], "--threads", threads)
  java("-o", shQuote(out), "--consolidate")
  network_file <- file.path(out, "network.txt")
  if (!file.exists(network_file)) stop("ARACNe-AP wrote no network.")
  net <- utils::read.table(network_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  data.frame(source = as.character(net$Regulator), target = as.character(net$Target), MI = net$MI)
}
