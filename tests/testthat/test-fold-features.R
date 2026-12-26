# fold_features(): features built inside each fold from fit() and project() (added 2026-12-11)

pca_folds <- function(tunable = list()) {
  fold_features(
    fit = function(x, n_pc = 2) {
      pca <- stats::prcomp(x, center = TRUE, scale. = TRUE)
      list(features = pca$x[, seq_len(n_pc), drop = FALSE], pca = pca)
    },
    project = function(fitted, x) stats::predict(fitted$pca, x)[, colnames(fitted$features), drop = FALSE],
    tunable = tunable)
}

test_that("fold_features(): fit() on the training samples of each fold, project() on the others and on new samples", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification(n = 90)
  fit_rows <- list()
  cf <- fold_features(
    fit = function(x, n_pc = 2) {
      fit_rows[[length(fit_rows) + 1]] <<- rownames(x)
      pca <- stats::prcomp(x, center = TRUE, scale. = TRUE)
      list(features = pca$x[, seq_len(n_pc), drop = FALSE], pca = pca)
    },
    project = function(fitted, x) stats::predict(fitted$pca, x)[, colnames(fitted$features), drop = FALSE],
    tunable = list(n_pc = c(2, 3)))
  set.seed(1)
  res <- suppressWarnings(suppressMessages(train_models(d$X[1:70, ], target_var = d$y[1:70], task_type = "classification",
                                                        positive_class = "R", methods = c("LASSO", "KNN"),
                                                        k_folds = 3, n_rep = 1, custom_features = cf)))
  # 3 folds x 2 values of n_pc, then the final model on all the training samples
  expect_length(fit_rows, 7)
  expect_true(all(lengths(fit_rows[1:6]) < 70))
  expect_setequal(fit_rows[[7]], rownames(d$X)[1:70])
  n_pc <- res$Custom_output$Parameters$n_pc
  expect_true(n_pc %in% c(2, 3))
  expect_equal(ncol(res$Model$trainingData) - 1, n_pc)
  expect_length(list.files(), 0) # nothing written to the working directory
  # new samples are projected on the components learned on all the training samples
  pred <- suppressMessages(compute_prediction(res, d$X[71:90, ], target_var = d$y[71:90]))
  expect_equal(nrow(pred$Predictions), 20)
  expected <- stats::predict(res$Custom_output$pca, d$X[71:90, ])[, seq_len(n_pc), drop = FALSE]
  expect_equal(unname(as.matrix(cf$test(res$Custom_output, d$X[71:90, ]))), unname(expected))
})

test_that("fold_features(): outcome, cohort and per-sample data are given to fit() for its samples only", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification(n = 90)
  cohort <- rep(c("A", "B", "C"), 30)
  side <- stats::setNames(seq_len(90), rownames(d$X))
  seen <- list()
  cf <- fold_features(
    fit = function(x, y, cohort, s, k) {
      seen[[length(seen) + 1]] <<- list(rows = rownames(x), y = y, cohort = cohort, s = s)
      keep <- names(sort(vapply(x, function(v) abs(stats::cor(v, as.numeric(y == "yes"))), 1), decreasing = TRUE))[seq_len(k)]
      list(features = x[, keep, drop = FALSE], keep = keep)
    },
    project = function(fitted, x, cohort) x[, fitted$keep, drop = FALSE],
    fixed = list(k = 2), sample_data = list(s = side))
  res <- suppressWarnings(suppressMessages(train_models(d$X, target_var = d$y, task_type = "classification",
                                                        positive_class = "R", methods = "LASSO", k_folds = 3, n_rep = 1,
                                                        batch_var = cohort, custom_features = cf)))
  for (s in seen) {
    idx <- match(s$rows, rownames(d$X))
    expect_equal(as.character(s$y), ifelse(d$y[idx] == "R", "yes", "no"))
    expect_equal(s$cohort, cohort[idx])
    expect_equal(unname(s$s), idx)
  }
  expect_length(res$Custom_output$keep, 2)
})

test_that("fold_features(): errors in a fold, outcome copied as a feature, wrong arguments", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification(n = 60)
  train <- function(cf) suppressMessages(train_models(d$X, target_var = d$y, task_type = "classification",
                                                     positive_class = "R", methods = "LASSO", k_folds = 3, n_rep = 1,
                                                     custom_features = cf))
  failing <- fold_features(fit = function(x) stop("no modules found"), project = function(fitted, x) x)
  expect_error(train(failing), "fit\\(\\) failed in fold .*no modules found")
  leak <- fold_features(fit = function(x, y) list(features = data.frame(leak = as.numeric(y == "yes"), g1 = x$g1)),
                        project = function(fitted, x) data.frame(leak = 0, g1 = x$g1))
  expect_error(train(leak), "copy of the outcome")
  missing <- fold_features(fit = function(x) list(features = x),
                           project = function(fitted, x) x[, 1, drop = FALSE])
  expect_error(train(missing), "project\\(\\) did not return 2 feature")
  expect_error(fold_features(function(x) x, function(fitted, x) x, fixed = list(k = 1)), "Not arguments of `fit`: k")
  expect_error(fold_features(function(x, y) x, function(fitted, x) x, fixed = list(y = 1)), "given by pipeML")
})

test_that("fold_features(): survival, the same features with tunable parameters", {
  skip_on_cran()
  skip_on_ci()
  local_temp_wd()
  s <- sim_survival(n = 60)
  set.seed(2)
  res <- suppressWarnings(suppressMessages(train_models(s$X, task_type = "survival", time_var = s$time, event_var = s$event,
                                                        methods = "cox_ph_survival", k_folds = 3, n_rep = 1,
                                                        custom_features = pca_folds(list(n_pc = c(1, 2))))))
  expect_true(res$Custom_output$Parameters$n_pc %in% c(1, 2))
  expect_length(predict(res, s$X[1:5, ]), 5)
})

# Expression-like data with 3 co-expression modules (60 genes each) and 40 noise genes; the outcome follows module 1
sim_modules <- function(n = 90) {
  f <- matrix(stats::rnorm(n * 3), n)
  X <- do.call(cbind, lapply(1:3, function(k) sapply(1:60, function(i) f[, k] + stats::rnorm(n, sd = 0.6))))
  X <- cbind(X, matrix(stats::rnorm(n * 40), n)) + 8
  dimnames(X) <- list(paste0("S", seq_len(n)), paste0("G", seq_len(ncol(X))))
  list(X = as.data.frame(X), y = ifelse(f[, 1] + stats::rnorm(n, sd = 0.7) > 0, "R", "NR"))
}

# Features of samples built with what the final model learned (as compute_prediction() and predict() do)
predict_features <- function(res, x) res$Model$Test_features$fun(res$Model$Test_features$custom_output, x)

test_that("prepare_pca_folds(), prepare_nmf_folds(), prepare_wgcna_folds(): train, project new samples", {
  skip_on_cran()
  skip_if_not_installed("NMF")
  skip_if_not_installed("nnls")
  skip_if_not_installed("WGCNA")
  local_temp_wd()
  set.seed(3)
  d <- sim_modules()
  train <- function(cf) suppressWarnings(suppressMessages(
    train_models(d$X[1:70, ], target_var = d$y[1:70], task_type = "classification", positive_class = "R",
                 methods = "LASSO", k_folds = 3, n_rep = 1, custom_features = cf)))
  res <- train(prepare_pca_folds(tunable = list(n_components = c(2, 4))))
  expect_true(res$Custom_output$Parameters$n_components %in% c(2, 4))
  expect_equal(unname(as.matrix(predict_features(res, d$X[1:70, ]))),
               unname(res$Custom_output$pca$x[, colnames(res$Custom_output$features)]))
  res <- train(prepare_nmf_folds(rank = 3))
  expect_equal(colnames(res$Custom_output$features), paste0("NMF_", 1:3))
  expect_equal(unname(as.matrix(predict_features(res, d$X[1:70, ]))), unname(as.matrix(res$Custom_output$features)))
  expect_length(predict(res, d$X[71:90, ]), 20)
  res <- train(prepare_wgcna_folds(min_module_size = 10))
  modules <- res$Custom_output$modules
  expect_length(modules, 3)
  expect_true(all(lengths(modules) >= 55))
  # the eigengenes of the training samples are WGCNA's
  me <- WGCNA::moduleEigengenes(d$X[1:70, unlist(modules)], rep(names(modules), lengths(modules)))$eigengenes
  expect_equal(unname(abs(diag(stats::cor(me[, paste0("ME", names(modules))], res$Custom_output$features)))),
               rep(1, 3), tolerance = 1e-6)
  expect_equal(unname(as.matrix(predict_features(res, d$X[1:70, ]))), unname(as.matrix(res$Custom_output$features)))
  expect_length(predict(res, d$X[71:90, ]), 20)
})

test_that("prepare_wtcna_folds(): TF modules of CellTFusion learned in each fold", {
  skip_on_cran()
  skip_on_ci()
  skip_if_not_installed("CellTFusion")
  local_temp_wd()
  set.seed(4)
  d <- sim_modules()
  res <- suppressWarnings(suppressMessages(
    train_models(d$X[1:70, ], target_var = d$y[1:70], task_type = "classification", positive_class = "R",
                 methods = "LASSO", k_folds = 3, n_rep = 1, custom_features = prepare_wtcna_folds(min_module_size = 10))))
  expect_true(all(startsWith(names(res$Custom_output$modules), "TF_module_")))
  expect_length(predict(res, d$X[71:90, ]), 20)
})

# 100 samples x 1000 genes: genes 1-40 up in R, 41-80 down; gene sets UP/DOWN contain them, NOISE sets do not
sim_deg <- function() {
  n <- 100; g <- 1000
  y <- rep(c("R", "NR"), each = n / 2)
  eff <- c(rep(1, 40), rep(-1, 40), rep(0, g - 80))
  shift <- outer(ifelse(y == "R", 0.4, -0.4), eff)
  X <- matrix(stats::rnorm(n * g), n) + shift + 6
  C <- matrix(stats::rnbinom(n * g, mu = 50 * exp(as.numeric(shift)), size = 10), n)
  dimnames(X) <- dimnames(C) <- list(paste0("S", 1:n), paste0("G", 1:g))
  sets <- c(list(UP = paste0("G", c(1:30, 200:210)), DOWN = paste0("G", c(41:70, 300:310))),
            stats::setNames(lapply(1:20, function(i) paste0("G", sample(81:g, 30))), paste0("NOISE", 1:20)))
  net <- do.call(rbind, lapply(1:12, function(i) {
    tg <- if (i == 1) 1:25 else if (i == 2) 41:65 else sample(81:g, 25)
    data.frame(source = paste0("TF", i), target = paste0("G", tg), mor = if (i == 2) -1 else 1)
  }))
  list(X = as.data.frame(X), C = as.data.frame(C), y = y, sets = sets, net = net, tr = c(1:40, 51:90), te = c(41:50, 91:100))
}

test_that("prepare_deg_folds() and prepare_differential_TFs_folds(): chosen on the training samples, scored on new ones", {
  skip_on_cran()
  skip_if_not_installed("limma")
  skip_if_not_installed("edgeR")
  skip_if_not_installed("decoupleR")
  local_temp_wd()
  set.seed(5)
  d <- sim_deg()
  train <- function(data, cf) suppressWarnings(suppressMessages(
    train_models(data[d$tr, ], target_var = d$y[d$tr], task_type = "classification", positive_class = "R",
                 methods = "LASSO", k_folds = 3, n_rep = 1, custom_features = cf)))
  res <- train(d$X, prepare_deg_folds(n_genes = 20))
  expect_gte(mean(as.integer(sub("G", "", res$Custom_output$genes)) <= 80), 0.9)
  expect_equal(as.matrix(predict_features(res, d$X[d$te, ])), as.matrix(d$X[d$te, res$Custom_output$genes]))
  # counts: log-CPM of each sample from its own library size
  res <- train(d$C, prepare_deg_folds(method = "edgeR", n_genes = 20))
  lib <- rowSums(d$C[d$te, ])
  expected <- log2((as.matrix(d$C[d$te, res$Custom_output$genes]) + 0.5) / (lib + 1) * 1e6)
  expect_equal(as.matrix(predict_features(res, d$C[d$te, ])), expected)
  expect_error(train(d$X, prepare_deg_folds(method = "edgeR")), "needs raw counts")
  # ORA: UP and DOWN are the most enriched sets, their scores are higher in R
  res <- train(d$X, prepare_deg_folds(enrichment = "ORA", gene_sets = d$sets, n_sets = 2))
  expect_setequal(names(res$Custom_output$sets), c("UP", "DOWN"))
  expect_true(all(res$Custom_output$sets$UP == 1) && all(res$Custom_output$sets$DOWN == -1))
  scores <- predict_features(res, d$X[d$te, ])
  expect_true(all(colMeans(scores[d$y[d$te] == "R", ]) > colMeans(scores[d$y[d$te] == "NR", ])))
  expect_error(prepare_deg_folds(enrichment = "ORA"), "gene_sets")
  # differentially active TFs: TF1 (activates the up genes) and TF2 (represses the down genes)
  res <- train(d$X, prepare_differential_TFs_folds(d$net, statistic = "ulm", n_tfs = 2, n_perm = 100))
  expect_setequal(res$Custom_output$tfs, c("TF1", "TF2"))
  expect_equal(res$Custom_output$tf_deg$TF[1:2], res$Custom_output$tfs)
  act <- predict_features(res, d$X[d$te, ])
  expect_true(all(colMeans(act[d$y[d$te] == "R", ]) > colMeans(act[d$y[d$te] == "NR", ])))
  # a new sample is scored alone: same activity whatever the other new samples
  expect_equal(as.matrix(predict_features(res, d$X[d$te[1:2], ])), as.matrix(act[1:2, ]))
  # limma-voom on counts
  res <- train(d$C, prepare_differential_TFs_folds(d$net, method = "voom", statistic = "ulm", n_tfs = 2, n_perm = 100))
  expect_setequal(res$Custom_output$tfs, c("TF1", "TF2"))
  expect_error(prepare_differential_TFs_folds(d$net, statistic = "gsva"), "statistic")
})

test_that("prepare_deg_folds(): DESeq2 and GSEA", {
  skip_on_cran()
  skip_on_ci()
  skip_if_not_installed("DESeq2")
  skip_if_not_installed("fgsea")
  local_temp_wd()
  set.seed(6)
  d <- sim_deg()
  train <- function(data, cf) suppressWarnings(suppressMessages(
    train_models(data[d$tr, ], target_var = d$y[d$tr], task_type = "classification", positive_class = "R",
                 methods = "LASSO", k_folds = 3, n_rep = 1, custom_features = cf)))
  res <- train(d$C, prepare_deg_folds(method = "DESeq2", n_genes = 20))
  expect_gte(mean(as.integer(sub("G", "", res$Custom_output$genes)) <= 80), 0.9)
  res <- train(d$X, prepare_deg_folds(enrichment = "GSEA", gene_sets = d$sets, n_sets = 2))
  expect_setequal(names(res$Custom_output$sets), c("UP", "DOWN"))
})

test_that("prepare_deg_folds(): gene sets given by the name of a collection", {
  skip_on_cran()
  skip_on_ci() # msigdbr >= 10 and PROGENy download their data
  skip_if_not_installed("msigdbr")
  skip_if_not_installed("limma")
  local_temp_wd()
  expect_error(load_gene_sets("GO"), "one of")
  expect_error(load_gene_sets(list(c("A", "B"))), "named list")
  custom <- list(SET = c("A", "B"))
  expect_identical(load_gene_sets(custom), custom)
  hallmark <- load_gene_sets("Hallmark")
  expect_length(hallmark, 50)
  expect_true("HALLMARK_INTERFERON_GAMMA_RESPONSE" %in% names(hallmark))
  expect_true(all(startsWith(names(load_gene_sets("KEGG")), "KEGG_")))
  expect_true(all(startsWith(names(load_gene_sets("REACTOME")), "REACTOME_")))
  progeny <- if (requireNamespace("decoupleR", quietly = TRUE)) tryCatch(load_gene_sets("PROGENy"), error = function(e) NULL)
  if (!is.null(progeny)) { # NULL offline (PROGENy is downloaded from OmniPath)
    expect_length(progeny, 14)
    expect_true(all(lengths(progeny) == 500))
  }
  # end to end on the Gide cohort (HGNC symbols), Hallmark sets chosen by ORA in each fold
  X <- t(counts_example[, rownames(coldata_example)])
  set.seed(1)
  res <- suppressWarnings(suppressMessages(
    train_models(X, target_var = coldata_example$Response, task_type = "classification", positive_class = "R",
                 methods = "LASSO", k_folds = 3, n_rep = 1,
                 custom_features = prepare_deg_folds(n_genes = 200, enrichment = "ORA", gene_sets = "Hallmark",
                                                     n_sets = 5))))
  expect_true(all(startsWith(names(res$Custom_output$sets), "HALLMARK_")))
  expect_length(predict(res, X[1:3, ]), 3)
  # prepare_gsva_folds() takes the same names
  set.seed(1)
  res <- suppressWarnings(suppressMessages(
    train_models(X, target_var = coldata_example$Response, task_type = "classification", positive_class = "R",
                 methods = "LASSO", k_folds = 3, n_rep = 1,
                 custom_features = prepare_gsva_folds("Hallmark", method = "zscore"))))
  expect_true(all(startsWith(colnames(res$Custom_output$features), "HALLMARK_")))
  expect_error(prepare_gsva_folds("GO"), "one of")
})

test_that("prepare_gsva_folds(): the scores of GSVA::gsva() on the training samples, new samples against them", {
  skip_on_cran()
  skip_if_not_installed("GSVA")
  local_temp_wd()
  set.seed(7)
  d <- sim_deg()
  fit <- function(m, x) environment(prepare_gsva_folds(d$sets, method = m)$build)$fit(x = x, method = m, min_size = 5, max_size = 500)
  x <- as.matrix(d$X[d$tr, 1:400])
  for (m in c("gsva", "ssgsea", "zscore", "plage")) {
    # GSVA >= 1.50 interface (parameter objects; GSVA 2 removed gsva(matrix, sets, method = ))
    param <- switch(m, gsva = GSVA::gsvaParam(t(x), d$sets, kcdf = "Gaussian"), ssgsea = GSVA::ssgseaParam(t(x), d$sets),
                    zscore = GSVA::zscoreParam(t(x), d$sets), plage = GSVA::plageParam(t(x), d$sets))
    ref <- suppressWarnings(utils::capture.output(r <- GSVA::gsva(param, verbose = FALSE)))
    attr(r, "geneSets") <- NULL # GSVA 2 attaches the gene sets to the scores
    expect_equal(unname(t(fit(m, x)$features)[rownames(r), ]), unname(r), tolerance = 1e-8)
  }
  # a new sample is scored against the training samples only: its score does not depend on the other new samples
  fitted <- fit("gsva", x)
  new <- as.matrix(d$X[d$te, 1:400])
  expect_equal(score_sets(fitted, new)[1:3, ], score_sets(fitted, new[1:3, ]))
  # gsva: a new sample is scored by GSVA::gsva() on the training samples plus that sample
  one <- GSVA::gsva(GSVA::gsvaParam(t(rbind(x, new[1, , drop = FALSE])), fitted$sets, kcdf = "Gaussian"), verbose = FALSE)
  expect_equal(unname(score_sets(fitted, new)[1, ]), unname(as.matrix(one)[names(fitted$sets), rownames(new)[1]]), tolerance = 1e-8)
  res <- suppressWarnings(suppressMessages(
    train_models(d$X[d$tr, ], target_var = d$y[d$tr], task_type = "classification", positive_class = "R",
                 methods = "LASSO", k_folds = 3, n_rep = 1, custom_features = prepare_gsva_folds(d$sets))))
  expect_setequal(colnames(res$Custom_output$features), names(d$sets))
  expect_length(predict(res, d$X[d$te, ]), 20)
})

test_that("prepare_easier_folds(): easier's scores on the training samples, new samples scored against them", {
  skip_on_cran()
  skip_on_ci() # easierData downloads its data from ExperimentHub
  skip_if_not_installed("easier")
  skip_if_not_installed("easierData")
  local_temp_wd()
  sigs <- suppressMessages(easierData::get_scores_signature_genes())
  genes <- unique(c(unlist(sigs), paste0("RND", 1:2000)))
  genes <- genes[!grepl("^[0-9.]+$", genes) & genes != ""]
  set.seed(8)
  n <- 60
  tpm <- matrix(2^stats::rnorm(n * length(genes), 3, 2), n, dimnames = list(paste0("S", 1:n), genes))
  scores <- c("chemokines", "Davoli_IS", "RIR")
  fit <- environment(prepare_easier_folds(scores)$build)$fit
  set.seed(1)
  utils::capture.output(ref <- suppressMessages(easier::compute_scores_immune_response(t(tpm[1:40, ]), scores, verbose = FALSE)))
  set.seed(1)
  out <- fit(x = as.data.frame(tpm[1:40, ]), scores = scores, num_rounds = 1000)
  expect_setequal(colnames(out$features), c("chemokines", "Davoli_IS", "resF_down", "resF_up", "resF"))
  expect_equal(as.matrix(out$features[, colnames(ref)]), as.matrix(ref), ignore_attr = TRUE)
  # a new sample's scores do not depend on the other new samples
  new <- as.data.frame(tpm[41:60, ])
  expect_equal(pipeML:::easier_scores(out, new)[1, ], pipeML:::easier_scores(out, new[1, ]), ignore_attr = TRUE)
  # scores of one sample alone are refused: they go in independent_features
  expect_error(prepare_easier_folds(c("CYT", "RIR")), "independent_features")
  utils::capture.output(own <- suppressMessages(easier::compute_scores_immune_response(t(tpm), "CYT", verbose = FALSE)))
  own <- data.frame(CYT = as.numeric(own[, "CYT"]), row.names = rownames(tpm))
  x <- cbind(as.data.frame(tpm), own)
  y <- ifelse(own$CYT[1:40] > stats::median(own$CYT[1:40]), "R", "NR")
  res <- suppressWarnings(suppressMessages(
    train_models(x[1:40, ], target_var = y, task_type = "classification", positive_class = "R",
                 methods = "LASSO", k_folds = 3, n_rep = 1, custom_features = prepare_easier_folds(scores, num_rounds = 50),
                 independent_features = "CYT")))
  expect_length(predict(res, x[41:60, ]), 20)
  expect_setequal(setdiff(colnames(res$Model$trainingData), ".outcome"), c(colnames(out$features), "CYT"))
})

test_that("custom folds: models of all folds trained in parallel give the sequential results", {
  skip_on_cran()
  local_temp_wd()
  d <- sim_classification(n = 70)
  d$X$g4 <- d$X$g1 + rnorm(70); d$X$g5 <- rnorm(70)
  run <- function(ncores) {
    set.seed(11)
    suppressWarnings(suppressMessages(train_models(d$X, target_var = d$y, task_type = "classification",
      positive_class = "R", methods = c("KNN", "RANGER", "XGboost", "LASSO", "RF"), k_folds = 3, n_rep = 1,
      ncores = ncores, custom_features = prepare_pca_folds(tunable = list(n_components = c(2, 3))))))
  }
  seq_res <- run(NULL)
  par_res <- run(2)
  expect_setequal(par_res$CV_metrics$model, c("KNN", "RANGER", "XGboost", "LASSO", "RF")) # KNN fitted on the workers too
  expect_equal(par_res$CV_metrics, seq_res$CV_metrics)
  for (m in names(seq_res$ML_Models)) expect_equal(par_res$ML_Models[[m]]$pred, seq_res$ML_Models[[m]]$pred, label = m)
})

test_that("combine_folds(): several fold functions side by side, with per-sample features", {
  skip_on_cran()
  local_temp_wd()
  set.seed(3)
  n <- 90
  X <- data.frame(a1 = rnorm(n), a2 = rnorm(n), a3 = rnorm(n), b1 = rnorm(n), b2 = rnorm(n), b3 = rnorm(n))
  rownames(X) <- paste0("P", seq_len(n))
  X$marker <- X$a1 + rnorm(n, sd = 0.5)
  y <- ifelse(X$a1 + X$b1 + rnorm(n, sd = 0.7) > 0, "R", "NR")
  a <- c("a1", "a2", "a3"); b <- c("b1", "b2", "b3")
  cf <- combine_folds(A = prepare_pca_folds(n_components = 2), B = prepare_pca_folds(tunable = list(n_components = c(1, 2))),
                      columns = list(a, b))
  tr <- 1:70
  res <- suppressWarnings(suppressMessages(train_models(X[tr, ], target_var = y[tr], task_type = "classification",
                                                        positive_class = "R", methods = "LASSO", k_folds = 3, n_rep = 1,
                                                        custom_features = cf, independent_features = "marker")))
  k <- res$Custom_output$Parameters$n_components
  expect_true(k %in% c(1, 2))
  expect_setequal(setdiff(colnames(res$Model$trainingData), ".outcome"),
                  c("A_PC1", "A_PC2", paste0("B_PC", seq_len(k)), "marker"))
  # final features of each part = that part alone on its columns
  pa <- stats::prcomp(X[tr, a], center = TRUE, scale. = TRUE)
  expect_equal(abs(unname(res$Model$trainingData$A_PC1)), abs(unname(pa$x[, 1])))
  # the test samples: each part projects its own columns
  new <- predict_features(res, X[-tr, ])
  expect_equal(abs(unname(new$A_PC1)), abs(unname(stats::predict(pa, X[-tr, a])[, 1])))
  expect_equal(new$marker, X$marker[-tr])
  expect_length(predict(res, X[-tr, ]), 20)
  expect_equal(nrow(compute_prediction(res, X[-tr, ], target_var = y[-tr])$Predictions), 20)
  # errors
  expect_error(combine_folds(prepare_pca_folds()), "two fold functions")
  expect_error(combine_folds(prepare_pca_folds(), function(data) NULL), "fold_features")
  expect_error(combine_folds(prepare_pca_folds(tunable = list(n_components = 1:2)),
                             prepare_pca_folds(tunable = list(n_components = 2:3))), "tune the same parameter")
  expect_error(suppressMessages(train_models(X[tr, ], target_var = y[tr], task_type = "classification", positive_class = "R",
                                             methods = "LASSO", k_folds = 3, n_rep = 1,
                                             custom_features = combine_folds(prepare_pca_folds(2), prepare_pca_folds(2)))),
               "name them")
  expect_error(suppressMessages(train_models(X[tr, ], target_var = y[tr], task_type = "classification", positive_class = "R",
                                             methods = "LASSO", k_folds = 3, n_rep = 1,
                                             custom_features = combine_folds(A = prepare_pca_folds(2), B = prepare_pca_folds(2),
                                                                             columns = list(a, b)))),
               "given to no fold function")
  # compute_lodo(): held-out cohorts built with what was learned on the others
  cohort <- rep(c("C1", "C2", "C3"), length.out = n)
  lodo <- suppressWarnings(suppressMessages(compute_lodo(X, target_var = y, positive_class = "R", cohort = cohort,
                                                         methods = "LASSO", k_folds = 3, n_rep = 1, custom_features = cf,
                                                         independent_features = "marker")))
  expect_setequal(unique(lodo$Performance$Cohort), c("C1", "C2", "C3"))
})

test_that("prepare_*_folds(): only arguments with a single value are tunable", {
  expect_error(prepare_pca_folds(tunable = list(n_components = 2:3, foo = 1)), "Not tunable in prepare_pca_folds\\(\\): foo")
  expect_error(pipeML:::check_tunable(list(gene_sets = list()), c("method", "min_size"), "prepare_gsva_folds"),
               "Not tunable in prepare_gsva_folds\\(\\): gene_sets. Tunable: method, min_size")
  expect_true(pipeML:::check_tunable(list(method = "a"), "method", "f"))
})

test_that("prepare_celltfusion_folds(): same defaults as CellTFusion(), only network and cell group arguments tunable", {
  skip_if_not_installed("CellTFusion")
  ours <- formals(prepare_celltfusion_folds)
  theirs <- formals(CellTFusion::CellTFusion)
  shared <- setdiff(names(ours), c("raw_counts", "tunable"))
  expect_true(all(shared %in% names(theirs)))
  for (arg in shared) expect_identical(ours[[arg]], theirs[[arg]], label = arg)
  expect_error(prepare_celltfusion_folds(matrix(1), tunable = list(method = c("ulm", "mlm"))), "Not tunable")
  expect_error(prepare_celltfusion_folds(matrix(1), tfs = list(A = matrix(1))), "not a list")
  expect_error(prepare_celltfusion_folds(matrix(1), dt = 1), "unused argument")
})

test_that("prepare_moon_folds(): TF anchors and upstream nodes chosen on the training samples", {
  skip_on_cran()
  skip_if_not_installed("cosmosR")
  skip_if_not("moon" %in% getNamespaceExports("cosmosR"), "cosmosR does not export moon()")
  skip_if_not_installed("decoupleR")
  local_temp_wd()
  set.seed(9)
  # 12 TFs with 30 targets each; U1 activates TF1-TF5 (active in R), U2 activates TF6-TF10, U3 TF11-TF12
  genes <- paste0("G", 1:400)
  net <- do.call(rbind, lapply(1:12, function(i) data.frame(source = paste0("TF", i), target = sample(genes, 30), mor = 1)))
  up <- data.frame(source = c(rep("U1", 5), rep("U2", 5), rep("U3", 2)), target = paste0("TF", 1:12), mor = 1)
  n <- 60
  y <- rep(c("R", "NR"), each = n / 2)
  # the TFs and upstream nodes are measured genes too (cosmosR keeps the nodes that are measured)
  x <- matrix(stats::rnorm(n * 415), n, dimnames = list(paste0("S", 1:n), c(genes, paste0("TF", 1:12), paste0("U", 1:3)))) + 5
  for (tf in paste0("TF", 1:5)) {
    tg <- net$target[net$source == tf]
    x[y == "R", tg] <- x[y == "R", tg] + 0.5
  }
  x <- as.data.frame(x)
  cf <- prepare_moon_folds(rbind(net, up), tf_network = net, statistic = "ulm", n_perm = 100, n_tfs = 6, n_nodes = 1,
                           n_steps = 2)
  res <- suppressWarnings(suppressMessages(
    train_models(x[c(1:25, 31:55), ], target_var = y[c(1:25, 31:55)], task_type = "classification",
                 positive_class = "R", methods = "LASSO", k_folds = 3, n_rep = 1, custom_features = cf)))
  expect_true(all(paste0("TF", 1:5) %in% names(res$Custom_output$anchors)))
  expect_equal(res$Custom_output$tf_deg$TF[1:5], names(res$Custom_output$anchors)[1:5]) # from the DE signature
  expect_equal(setdiff(res$Custom_output$nodes, names(res$Custom_output$anchors)), "U1") # U1 activates TF1-TF5
  new <- x[c(26:30, 56:60), ]
  expect_equal(predict_features(res, new)[1, ], predict_features(res, new[1, ]), ignore_attr = TRUE)
  expect_length(predict(res, new), 10)
})

test_that("prepare_racing_folds(): cell type profiles learned on the training samples, each sample scored alone", {
  skip_on_cran()
  skip_if_not_installed("RaCInG")
  skip_if_not_installed("nnls")
  skip_if_not_installed("multideconv") # checked by RaCInG::prepare_input_files()
  local_temp_wd()
  set.seed(4)
  net <- data.frame(source_genesymbol = paste0("L", 1:40), target_genesymbol = paste0("R", 1:40))
  genes <- c(paste0("L", 1:40), paste0("R", 1:40), paste0("G", 1:40))
  ct <- c("B", "CAF", "CD8", "Tumor")
  n <- 60
  prof <- matrix(2^stats::rnorm(length(genes) * 4, 4, 2), length(genes), dimnames = list(genes, ct))
  d <- matrix(stats::rgamma(n * 4, 2), n)
  d <- d / rowSums(d)
  dimnames(d) <- list(paste0("S", 1:n), ct)
  x <- as.data.frame(d %*% t(prof) * exp(matrix(stats::rnorm(n * length(genes), 0, 0.2), n)))
  y <- ifelse(d[, "CD8"] > stats::median(d[, "CD8"]), "R", "NR")
  cf <- prepare_racing_folds(deconv = d, cc_network = net)
  res <- suppressWarnings(suppressMessages(
    train_models(x[1:45, ], target_var = y[1:45], task_type = "classification", positive_class = "R", methods = "LASSO",
                 k_folds = 3, n_rep = 1, custom_features = cf)))
  expect_gt(stats::cor(as.numeric(as.matrix(res$Custom_output$profile)), as.numeric(prof)), 0.9)
  expect_true(all(startsWith(colnames(res$Custom_output$features), "Dir_")))
  expect_equal(predict_features(res, x[46, , drop = FALSE])[1, ], predict_features(res, x[46:50, ])[1, ], ignore_attr = TRUE)
  expect_length(predict(res, x[46:60, ]), 15)
})

test_that("prepare_mofa_folds(): MOFA weights learned on the training samples, every sample projected on them", {
  skip_on_cran()
  skip_on_ci() # MOFA2 runs mofapy2 in a basilisk environment
  skip_if_not_installed("MOFA2")
  local_temp_wd()
  set.seed(1)
  n <- 90
  z <- matrix(stats::rnorm(n * 3), n)
  v1 <- z %*% matrix(stats::rnorm(300), 3) + matrix(stats::rnorm(n * 100, sd = 0.5), n)
  v2 <- z[, 1:2] %*% matrix(stats::rnorm(100), 2) + matrix(stats::rnorm(n * 50, sd = 0.5), n)
  dimnames(v1) <- list(paste0("S", 1:n), paste0("A", 1:100))
  dimnames(v2) <- list(paste0("S", 1:n), paste0("B", 1:50))
  x <- as.data.frame(cbind(v1, v2))
  views <- list(rna = colnames(v1), meth = colnames(v2))
  out <- environment(prepare_mofa_folds(views)$build)$fit(x = x[1:70, ], n_factors = 5, scale_views = TRUE)
  expect_equal(ncol(out$features), 3)
  expect_true(all(abs(diag(stats::cor(out$features, out$Z))) > 0.99)) # MOFA's factors of the training samples
  new <- x[71:75, ]
  new[1, 1:20] <- NA
  expect_equal(pipeML:::mofa_project(out, new)[2, ], pipeML:::mofa_project(out, new[2, ])[1, ])
  y <- ifelse(z[, 2] > 0, "R", "NR")
  res <- suppressWarnings(suppressMessages(
    train_models(x[1:70, ], target_var = y[1:70], task_type = "classification", positive_class = "R", methods = "LASSO",
                 k_folds = 3, n_rep = 1, custom_features = prepare_mofa_folds(views))))
  expect_length(predict(res, x[71:90, ]), 20)
})
