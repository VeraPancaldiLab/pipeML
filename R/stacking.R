# Stacked ensemble of the classification models trained by compute_k_fold_CV() (added 2026-12-07).

#' Build a stacked ensemble of the trained classification models
#'
#' Internal function used by \code{compute_k_fold_CV()} when \code{stacking = TRUE}. A meta-learner combines the
#' predicted probabilities of the base models (the models kept after the constant-prediction filter). It is a
#' logistic regression with non-negative coefficients and a small ridge penalty (\code{glmnet}, \code{alpha = 0},
#' \code{lambda = 0.001}, \code{lower.limits = 0}), so the ensemble is a weighted combination of the base models.
#'
#' The meta-learner is trained on the out-of-fold predictions of the base models (with their selected
#' hyperparameters), never on predictions of samples they were trained on. Its cross-validation performance is
#' estimated with the same resamples as the base models: for each resample, the meta-learner is trained on the
#' out-of-fold predictions of the other samples of the same repeat and predicts the samples of that resample. As
#' in H2O's stacked ensembles, this estimate is slightly optimistic, because the base models' hyperparameters were
#' also selected on these resamples.
#'
#' The final ensemble combines the base models trained on all training samples with a meta-learner trained on the
#' out-of-fold predictions of all samples (averaged over the repeats).
#'
#' @param base_models Named list of the final caret \code{train} objects of the base models, with their
#'   out-of-fold predictions in \code{$pred} and the selected hyperparameters in \code{$bestTune}.
#' @param target Factor (\code{"no"}/\code{"yes"}) with the outcome of the training samples, indexed by the
#'   \code{rowIndex} of the predictions.
#' @param final_data Data frame on which the base models were trained (features and \code{target}).
#' @param metric Passed to \code{calculate_cv_metrics()}.
#' @param tunable Logical. \code{TRUE} if the fold construction function had tunable arguments: each base model may
#'   then use different features, so no ensemble is built.
#'
#' @return A caret \code{train} object with \code{method = "stack"}, the cross-validation results of the ensemble
#'   in \code{$pred}, \code{$resample} and \code{$results}, and the weights of the base models in
#'   \code{$Stack_weights}; or \code{NULL} (with a warning) when no ensemble can be built.
#'
#' @keywords internal
build_stacked_model <- function(base_models, target, final_data, metric, tunable = FALSE) {

  if (tunable) {
    warning("Stacking skipped: with `fold_construction_args_tunable`, the models may use different features.",
            call. = FALSE)
    return(NULL)
  }
  if (length(base_models) < 2) {
    warning("Stacking skipped: at least 2 models are needed.", call. = FALSE)
    return(NULL)
  }
  base_names <- names(base_models)

  # Out-of-fold predictions of each base model with its selected hyperparameters
  oof <- do.call(rbind, lapply(base_names, function(name) {
    m <- base_models[[name]]
    p <- dplyr::semi_join(as.data.frame(m$pred), as.data.frame(m$bestTune), by = names(m$bestTune))
    data.frame(Resample = p$Resample, rowIndex = p$rowIndex, model = name, yes = p$yes)
  }))
  wide <- tidyr::pivot_wider(oof, id_cols = c("Resample", "rowIndex"), names_from = "model", values_from = "yes",
                             values_fn = mean)
  if (anyNA(wide[base_names])) {
    warning("Stacking skipped: some base models have no out-of-fold prediction for some samples.", call. = FALSE)
    return(NULL)
  }
  # Repeat of each resample ("Fold1.Rep2" -> "Rep2"); other fold names (e.g. leave-one-cohort-out) form one repeat
  wide$Repeat <- ifelse(grepl("\\.Rep[0-9]+$", wide$Resample), sub("^.*\\.(Rep[0-9]+)$", "\\1", wide$Resample), "Rep1")

  # Cross-validation of the meta-learner on the same resamples
  stack_pred <- do.call(rbind, lapply(unique(wide$Resample), function(r) {
    test <- wide[wide$Resample == r, ]
    train <- wide[wide$Repeat == test$Repeat[1] & wide$Resample != r, ]
    meta <- fit_stack_meta(train[base_names], target[train$rowIndex])
    yes <- if (is.null(meta)) rowMeans(as.matrix(test[base_names])) else predict_stack_meta(meta, test[base_names])
    data.frame(rowIndex = test$rowIndex, Resample = r, obs = target[test$rowIndex],
               pred = factor(ifelse(yes >= 0.5, "yes", "no"), levels = c("no", "yes")),
               no = 1 - yes, yes = yes, parameter = "none")
  }))
  res <- calculate_cv_metrics(list(Prediction_folds = stack_pred,
                                   Resample_matrix = data.frame(Accuracy = NA, Kappa = NA,
                                                                Resample = unique(stack_pred$Resample))),
                              metric, "parameter")

  # Final meta-learner: out-of-fold predictions of all samples, averaged over the repeats
  full <- stats::aggregate(as.matrix(wide[base_names]), by = list(rowIndex = wide$rowIndex), FUN = mean)
  meta <- fit_stack_meta(full[base_names], target[full$rowIndex])
  if (is.null(meta)) {
    warning("Stacking skipped: the meta-learner could not be trained.", call. = FALSE)
    return(NULL)
  }

  # caret object, so that compute_prediction(), compute_shap_values() and the plots handle it as any other model.
  # The `pred` of the base models (all out-of-fold predictions) is not needed to predict
  base <- lapply(base_models, function(m) { m$pred <- NULL; m })
  fit <- caret::train(target ~ ., data = final_data, method = stack_model_info(),
                      trControl = caret::trainControl(method = "none", classProbs = TRUE, allowParallel = FALSE),
                      tuneGrid = data.frame(parameter = "none"), base = base, meta = meta)
  fit$dots <- NULL # the base models, also kept in $finalModel
  fit$method <- "stack"
  fit$pred <- res$Prediction_folds
  fit$resample <- res$Resample_matrix
  fit$results <- res$Results_folds
  fit$bestTune <- res$bestTune
  weights <- as.matrix(stats::coef(meta))[, 1]
  fit$Stack_weights <- weights[names(weights) != "(Intercept)"]

  if (dplyr::n_distinct(stats::predict(fit, newdata = final_data, type = "prob")$yes) <= 1) {
    warning("Stacking skipped: the ensemble predicts the same value for all training samples.", call. = FALSE)
    return(NULL)
  }
  fit
}

#' Meta-learner of the stacked ensemble
#'
#' Internal helpers of \code{build_stacked_model()}: \code{fit_stack_meta()} fits a logistic regression with
#' non-negative coefficients and a small ridge penalty on the predicted probabilities of the base models;
#' \code{predict_stack_meta()} returns the probability of \code{"yes"}.
#'
#' @param z Data frame or matrix of predicted probabilities (samples x base models).
#' @param y Factor (\code{"no"}/\code{"yes"}) with the outcome of the samples.
#' @param meta A fit returned by \code{fit_stack_meta()}.
#'
#' @return \code{fit_stack_meta()}: a \code{glmnet} fit, or \code{NULL} if it cannot be fitted (for example a
#'   single class, or fewer than 2 samples of a class). \code{predict_stack_meta()}: a numeric vector.
#'
#' @keywords internal
fit_stack_meta <- function(z, y) {
  if (any(table(factor(y, levels = c("no", "yes"))) < 2)) return(NULL)
  tryCatch(glmnet::glmnet(as.matrix(z), factor(y, levels = c("no", "yes")), family = "binomial",
                          alpha = 0, lambda = 0.001, lower.limits = 0),
           error = function(e) NULL)
}

#' @rdname fit_stack_meta
#' @keywords internal
predict_stack_meta <- function(meta, z) {
  as.vector(stats::predict(meta, newx = as.matrix(z), type = "response"))
}

#' caret model definition of the stacked ensemble
#'
#' Internal: a caret custom model whose fit receives the base models and the meta-learner already trained (passed
#' through \code{caret::train(...)}), and whose predictions are the meta-learner applied to the predicted
#' probabilities of the base models.
#'
#' @return A caret model definition (list).
#'
#' @keywords internal
stack_model_info <- function() {
  list(
    label = "Stacked ensemble",
    library = "glmnet",
    type = "Classification",
    parameters = data.frame(parameter = "parameter", class = "character", label = "parameter"),
    grid = function(x, y, len = NULL, search = "grid") data.frame(parameter = "none"),
    loop = NULL,
    fit = function(x, y, wts, param, lev, last, classProbs, base, meta, ...) list(base = base, meta = meta),
    predict = function(modelFit, newdata, submodels = NULL) {
      yes <- stack_probability(modelFit, newdata)
      factor(ifelse(yes >= 0.5, "yes", "no"), levels = c("no", "yes"))
    },
    prob = function(modelFit, newdata, submodels = NULL) {
      yes <- stack_probability(modelFit, newdata)
      data.frame(no = 1 - yes, yes = yes)
    },
    sort = function(x) x,
    levels = function(x) c("no", "yes")
  )
}

#' Probability of "yes" predicted by the stacked ensemble
#'
#' @param modelFit The \code{finalModel} of the stacked ensemble: \code{base} (base models) and \code{meta}.
#' @param newdata Features of the samples to predict.
#'
#' @return Numeric vector.
#'
#' @keywords internal
stack_probability <- function(modelFit, newdata) {
  newdata <- as.data.frame(newdata)
  z <- vapply(modelFit$base, function(m) stats::predict(m, newdata = newdata, type = "prob")$yes,
              numeric(nrow(newdata)))
  z <- matrix(z, nrow = nrow(newdata), dimnames = list(NULL, names(modelFit$base)))
  predict_stack_meta(modelFit$meta, z)
}

#' Build a stacked ensemble of the trained survival models
#'
#' Internal function used by \code{compute_k_fold_CV_survival()} when \code{stacking = TRUE}. The meta-learner is a
#' Cox model with non-negative coefficients and a small ridge penalty (\code{glmnet}, \code{family = "cox"},
#' \code{alpha = 0}, \code{lambda = 0.001}, \code{lower.limits = 0}) on the risk scores of the base models, each
#' centred and scaled (the models' risk scores are on different scales), so the ensemble is a weighted combination
#' of the base models.
#'
#' As in classification (\code{build_stacked_model()}), the meta-learner is trained on the out-of-fold risk scores of
#' the base models (selected hyperparameters), and its cross-validation C-index is estimated on the same resamples:
#' for each resample, it is trained on the out-of-fold risk scores of the other samples of the same repeat. This
#' estimate is slightly optimistic, because the base models' hyperparameters were selected on these resamples.
#'
#' The final ensemble combines the base models trained on all training samples with a meta-learner trained on the
#' out-of-fold risk scores of all samples (averaged over the repeats). Its survival probabilities come from the
#' Breslow estimate of the baseline cumulative hazard on these out-of-fold scores:
#' \code{S(t | x) = exp(-H0(t) exp(lp(x)))}.
#'
#' @param models Named list of the final survival models (output of \code{compute_k_fold_CV_survival()}), with their
#'   out-of-fold risk scores in \code{$pred} and the fitted workflow in \code{$finalModel}.
#' @param outcome Data frame with the \code{time} and \code{event} of the training samples (rows = \code{rowIndex}).
#' @param tunable Logical. \code{TRUE} if the fold construction function had tunable arguments: the base models may then
#'   use different features, so no ensemble is built.
#'
#' @return A model (same structure as the other survival models, \code{model = "STACK"}) whose \code{finalModel} is
#'   a \code{pipeml_survival_stack} (base workflows, meta-learner, baseline hazard), with the weights of the base
#'   models in \code{$Stack_weights}; or \code{NULL} (with a warning) when no ensemble can be built.
#'
#' @keywords internal
build_stacked_survival <- function(models, outcome, tunable = FALSE) {
  if (tunable) {
    warning("Stacking skipped: with tunable arguments of the fold construction function, the models may use different features.",
            call. = FALSE)
    return(NULL)
  }
  if (length(models) < 2) {
    warning("Stacking skipped: at least 2 models are needed.", call. = FALSE)
    return(NULL)
  }
  base_names <- names(models)
  surv <- survival::Surv(outcome$time, outcome$event)

  # Out-of-fold risk scores of each base model with its selected hyperparameters
  oof <- do.call(rbind, lapply(base_names, function(name) {
    p <- oof_rows(models[[name]])
    data.frame(Resample = p$Resample, rowIndex = p$rowIndex, model = name, risk = p$risk)
  }))
  wide <- as.data.frame(tidyr::pivot_wider(oof, id_cols = c("Resample", "rowIndex"), names_from = "model",
                                           values_from = "risk", values_fn = mean))
  if (anyNA(wide[base_names])) {
    warning("Stacking skipped: some base models have no out-of-fold prediction for some samples.", call. = FALSE)
    return(NULL)
  }
  # Repeat of each resample ("Fold1.Rep2" -> "Rep2"); other fold names (e.g. leave-one-cohort-out) form one repeat
  wide$Repeat <- ifelse(grepl("\\.Rep[0-9]+$", wide$Resample), sub("^.*\\.(Rep[0-9]+)$", "\\1", wide$Resample), "Rep1")

  # Cross-validation of the meta-learner on the same resamples
  stack_rows <- do.call(rbind, lapply(unique(wide$Resample), function(r) {
    test <- wide[wide$Resample == r, ]
    train <- wide[wide$Repeat == test$Repeat[1] & wide$Resample != r, ]
    meta <- fit_survival_meta(train[base_names], surv[train$rowIndex])
    lp <- if (is.null(meta)) rowMeans(scale(as.matrix(test[base_names]))) else survival_meta_lp(meta, test[base_names])
    c_index <- yardstick::concordance_survival_vec(truth = surv[test$rowIndex], estimate = -lp)
    tibble::tibble(predictions = lp, model = "STACK", Resample = r, rowIndex = test$rowIndex, c_index = c_index)
  }))
  cv <- survival_model_fields(suppressMessages(aggregate_results(list(list(stack_rows)), task = "survival"))[[1]])
  if (is.null(cv)) {
    warning("Stacking skipped: the C-index of the ensemble could not be computed in every resample.", call. = FALSE)
    return(NULL)
  }

  # Final meta-learner: out-of-fold risk scores of all samples, averaged over the repeats
  full <- stats::aggregate(as.matrix(wide[base_names]), by = list(rowIndex = wide$rowIndex), FUN = mean)
  meta <- fit_survival_meta(full[base_names], surv[full$rowIndex])
  if (is.null(meta) || all(meta$weights == 0)) {
    warning("Stacking skipped: the meta-learner could not be trained (or gives every base model a weight of 0).",
            call. = FALSE)
    return(NULL)
  }
  lp <- survival_meta_lp(meta, full[base_names])
  stack <- structure(list(base = lapply(models, `[[`, "finalModel"), meta = meta,
                          baseline = breslow_cumhaz(outcome$time[full$rowIndex], outcome$event[full$rowIndex], lp)),
                     class = "pipeml_survival_stack")

  c(cv, list(model = "STACK", finalModel = stack, trainingData = models[[1]]$trainingData,
             Stack_weights = meta$weights))
}

#' Meta-learner of the survival stacked ensemble
#'
#' Internal helpers of \code{build_stacked_survival()}: \code{fit_survival_meta()} centres and scales the risk scores
#' of the base models and fits a Cox model with non-negative coefficients and a small ridge penalty;
#' \code{survival_meta_lp()} returns its linear predictor; \code{breslow_cumhaz()} estimates the baseline cumulative
#' hazard; \code{stack_linear_predictor()} and \code{stack_survival()} predict new samples with the ensemble.
#'
#' @param z Data frame or matrix of risk scores (samples x base models).
#' @param y \code{survival::Surv} object of the samples.
#' @param meta A fit returned by \code{fit_survival_meta()}.
#' @param time,event,lp Outcome and linear predictor of the training samples.
#' @param stack A \code{pipeml_survival_stack} object.
#' @param data New samples (features).
#' @param times Times at which the survival probabilities are predicted.
#'
#' @return \code{fit_survival_meta()}: a list with \code{center}, \code{scale} and \code{weights}, or \code{NULL} if it
#'   cannot be fitted (fewer than 2 events). \code{survival_meta_lp()}, \code{stack_linear_predictor()}: numeric
#'   vectors (higher = higher risk). \code{breslow_cumhaz()}: a data frame (\code{time}, \code{cumhaz}).
#'   \code{stack_survival()}: a list with one tibble (\code{.eval_time}, \code{.pred_survival}) per sample.
#'
#' @keywords internal
fit_survival_meta <- function(z, y) {
  if (sum(y[, 2]) < 2) return(NULL)
  z <- as.matrix(z)
  center <- colMeans(z)
  scale <- apply(z, 2, stats::sd)
  scale[!is.finite(scale) | scale == 0] <- 1
  x <- sweep(sweep(z, 2, center, "-"), 2, scale, "/")
  fit <- tryCatch(glmnet::glmnet(x, y, family = "cox", alpha = 0, lambda = 0.001, lower.limits = 0,
                                 standardize = FALSE),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  list(center = center, scale = scale, weights = as.matrix(stats::coef(fit))[, 1])
}

#' @rdname fit_survival_meta
#' @keywords internal
survival_meta_lp <- function(meta, z) {
  z <- as.matrix(z)[, names(meta$center), drop = FALSE]
  as.vector(sweep(sweep(z, 2, meta$center, "-"), 2, meta$scale, "/") %*% meta$weights)
}

#' @rdname fit_survival_meta
#' @keywords internal
breslow_cumhaz <- function(time, event, lp) {
  times <- sort(unique(time[event == 1]))
  risk <- exp(lp)
  events <- vapply(times, function(t) sum(time == t & event == 1), numeric(1))
  at_risk <- vapply(times, function(t) sum(risk[time >= t]), numeric(1))
  data.frame(time = times, cumhaz = cumsum(events / at_risk))
}

#' @rdname fit_survival_meta
#' @keywords internal
stack_linear_predictor <- function(stack, data) {
  z <- vapply(stack$base, function(fit) as.numeric(predict_and_evaluate_survival(fit, data, NULL, NULL)$preds$.pred),
              numeric(nrow(data)))
  z <- matrix(z, nrow = nrow(data), dimnames = list(NULL, names(stack$base)))
  survival_meta_lp(stack$meta, z)
}

#' @rdname fit_survival_meta
#' @keywords internal
stack_survival <- function(stack, data, times) {
  lp <- stack_linear_predictor(stack, data)
  cumhaz <- c(0, stack$baseline$cumhaz)[findInterval(times, stack$baseline$time) + 1]
  lapply(lp, function(l) tibble::tibble(.eval_time = times, .pred_survival = exp(-cumhaz * exp(l))))
}
