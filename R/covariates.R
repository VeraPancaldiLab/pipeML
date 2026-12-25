# Clinical covariates and imputation of missing values inside the folds (added 2026-12-09). Both are done by
# with_fold_processing() (R/lodo.R), so they are learned on the training samples of each fold.

#' Set up the covariates, the imputation, the feature selection and the scaling of the training features
#'
#' Internal helper of \code{train_models()} and \code{compute_lodo()}. The covariates
#' are taken out of the features and coded as numbers (\code{encode_covariates()}), then added back. If covariates,
#' imputation, feature selection or scaling are used, the fold construction function is wrapped by \code{with_fold_processing()} (unless it
#' already is, as in \code{compute_lodo()}), so that it only receives the other features, the covariates are added
#' to the features it builds, and the missing values are filled inside each fold. The function building the test
#' features (stored with the selected model) does the same with what was learned on all training samples: it is
#' also set when the fold construction function was made by \code{with_fold_processing()}.
#'
#' @param features Training features (samples in rows), with the covariate columns.
#' @param covariates Names of the covariate columns of \code{features}, or \code{NULL}.
#' @param impute \code{"none"} or \code{"median"}.
#' @param scaling,feature_selection See \code{train_models()}.
#' @param fold_construction_fun,test_construction_fun Functions given to \code{train_models()}, or \code{NULL}.
#' @param independent_features Names of numeric columns of \code{features} that skip the fold construction function
#'   (see \code{train_models()}), or \code{NULL}.
#'
#' @return A list with \code{features} (other features and coded covariates), \code{fold_fun}, \code{test_fun},
#'   \code{covariates} (names of the coded covariate columns) and
#'   \code{levels} (levels of each categorical covariate, \code{NULL} for numeric ones).
#'
#' @keywords internal
setup_covariates <- function(features, covariates, impute, fold_construction_fun, test_construction_fun,
                             scaling = "none", feature_selection = "none", independent_features = NULL) {
  out <- list(features = features, fold_fun = fold_construction_fun, test_fun = test_construction_fun,
              covariates = NULL, levels = NULL)
  if (!is.null(covariates)) {
    if (!is.character(covariates)) stop("`covariates` must be the names of columns of the features.\n")
    missing <- setdiff(covariates, colnames(features))
    if (length(missing) > 0) stop("Covariates not found in the features: ", paste(missing, collapse = ", "), ".\n")
    encoded <- encode_covariates(as.data.frame(features)[covariates])
    out$features <- cbind(as.data.frame(features)[setdiff(colnames(features), covariates)], encoded$data)
    out$covariates <- colnames(encoded$data)
    out$levels <- encoded$levels
  }
  if (!is.null(independent_features)) {
    if (!is.character(independent_features)) stop("`independent_features` must be the names of columns of the features.\n")
    missing <- setdiff(independent_features, colnames(features))
    if (length(missing) > 0) {
      stop("Independent features not found in the features: ", paste(missing, collapse = ", "), ".\n")
    }
    both <- intersect(independent_features, covariates)
    if (length(both) > 0) stop("Columns given in both `covariates` and `independent_features`: ", paste(both, collapse = ", "), ".\n")
    numeric <- vapply(as.data.frame(features)[independent_features], is.numeric, logical(1))
    if (!all(numeric)) {
      stop("`independent_features` must be numeric columns (give categorical variables in `covariates`): ",
           paste(independent_features[!numeric], collapse = ", "), ".\n")
    }
    bad <- independent_features[make.names(independent_features) != independent_features]
    if (length(bad) > 0) {
      stop("Rename these independent features with syntactic names (e.g. make.names()): ", paste(bad, collapse = ", "), ".\n")
    }
  }
  if (impute == "none" && anyNA(out$features)) {
    stop("The features have missing values: use `impute = \"median\"` to fill them inside the folds, or remove them.\n")
  }
  if (inherits(fold_construction_fun, "pipeml_fold_processing")) {
    out$test_fun <- covariate_test_fun(test_construction_fun, out$levels, independent_features)
  } else if (!is.null(covariates) || !is.null(independent_features) || impute != "none" || scaling != "none" ||
             feature_selection != "none") {
    out$fold_fun <- with_fold_processing(fold_construction_fun, scaling = scaling, feature_selection = feature_selection,
                                         impute = impute, covariates = out$covariates, independent = independent_features)
    out$test_fun <- covariate_test_fun(test_construction_fun, out$levels, independent_features)
  }
  out
}

#' Code the covariates as numbers
#'
#' Numeric covariates are kept as they are. A categorical covariate (character, factor or logical) becomes one 0/1
#' column per level except the first (the reference level: the first level of a factor, otherwise the first in
#' alphabetical order), named \code{<covariate>_<level>}. The levels are learned on the training samples and used
#' as they are for new samples.
#'
#' @param covariates Data frame of covariates.
#' @param levels Levels of each covariate (output of a previous call), or \code{NULL} to learn them.
#'
#' @return A list with \code{data} (numeric data frame) and \code{levels}. Stops if a categorical covariate has
#'   missing values or a level not seen in the training samples.
#'
#' @keywords internal
encode_covariates <- function(covariates, levels = NULL) {
  if (is.null(levels)) {
    levels <- lapply(covariates, function(x) {
      if (is.numeric(x)) NULL else if (is.factor(x)) base::levels(droplevels(x)) else sort(unique(as.character(x)))
    })
  }
  coded <- lapply(names(levels), function(name) {
    x <- covariates[[name]]
    if (is.null(levels[[name]])) return(stats::setNames(data.frame(as.numeric(x)), name))
    x <- as.character(x)
    if (anyNA(x)) stop("The categorical covariate '", name, "' has missing values: remove those samples or code them as a level.\n")
    unseen <- setdiff(unique(x), levels[[name]])
    if (length(unseen) > 0) {
      stop("The covariate '", name, "' has values not seen in the training samples: ", paste(unseen, collapse = ", "), ".\n")
    }
    other <- levels[[name]][-1]
    dummies <- matrix(as.numeric(outer(x, other, "==")), nrow = length(x),
                      dimnames = list(NULL, make.names(paste(name, other, sep = "_"))))
    as.data.frame(dummies)
  })
  data <- do.call(cbind, coded)
  rownames(data) <- rownames(covariates)
  list(data = data, levels = levels)
}

#' Function building the test features with covariates and imputation
#'
#' Internal helper of \code{setup_covariates()}: the returned function (stored in \code{$Model$Test_features})
#' takes the covariates and the independent features out of the test data, builds the other features with
#' \code{test_construction_fun} (if given), adds the independent features and the coded covariates back and applies the imputation learned on all training samples
#' (\code{prepare_test_features()}).
#'
#' @param test_construction_fun Function given to \code{train_models()}, or \code{NULL}.
#' @param levels Levels of the covariates (\code{encode_covariates()}), or \code{NULL} without covariates.
#' @param independent Names of the independent features (\code{train_models(independent_features)}), or \code{NULL}.
#'
#' @return A function \code{function(custom_output, test_data)}.
#'
#' @keywords internal
covariate_test_fun <- function(test_construction_fun, levels, independent = NULL) {
  force(test_construction_fun)
  force(levels)
  force(independent)
  fun <- function(custom_output, test_data) {
    test_data <- as.data.frame(test_data)
    missing <- setdiff(names(levels), colnames(test_data))
    if (length(missing) > 0) stop("Covariates not found in the test data: ", paste(missing, collapse = ", "), ".\n")
    missing <- setdiff(independent, colnames(test_data))
    if (length(missing) > 0) stop("Independent features not found in the test data: ", paste(missing, collapse = ", "), ".\n")
    features <- test_data[setdiff(colnames(test_data), c(names(levels), independent))]
    if (!is.null(test_construction_fun)) features <- as.data.frame(test_construction_fun(custom_output$Features, features))
    if (length(independent) > 0) features <- cbind(features, test_data[independent])
    if (length(levels) > 0) features <- cbind(features, encode_covariates(test_data[names(levels)], levels)$data)
    prepare_test_features(features, custom_output)
  }
  fun
}

#' Fill missing values with medians
#'
#' @param X Data frame.
#' @param medians Named numeric vector: median of each column, learned on the training samples.
#'
#' @return \code{X} with the missing values of these columns filled.
#'
#' @keywords internal
impute_median <- function(X, medians) {
  for (name in intersect(names(medians), colnames(X))) X[[name]][is.na(X[[name]])] <- medians[[name]]
  X
}
