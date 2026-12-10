#' Construct Stratified Cohort Folds for Cross-Validation
#'
#' Generates stratified k-fold cross-validation indices for multiple datasets while preserving class
#' proportions within each dataset. Supports multiple repeats.
#'
#' @param train_data Data frame containing the training data.
#' @param batch_id Column name indicating cohort or batch membership for each sample.
#' @param target_id Column name of the target variable used for stratification.
#' @param k_folds Number of folds for cross-validation.
#' @param n_rep Number of repeated cross-validation runs.
#'
#' @return A named list with the row indices of the training samples of each fold, named
#'   \code{Fold<i>.Rep<j>} (\code{k_folds} x \code{n_rep} elements).
#'
#' @details
#' Each cohort is split into \code{k_folds} folds stratified by the target, and the folds of all cohorts are
#' merged, so every fold preserves the class distribution within each cohort. Stops with an error if a cohort
#' has fewer samples than \code{k_folds}.
#'
#' @keywords internal
construct_stratified_cohort_folds = function(train_data, batch_id, target_id, k_folds, n_rep){

  ## Named cohort and target variable
  train_data = train_data %>%
    dplyr::mutate(dataset = as.factor(train_data[,batch_id]),
                  target = as.factor(train_data[,target_id]))

  # Each cohort is split into k folds: it needs at least k samples
  cohort_sizes <- table(train_data$dataset)
  if (any(cohort_sizes < k_folds)) {
    stop("Cohort(s) with fewer samples than `k_folds` (", k_folds, "): ",
         paste0(names(cohort_sizes)[cohort_sizes < k_folds], " (", cohort_sizes[cohort_sizes < k_folds], ")", collapse = ", "),
         ". Reduce `k_folds`, or remove these cohorts or merge them with another one.\n")
  }

  # Create stratified folds across different repeats
  folds_list <- purrr::map(1:n_rep, ~{
    # Split within each dataset
    dataset_folds <- train_data %>%
      dplyr::group_by(dataset) %>% #Groups data by dataset
      dplyr::group_split() %>% #Splits into a list where each dataset is a separate dataframe
      purrr::map(~{
        # get global indices for this dataset subset
        global_idx <- which(train_data$dataset == unique(.x$dataset))

        #Inside each dataset, stratified k-fold splits are created ensuring class balance
        local_folds <- caret::createFolds(.x$target, k = k_folds, returnTrain = TRUE)

        # convert local fold indices to global indices
        purrr::map(local_folds, ~ global_idx[.x])
      })

    fold_indices <- vector("list", k_folds) #Creates an empty list for k folds

    for (i in seq_len(k_folds)) {
      # Extracts the i-th fold from each dataset
      # unlist() now merges globally-corrected indices from all datasets
      fold_indices[[i]] <- unlist(purrr::map(dataset_folds, ~ .x[[i]])) #Merges fold indices from all datasets into a single vector
    }

    return(fold_indices)
  })

  multifolds <- unlist(folds_list, recursive = FALSE)

  # Name folds like "Fold1.Rep1", "Fold2.Rep1", ..., "FoldK.RepN"
  fold_names <- unlist(lapply(1:n_rep, function(rep) {
    paste0("Fold", 1:k_folds, ".Rep", rep)
  }))
  names(multifolds) <- fold_names

  return(multifolds)
}

#' Construct Leave-One-Cohort-Out Folds for Cross-Validation
#'
#' Generates one cross-validation fold per cohort: the model is trained on all other cohorts and validated on
#' that cohort.
#'
#' @param train_data Data frame containing the training data.
#' @param batch_id Column name indicating cohort or batch membership for each sample.
#' @param target_id Column name of the target variable.
#'
#' @return A named list with the row indices of the training samples of each fold (all samples outside the
#'   validation cohort), named \code{Out_<cohort>}.
#'
#' @details Stops with an error if there are fewer than 2 cohorts, or if a cohort has samples of a single class
#'   (its AUROC and AUPRC could not be computed).
#'
#' @keywords internal
construct_leave_one_cohort_out_folds = function(train_data, batch_id, target_id){

  cohort <- as.character(train_data[[batch_id]])
  cohorts <- unique(cohort)
  if (length(cohorts) < 2) {
    stop("Leave-one-cohort-out cross-validation needs at least 2 cohorts in `batch_var`.\n")
  }

  # The AUROC and AUPRC of a validation cohort need samples of both classes
  n_classes <- sapply(cohorts, function(co) length(unique(train_data[[target_id]][cohort == co])))
  if (any(n_classes < 2)) {
    stop("Cohort(s) with samples of a single class, which cannot be validation folds: ",
         paste(cohorts[n_classes < 2], collapse = ", "), ".\n")
  }

  multifolds <- lapply(cohorts, function(co) which(cohort != co))
  names(multifolds) <- paste0("Out_", make.names(cohorts))

  return(multifolds)
}

