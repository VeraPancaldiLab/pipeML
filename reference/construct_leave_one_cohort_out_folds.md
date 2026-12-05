# Construct Leave-One-Cohort-Out Folds for Cross-Validation

Generates one cross-validation fold per cohort: the model is trained on
all other cohorts and validated on that cohort.

## Usage

``` r
construct_leave_one_cohort_out_folds(train_data, batch_id, target_id)
```

## Arguments

- train_data:

  Data frame containing the training data.

- batch_id:

  Column name indicating cohort or batch membership for each sample.

- target_id:

  Column name of the target variable.

## Value

A named list with the row indices of the training samples of each fold
(all samples outside the validation cohort), named `Out_<cohort>`.

## Details

Stops with an error if there are fewer than 2 cohorts, or if a cohort
has samples of a single class (its AUROC and AUPRC could not be
computed).
