# Points of the ROC curve

False and true positive rates at each distinct score, from the highest;
tied scores give one point (the end of their group), so the curve does
not depend on the order of the samples.

## Usage

``` r
roc_points(score, positive)
```

## Arguments

- score:

  Predicted scores (higher: positive).

- positive:

  Logical: positive samples.

## Value

A list with `fpr` and `tpr`.
