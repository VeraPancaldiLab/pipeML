# Survival analysis

``` r

library(pipeML)
library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
```

## **Survival outcomes**

`pipeML` also trains models that predict time-to-event outcomes. The
outcome has two components:

- **time**: follow-up or survival time
- **event**: whether the event occurred (1) or the observation was
  censored (0). It must be coded with these two values, without missing
  values.

Survival models are built with `parsnip` and its `censored` extension.
`censored` must be installed, but you don’t need to load it: `pipeML`
loads it when a survival task runs.

``` r

install.packages("censored")  # only needed once
```

## **Data**

`data_example_survival` is the lung cancer dataset of the `survival`
package: survival `time` in days, event indicator `status` (1 = death, 0
= censored) and 8 covariates.

``` r

data <- pipeML::data_example_survival
X <- data %>% dplyr::select(-time, -status)
time <- data$time
event <- data$status
```

Split the samples into a training and a test set, stratified by event:

``` r

set.seed(123)
train_idx <- caret::createDataPartition(event, p = 0.7, list = FALSE)

X_train <- X[train_idx, ]
X_test  <- X[-train_idx, ]
time_train <- time[train_idx]
time_test  <- time[-train_idx]
event_train <- event[train_idx]
event_test  <- event[-train_idx]
```

## **Train models**

With `task_type = "survival"`,
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
trains and tunes six survival models (Cox proportional hazards,
elastic-net Cox, parametric accelerated failure time model, conditional
inference tree, bagged CART and oblique random survival forest) with
repeated k-fold cross-validation stratified by event. `time_var` and
`event_var` are the time and event of each training sample. The best
model is selected by the concordance index (C-index).

``` r

set.seed(123) # folds and random models (forests, bagged trees) are drawn from the random numbers of the session
res_survival <- train_models(features_train = X_train,
                             task_type = "survival",
                             time_var = time_train,
                             event_var = event_train,
                             k_folds = 3,
                             n_rep = 1,
                             ncores = 2)
#> Creating stratified v-fold CV (stratified by event rate only)
#> Running cox_ph_survival 
#> Running proportional_hazards_glmnet
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Running survreg_flexsurv 
#> Running decision_tree_partykit 
#> Running bag_tree_rpart 
#> Running rand_forest_aorsf
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Best ML model found:  rand_forest_aorsf 
#> Returning model trained
```

`res_survival` prints a short summary (task, selected model, its
cross-validation C-index), `summary(res_survival)` gives the
cross-validation C-index of every model, and
`predict(res_survival, new_features)` returns the risk score of new
samples:

``` r

res_survival
#> pipeML model (survival)
#> Selected model: rand_forest_aorsf - trained on 117 samples and 8 features
#> Cross-validation C-index (mean over 3 resamples): 0.627 (SD 0.077)
#> 6 models compared: see summary() and autoplot()
summary(res_survival)
#>                         model Mean_CINDEX  SD_CINDEX
#> 1           rand_forest_aorsf   0.6272207 0.07653153
#> 2 proportional_hazards_glmnet   0.6102835 0.05812682
#> 3            survreg_flexsurv   0.5980181 0.06385587
#> 4             cox_ph_survival   0.5972575 0.05762681
#> 5              bag_tree_rpart   0.5830992 0.05837702
#> 6      decision_tree_partykit   0.5000000 0.00000000
predict(res_survival, X_test[1:5, ])
#>         2         4         6        15        17 
#> -425.3994 -275.5262 -295.2564 -390.9571 -319.1389
```

The selected model trained on all training samples with the tuned
hyperparameters (a fitted `workflows` object), and those
hyperparameters:

``` r

res_survival$Model$finalModel
#> ══ Workflow [trained] ══════════════════════════════════════════════════════════
#> Preprocessor: Formula
#> Model: rand_forest()
#> 
#> ── Preprocessor ────────────────────────────────────────────────────────────────
#> survival::Surv(time, event) ~ .
#> 
#> ── Model ───────────────────────────────────────────────────────────────────────
#> ---------- Oblique random survival forest
#> 
#>      Linear combinations: Accelerated Cox regression
#>           N observations: 117
#>                 N events: 81
#>                  N trees: 500
#>       N predictors total: 8
#>    N predictors per node: 4
#>  Average leaves per tree: 7.368
#> Min observations in leaf: 11
#>       Min events in leaf: 1
#>           OOB stat value: 0.58
#>            OOB stat type: Harrell's C-index
#>      Variable importance: anova
#> 
#> -----------------------------------------
res_survival$Model$bestTune
#> # A tibble: 1 × 3
#>   trees min_n  mtry
#>   <dbl> <dbl> <dbl>
#> 1   500    11     4
```

Cross-validation performance: mean and SD of the C-index of every model
over the resamples (the selected model first, as
`summary(res_survival)`), and the C-index of the selected model in each
resample:

``` r

res_survival$CV_metrics
#>                         model Mean_CINDEX  SD_CINDEX
#> 1           rand_forest_aorsf   0.6272207 0.07653153
#> 2 proportional_hazards_glmnet   0.6102835 0.05812682
#> 3            survreg_flexsurv   0.5980181 0.06385587
#> 4             cox_ph_survival   0.5972575 0.05762681
#> 5              bag_tree_rpart   0.5830992 0.05837702
#> 6      decision_tree_partykit   0.5000000 0.00000000
res_survival$Model$resample
#>      CINDEX   Resample
#> 1 0.6308244 Fold1.Rep1
#> 2 0.7018868 Fold2.Rep1
#> 3 0.5489510 Fold3.Rep1
```

`ggplot2::autoplot(res_survival)` plots the C-index of all models across
resamples (Figure 1); with `output_dir`, the plot is also saved there
(`CINDEX_CV_methods.pdf`).

![Figure 1. Cross-validation C-index of the trained
models.](a2_survival_files/figure-html/fig1-1.png)

Figure 1. Cross-validation C-index of the trained models.

## **Predict on test data**

``` r

pred_survival <- compute_prediction(model = res_survival,
                                    test_data = X_test,
                                    time_var = time_test,
                                    event_var = event_test)
#> Predicting survival outcomes using provided ML model...
#> 
#> Prediction finished!.................................................
```

[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
returns the same elements as for classification: `Performance`,
`Predictions` and `Threshold_metrics`, plus `Time_metrics` for survival.

`Performance` gives the C-index (`CINDEX`, the higher, the better) and
the integrated Brier score (`IBS`, the lower, the better; see below) on
the test set, with their 95% bootstrap confidence intervals (`Lower`,
`Upper`) and `Baseline`, the value of a model without information: 0.5
for the C-index (random ranking), and for the IBS the score of the
Kaplan-Meier curve of the training samples given to every sample. A
useful model beats its baseline, and `Chance_pvalue` tests it (below
0.05: better than the baseline).

``` r

pred_survival$Performance
#>   Metric  Estimate     Lower     Upper  Baseline Chance_pvalue
#> 1 CINDEX 0.6590457 0.5515964 0.7589148 0.5000000   0.002997003
#> 2    IBS 0.1569721 0.1316797 0.1849458 0.1725375   0.127872128
```

The C-index summarizes the ranking of the samples over the whole
follow-up.
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
also evaluates the predicted survival probabilities at given follow-up
times (`eval_times`; by default the 25th, 50th and 75th percentiles of
the event times of the training samples):

- **time-dependent AUC** (`AUC` in `Time_metrics`): how well the model
  separates the samples with an event by that time from those still
  event-free (0.5: random);
- **Brier score** (`Brier` in `Time_metrics`): squared difference
  between the predicted survival probability at that time and the
  observed status (0 is perfect), which also reflects calibration;
- **integrated Brier score** (`IBS` in `Performance`): the Brier score
  averaged from 0 to the last time.

``` r

pred_survival$Time_metrics
#>   Time       AUC AUC_lower AUC_upper     Brier Brier_lower Brier_upper
#> 1  135 0.7444569 0.4136667 0.9955712 0.1077744  0.06323128   0.1618506
#> 2  218 0.7701145 0.5985840 0.9212701 0.1844098  0.14282291   0.2303723
#> 3  361 0.6102456 0.4355344 0.7811460 0.3126204  0.23421919   0.3960517
```

[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
draws the plots of survival predictions: the time-dependent AUC with its
confidence intervals (`$AUC`, Figure 2; the dashed line is a random
prediction) and the Kaplan-Meier curves of the risk groups (`$KM`, next
section). It takes the output of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
or
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)

``` r

plots <- plot_survival_performance(pred_survival)
plots$AUC
```

![Figure 2. Time-dependent AUC of the selected model on the test
set.](a2_survival_files/figure-html/fig-time-auc-1.png)

Figure 2. Time-dependent AUC of the selected model on the test set.

Times relevant to the study can be given directly, in the unit of
`time_var` (here days):

``` r

compute_prediction(model = res_survival, test_data = X_test, time_var = time_test, event_var = event_test,
                   eval_times = c(180, 365))$Time_metrics
```

`Predictions` has one row per test sample: its risk score (`risk`, see
below), its risk group (`group`, see [Risk
groups](#risk-groups-and-kaplan-meier-curves)) and its observed `time`
and `event`:

``` r

head(pred_survival$Predictions)
#>         risk     group time event
#> 2  -425.3994  Low risk  455     1
#> 4  -275.5262 High risk  210     1
#> 6  -295.2564 High risk 1022     0
#> 15 -390.9571  Low risk  567     1
#> 17 -319.1389 High risk  613     1
#> 24 -465.1366  Low risk  371     1
```

### **What the risk score means**

Every survival model in pipeML predicts a **risk score** for each
sample. **A higher risk score means a higher risk: the event (coded 1 in
`event_var`, here death) is expected sooner**, so a shorter predicted
survival. A lower risk score means the event is expected later. This
holds for every model, for `predict(res, newdata)`,
`pred$Predictions$risk`, the risk groups, the Kaplan-Meier curves and
the SHAP values.

The risk score ranks the samples: it is not a probability, and its scale
depends on the model.

| Model | Risk score |
|----|----|
| `cox_ph_survival`, `proportional_hazards_glmnet`, `STACK` | Linear predictor of the Cox model: the log of the relative hazard. A difference of 1 between two samples means that the hazard of the first (its instantaneous rate of events) is e = 2.72 times that of the second |
| `survreg_flexsurv` | Linear predictor of the parametric (accelerated failure time) model, which increases with the predicted survival time, with its sign reversed |
| `decision_tree_partykit`, `bag_tree_rpart`, `rand_forest_aorsf` | Predicted survival time with its sign reversed (e.g. -400 for a predicted survival of 400 days) |

The modelling library (`parsnip`) returns all these predictions so that
higher values mean longer survival;
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
reverses their sign so that all the models are read the same way.
Because the scales differ, the risk scores of two models cannot be
compared directly, nor those of models fitted on different samples
(e.g. in different folds): only the order of the samples given by one
model counts. The **C-index** measures that order: among the pairs of
samples whose order of events is known, the share in which the sample
with the higher risk score has its event first (0.5: random, 1:
perfect).

## **Risk groups and Kaplan-Meier curves**

[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
splits the test samples into a **Low risk** and a **High risk** group
and compares them: the threshold separating them, the number of samples
in each group, the hazard ratio of the high-risk group with its 95%
confidence interval, and the log-rank test p-value. By default the cut
is the median risk of the training samples, chosen by
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
before seeing the test samples; see [Risk threshold](#risk-threshold)
for the other choices. With `compute_prediction(output_dir = )`, the
Kaplan-Meier curves of the two groups are saved there
(`Survival_KM.pdf`), with the C-index and the log-rank p-value. The
high-risk group contains the samples with the highest predicted risk
scores, so its curve is expected to drop faster.

``` r

pred_survival$Threshold_metrics
#>   Threshold N_low N_high       HR HR_lower HR_upper Logrank_pvalue
#> 1  -356.433    24     26 1.859536 0.969743 3.565765     0.05845221
```

[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
draws the Kaplan-Meier curves of these two groups (`$KM`, Figure 3),
with the number of samples at risk below:

``` r

plots$KM
```

![Figure 3. Kaplan-Meier curves of the test samples by predicted risk
group (two groups).](a2_survival_files/figure-html/fig2-1.png)

Figure 3. Kaplan-Meier curves of the test samples by predicted risk
group (two groups).

With more groups (`n_groups`), the groups are defined by quantiles of
the predicted risk and named Low/Medium/High risk (3 groups) or Group 1
(lowest risk) to Group n (highest risk). `$KM` holds the curves (`plot`)
and the table (`table`) as ggplot objects, so they can be customized:

``` r

km <- plot_survival_performance(pred_survival, n_groups = 3)$KM
km$plot + ggplot2::labs(x = "Time (days)")
```

![Figure 4. Kaplan-Meier curves of the test samples by predicted risk
group (three groups).](a2_survival_files/figure-html/fig3-1.png)

Figure 4. Kaplan-Meier curves of the test samples by predicted risk
group (three groups).

## **Compare and choose the models**

As for classification,
[`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
compares the models with the selected one (corrected resampled t-test on
the per-resample C-index) and gives the chance level of their
out-of-fold C-index by permutation.
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
applies every model (or those named in `models`) to the test set, and
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
makes another model the selected one:

``` r

compute_leaderboard(res_survival)
#>                         Model Mean_CINDEX  SD_CINDEX Difference_pvalue
#> 1           rand_forest_aorsf   0.6272207 0.07653153                NA
#> 2 proportional_hazards_glmnet   0.6102835 0.05812682         0.5984800
#> 3            survreg_flexsurv   0.5980181 0.06385587         0.1613691
#> 4             cox_ph_survival   0.5972575 0.05762681         0.3858853
#> 5              bag_tree_rpart   0.5830992 0.05837702         0.2988292
#> 6      decision_tree_partykit   0.5000000 0.00000000         0.2102037
#>   Chance_pvalue
#> 1   0.002997003
#> 2   0.000999001
#> 3   0.008991009
#> 4   0.030969031
#> 5   0.012987013
#> 6   0.999000999
pred_models <- compute_prediction_models(res_survival, X_test, time_var = time_test, event_var = event_test,
                                         models = summary(res_survival)$model[1:3])
pred_models$Summary[, c("Model", "Selected", "CV_CINDEX", "Test_CINDEX", "Chance_pvalue", "Test_HR")]
#>                         Model Selected CV_CINDEX Test_CINDEX Chance_pvalue
#> 1           rand_forest_aorsf     TRUE 0.6272207   0.6590457   0.000999001
#> 2 proportional_hazards_glmnet    FALSE 0.6102835   0.6312127   0.005994006
#> 3            survreg_flexsurv    FALSE 0.5980181   0.6371769   0.003996004
#>    Test_HR
#> 1 1.859536
#> 2 1.767655
#> 3 1.649583
plot_survival_performance(pred_models)$AUC # time-dependent AUC of the three models (one line each)
```

![](a2_survival_files/figure-html/unnamed-chunk-15-1.png)

``` r

res_second <- select_model(res_survival, summary(res_survival)$model[2])
res_second
#> pipeML model (survival)
#> Selected model: proportional_hazards_glmnet - trained on 117 samples and 8 features
#> Cross-validation C-index (mean over 3 resamples): 0.61 (SD 0.058)
#> 6 models compared: see summary() and autoplot()
```

## **Options of `train_models()`**

The options of classification are available for survival:

- **methods**: the models to train, by name, in any case
  (`"cox_ph_survival"`, `"proportional_hazards_glmnet"`,
  `"survreg_flexsurv"`, `"decision_tree_partykit"`, `"bag_tree_rpart"`,
  `"rand_forest_aorsf"`). The list of models and how to write their
  names is in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  (argument `methods`); an unknown name stops with the list of available
  models;
- **tune_grids**: grids replacing the default grid of some models, as a
  named list of data frames (one column per hyperparameter, named as
  listed in
  [`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
  section Details, e.g. `penalty` and `mixture` for
  `proportional_hazards_glmnet`);
- **random_search**: by default (`NULL`) every combination of the
  default grid is evaluated (5 evenly spaced values per hyperparameter
  over its usual range). With a number, e.g. `random_search = 5`, 5
  combinations per model are drawn at random from a finer grid over the
  same ranges (20 values per hyperparameter): new values, not the first
  5 combinations of the default grid. They are drawn once, so every fold
  evaluates the same ones (a model given a grid in `tune_grids` keeps
  it);
- **stacking**: with `TRUE`, a stacked ensemble `STACK` is added: an
  elastic-net Cox model with non-negative weights on the out-of-fold
  risk scores of the models;
- **threshold**: the cut between the low-risk and the high-risk group
  (see [Risk threshold](#risk-threshold));
- **batch_var**, **inner_cv** (see [Cross-validation
  folds](https://verapancaldilab.github.io/pipeML/articles/a1_classification.html#cross-validation-folds)
  in the classification article), **covariates**, **impute**,
  **scaling**, **feature_selection** and **custom_features**: as for
  classification (cohort-stratified or leave-one-cohort-out folds,
  clinical covariates kept unpenalized in the elastic-net Cox model,
  imputation, scaling, feature selection and features built inside the
  folds).

``` r

set.seed(123)
res_cox <- train_models(features_train = X_train,
                        task_type = "survival",
                        time_var = time_train,
                        event_var = event_train,
                        methods = c("cox_ph_survival", "proportional_hazards_glmnet"),
                        tune_grids = list(proportional_hazards_glmnet = data.frame(penalty = c(0.01, 0.05, 0.1),
                                                                                    mixture = 1)),
                        stacking = TRUE,
                        threshold = "logrank",
                        k_folds = 3,
                        n_rep = 2)
#> Creating stratified v-fold CV (stratified by event rate only)
#> Running cox_ph_survival
#> Loading required package: parsnip
#> Loading required package: survival
#> Running proportional_hazards_glmnet
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Best ML model found:  proportional_hazards_glmnet 
#> Returning model trained
summary(res_cox)
#>                         model Mean_CINDEX  SD_CINDEX
#> 1 proportional_hazards_glmnet   0.6161860 0.04836964
#> 2                       STACK   0.6132056 0.05282793
#> 3             cox_ph_survival   0.6099553 0.05788647
res_cox$ML_Models$STACK$Stack_weights
#>             cox_ph_survival proportional_hazards_glmnet 
#>                   0.1117093                   0.2832906
```

### **Risk threshold**

The cut between the low-risk and the high-risk group is chosen by
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
before seeing new samples, with `threshold` (default `NULL` =
`"median"`). Risk scores have no common scale between models fitted on
different samples, so the cut is chosen as a percentile and applied to
the final model’s risk scores on the training samples: `"median"` (50th
percentile) or `"logrank"` (the percentile, between the 10th and the
90th, whose cut of the out-of-fold risk scores gives the largest
log-rank statistic). A number is used as a risk score of the final
model. The cut is stored in `$Model$Threshold` and used by
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md).

``` r

res_cox$Model$Threshold
#> [1] 0.1901103
compute_prediction(res_cox, X_test, time_var = time_test, event_var = event_test)$Threshold_metrics
#> Predicting survival outcomes using provided ML model...
#> 
#> Prediction finished!.................................................
#>   Threshold N_low N_high       HR HR_lower HR_upper Logrank_pvalue
#> 1 0.1901103    33     17 2.058411 1.081814 3.916624     0.02369631
```

## **SHAP values**

[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
works the same way as for classification. SHAP values are in risk-score
units: positive values push the prediction towards a higher risk.

``` r

set.seed(123) # the background samples and the sampling of SHAP values are random
shap_survival <- compute_shap_values(model_trained = res_survival)
#> Computing SHAP values of the final model on 117 training samples and 8 features...
#> SHAP analysis finished!
head(shap_survival)
#>          inst         age       sex   ph.ecog    ph.karno  pat.karno  meal.cal
#> 7    8.579394  10.8721727 -25.73528 60.152269   1.9725411 53.1080945 10.755336
#> 8   -1.634929  19.6418880 -29.43554 79.884368  -0.1970442  1.5901850 11.136161
#> 9   28.885676 -15.4833965  24.18720  2.112866   4.2725832  0.9204739  6.334262
#> 10  10.219053  -0.5111529  14.40047 59.436372   2.8731978 18.8311592 16.421068
#> 11   8.840750  -8.3961695  21.92946  3.920041   3.2245906  1.7860434 -1.650319
#> 18 -20.674728  -2.6086318  14.45290 52.496234 -14.1928090 11.9296308 -4.558725
#>       wt.loss
#> 7    1.914427
#> 8   19.784342
#> 9  -12.015566
#> 10 -58.089137
#> 11 -29.350148
#> 18 -43.327428
```
