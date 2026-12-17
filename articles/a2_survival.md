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

Survival models are built with [tidymodels](https://www.tidymodels.org):
`rsample` draws the cross-validation folds, `parsnip` and its `censored`
extension define the models, `dials` builds their hyperparameter grids,
`workflows` fits them, and `yardstick` computes the C-index and the
time-dependent metrics. `censored` must be installed, but you don’t need
to load it: `pipeML` loads it when a survival task runs.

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

Printing the result gives the selected model and its cross-validation
C-index:

``` r

res_survival
#> pipeML model (survival)
#> Selected model: rand_forest_aorsf - trained on 117 samples and 8 features
#> Cross-validation C-index (mean over 3 resamples): 0.63 (SD 0.048)
#> 6 models compared: see summary() and autoplot()
```

`summary(res_survival)` (the same table as `res_survival$CV_metrics`)
gives the mean and SD of the C-index of every model across resamples,
from best to worst:

``` r

knitr::kable(summary(res_survival), digits = 3)
```

| model                       | Mean_CINDEX | SD_CINDEX |
|:----------------------------|------------:|----------:|
| rand_forest_aorsf           |       0.630 |     0.048 |
| proportional_hazards_glmnet |       0.610 |     0.058 |
| survreg_flexsurv            |       0.598 |     0.064 |
| cox_ph_survival             |       0.597 |     0.058 |
| bag_tree_rpart              |       0.583 |     0.058 |
| decision_tree_partykit      |       0.500 |     0.000 |

[`predict()`](https://rdrr.io/r/stats/predict.html) gives the risk score
of new samples (see [What the risk score
means](#what-the-risk-score-means)):

``` r

knitr::kable(data.frame(Risk = predict(res_survival, X_test[1:5, ])), digits = 3)
```

|     |     Risk |
|:----|---------:|
| 2   | -420.209 |
| 4   | -254.601 |
| 6   | -262.884 |
| 15  | -383.700 |
| 17  | -314.917 |

The selected model, trained on all training samples with the tuned
hyperparameters, is `res_survival$Model$finalModel` (a fitted
`workflows` object); its hyperparameters are in `bestTune`, and its
C-index in each resample in `resample`:

``` r

res_survival$Model$bestTune
#> # A tibble: 1 × 3
#>   trees min_n  mtry
#>   <dbl> <dbl> <dbl>
#> 1   500     2     2
res_survival$Model$resample
#>      CINDEX   Resample
#> 1 0.6559140 Fold1.Rep1
#> 2 0.6603774 Fold2.Rep1
#> 3 0.5751748 Fold3.Rep1
```

`ggplot2::autoplot(res_survival)` plots the C-index of all models across
resamples; with `output_dir`, the plot is also saved there
(`CINDEX_CV_methods.pdf`).

``` r

ggplot2::autoplot(res_survival)
```

![Figure 1. Cross-validation C-index of the trained
models.](a2_survival_files/figure-html/fig1-1.png)

Figure 1. Cross-validation C-index of the trained models.

The options below are arguments of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and can be combined. To keep the examples fast, they train the two Cox
models only. For folds built from cohorts (`batch_var`, `inner_cv`), see
the [multi-cohort
article](https://verapancaldilab.github.io/pipeML/articles/a4_lodo.md).

### **Models and hyperparameter grids**

`methods` chooses the models, by name, in any case: `"cox_ph_survival"`,
`"proportional_hazards_glmnet"`, `"survreg_flexsurv"`,
`"decision_tree_partykit"`, `"bag_tree_rpart"`, `"rand_forest_aorsf"`.
`tune_grids` replaces the default grid of some models, as a named list
of data frames with one column per hyperparameter (names in
[`?train_models`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
Details: e.g. `penalty` and `mixture` for
`proportional_hazards_glmnet`).

Use them to train only the models you would consider (fewer models also
run faster), or to search a range you know suits your data. Here, a
lasso Cox model (`mixture = 1`) with three penalties:

``` r

set.seed(123)
res_cox <- train_models(features_train = X_train, task_type = "survival",
                        time_var = time_train, event_var = event_train,
                        methods = c("cox_ph_survival", "proportional_hazards_glmnet"),
                        tune_grids = list(proportional_hazards_glmnet = data.frame(penalty = c(0.01, 0.05, 0.1),
                                                                                    mixture = 1)),
                        k_folds = 3, n_rep = 1)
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
#> Best ML model found:  proportional_hazards_glmnet 
#> Returning model trained
knitr::kable(summary(res_cox), digits = 3)
```

| model                       | Mean_CINDEX | SD_CINDEX |
|:----------------------------|------------:|----------:|
| proportional_hazards_glmnet |       0.607 |     0.052 |
| cox_ph_survival             |       0.597 |     0.058 |

``` r

res_cox$ML_Models$proportional_hazards_glmnet$bestTune
#> # A tibble: 1 × 2
#>   penalty mixture
#>     <dbl>   <dbl>
#> 1    0.01       1
```

### **Random search**

By default every combination of the default grid is evaluated (5 evenly
spaced values per hyperparameter over its usual range). With
`random_search = 5`, 5 combinations per model are drawn at random from a
finer grid over the same ranges (20 values per hyperparameter). They are
drawn once, so every fold evaluates the same ones. Use it for models
with several hyperparameters (forests, bagged trees, elastic net), where
the full grid takes long:

``` r

set.seed(123)
res_random <- train_models(features_train = X_train, task_type = "survival",
                           time_var = time_train, event_var = event_train,
                           methods = "proportional_hazards_glmnet", random_search = 5,
                           k_folds = 3, n_rep = 1)
#> Creating stratified v-fold CV (stratified by event rate only)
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
#> Best ML model found:  proportional_hazards_glmnet 
#> Returning model trained
res_random$Model$results
#> # A tibble: 5 × 4
#>        penalty mixture Mean_CINDEX SD_CINDEX
#>          <dbl>   <dbl>       <dbl>     <dbl>
#> 1 0.0264         0.263       0.606    0.0558
#> 2 0.000695       0.579       0.601    0.0539
#> 3 0.0000000001   0.211       0.601    0.0547
#> 4 0.000000483    0.737       0.601    0.0521
#> 5 1              0.526       0.5      0
```

### **Stacked ensemble**

Stacking combines several models into one: a second model (the
meta-learner) learns how much to trust each of them from their
out-of-fold risk scores, that is, scores predicted for samples the
models did not see during training. `stacking = TRUE` adds the model
`STACK`, a Cox model with non-negative weights on the out-of-fold risk
scores of the trained models; a weight of 0 leaves a model out. Use it
when several models have a similar C-index but rank the samples
differently:

``` r

set.seed(123)
res_stack <- train_models(features_train = X_train, task_type = "survival",
                          time_var = time_train, event_var = event_train,
                          methods = c("cox_ph_survival", "proportional_hazards_glmnet"), stacking = TRUE,
                          k_folds = 3, n_rep = 1)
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
res_stack$ML_Models$STACK$Stack_weights
#>             cox_ph_survival proportional_hazards_glmnet 
#>                   0.1044698                   0.2923671
```

### **Risk threshold**

`threshold` sets the cut between the low-risk and the high-risk group of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
(see [Risk groups](#risk-groups-and-kaplan-meier-curves)). It is chosen
by
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md),
before seeing new samples. Risk scores have no common scale between
models fitted on different samples, so the cut is chosen as a percentile
and applied to the final model’s risk scores on the training samples:

- `"median"` (default): the 50th percentile, two groups of the same
  size; use it when you have no reason to prefer another cut;
- `"logrank"`: the percentile, between the 10th and the 90th, whose cut
  of the out-of-fold risk scores gives the largest log-rank statistic;
  use it to separate the groups best, knowing that the groups can be
  unbalanced;
- a number: a risk score of the final model, for a cut defined
  beforehand.

``` r

set.seed(123)
res_logrank <- train_models(features_train = X_train, task_type = "survival",
                            time_var = time_train, event_var = event_train,
                            methods = "cox_ph_survival", threshold = "logrank",
                            k_folds = 3, n_rep = 1)
#> Creating stratified v-fold CV (stratified by event rate only)
#> Running cox_ph_survival 
#> Best ML model found:  cox_ph_survival 
#> Returning model trained
res_logrank$Model$Threshold
#> [1] 0.6706459
```

### **Clinical covariates and missing values**

`covariates` names clinical columns of `features_train` (age, sex,
stage…) that the model must always keep: they are never removed by
feature selection, never given to a fold construction function,
categorical ones become 0/1 columns, and the elastic-net Cox model does
not penalize them. Use it when you want to know what the other features
add to known clinical factors. `impute = "median"` fills missing values
with medians learned on the training samples of each fold (with the
default `"none"`, missing values stop
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)):

``` r

X_train_na <- X_train
X_train_na$meal.cal[1:10] <- NA # missing values, for the example
set.seed(123)
res_clin <- train_models(features_train = X_train_na, task_type = "survival",
                         time_var = time_train, event_var = event_train,
                         methods = "proportional_hazards_glmnet",
                         covariates = c("age", "sex"), impute = "median",
                         k_folds = 3, n_rep = 1)
#> Creating stratified v-fold CV (stratified by event rate only)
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
#> 
#> Building the features of all training samples
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Best ML model found:  proportional_hazards_glmnet 
#> Returning model trained
res_clin$Custom_output$Imputation
#>      inst   ph.ecog  ph.karno pat.karno  meal.cal   wt.loss       age       sex 
#>        11         1        80        80      1025         6        64         1
```

### **Scaling and feature selection inside the folds**

`scaling` (`"pooled"`, `"within_cohort"`, `"combat"`) and
`feature_selection` (`"auc"`, `"lasso"`) are learned on the training
samples of each fold and applied to its validation samples. Scale the
features when they have very different units and the model is penalized
(elastic-net Cox); select features when there are many features for few
events. For survival, `"auc"` ranks the features by their C-index and
`"lasso"` keeps the non-zero coefficients of a lasso Cox model. Don’t
scale or select features on all the samples before
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md):
the validation and test samples would then shape them.

``` r

set.seed(123)
res_sel <- train_models(features_train = X_train, task_type = "survival",
                        time_var = time_train, event_var = event_train,
                        methods = "proportional_hazards_glmnet",
                        scaling = "pooled", feature_selection = "lasso",
                        k_folds = 3, n_rep = 1)
#> Creating stratified v-fold CV (stratified by event rate only)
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
#> 
#> Building the features of all training samples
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
#> Warning: Feature selection kept fewer than 2 features: the 2 with the largest
#> univariate effect are used.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Best ML model found:  proportional_hazards_glmnet 
#> Returning model trained
res_sel$Custom_output$Selected_features
#> [1] "pat.karno" "ph.ecog"
```

Here the lasso keeps fewer than 2 features, so the 2 features with the
largest univariate C-index are used instead, with a warning.

### **Features built inside the folds**

`custom_features` builds features that depend on several samples (gene
set scores, principal components, co-expression modules…) inside each
fold, for survival as for classification. See the [custom
folds](https://verapancaldilab.github.io/pipeML/articles/a5_custom_folds.md)
and [omics fold
functions](https://verapancaldilab.github.io/pipeML/articles/a6_omics_folds.md)
articles.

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
#> 1 CINDEX 0.6302187 0.5097393 0.7374271 0.5000000    0.01098901
#> 2    IBS 0.1644841 0.1358860 0.1929926 0.1725375    0.29270729
```

How the intervals and p-values are obtained:

- **95% intervals**: the test samples are resampled with replacement
  1000 times, samples with an event and censored samples separately
  (stratified bootstrap), and the metric is computed on each resample;
  the interval goes from the 2.5th to the 97.5th percentile.
- **C-index**: the observed times and events of the test samples are
  shuffled together 1000 times, keeping the risk scores, which gives the
  C-index reached by chance (about 0.5).
  `Chance_pvalue = (1 + number of shuffles with a C-index >= the observed one) / (1000 + 1)`,
  so the smallest possible p-value is 1/1001.
- **IBS**: on the same 1000 bootstrap resamples, the IBS of the model is
  compared with that of the Kaplan-Meier baseline; `Chance_pvalue` is
  the share of resamples in which the model is no better than the
  baseline,
  `(1 + number of resamples with a model IBS >= baseline IBS) / (1000 + 1)`.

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
#> 1  135 0.7310518 0.4312560 0.9673518 0.1111858  0.06910085   0.1640164
#> 2  218 0.7740670 0.6015633 0.9197486 0.1958500  0.15167348   0.2391218
#> 3  361 0.6020656 0.4274500 0.7694106 0.3266343  0.24235341   0.4167017
```

[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
draws the plots of survival predictions: the time-dependent AUC with its
confidence intervals (`$AUC`, Figure 2; the dashed line is a random
prediction) and the Kaplan-Meier curves of the risk groups (`$KM`, next
section). It takes the output of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md),
[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
or
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md).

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
#> 2  -420.2087  Low risk  455     1
#> 4  -254.6012 High risk  210     1
#> 6  -262.8843 High risk 1022     0
#> 15 -383.7001  Low risk  567     1
#> 17 -314.9167 High risk  613     1
#> 24 -426.5415  Low risk  371     1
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
confidence interval, and the log-rank test p-value (`Logrank_pvalue`:
chi-squared test of the difference between the survival curves of the
two groups). By default the cut is the median risk of the training
samples, chosen by
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
before seeing the test samples; see [Risk threshold](#risk-threshold)
for the other choices. With `compute_prediction(output_dir = )`, the
Kaplan-Meier curves of the two groups are saved there
(`Survival_KM.pdf`), with the C-index and the log-rank p-value. The
high-risk group contains the samples with the highest predicted risk
scores, so its curve is expected to drop faster.

``` r

pred_survival$Threshold_metrics
#>   Threshold N_low N_high       HR  HR_lower HR_upper Logrank_pvalue
#> 1 -357.9034    23     27 1.407305 0.7402496  2.67546      0.2965467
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

## **SHAP values**

[`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
and
[`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md)
work as for classification. SHAP values are in risk-score units:
positive values push the prediction towards a higher risk. See the [SHAP
article](https://verapancaldilab.github.io/pipeML/articles/a3_shap.md)
for what SHAP values are and how to read the plot.

``` r

set.seed(123) # the background samples and the sampling of SHAP values are random
shap_survival <- compute_shap_values(model_trained = res_survival)
#> Computing SHAP values of the final model on 117 training samples and 8 features...
#> SHAP analysis finished!
plot_shap_summary(shap_survival)
```

![Figure 5. SHAP values of the selected survival
model.](a2_survival_files/figure-html/fig-shap-1.png)

Figure 5. SHAP values of the selected survival model.

## **Compare and choose the models**

As for classification,
[`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
compares the models with the selected one in cross-validation:

``` r

compute_leaderboard(res_survival)
#>                         Model Mean_CINDEX  SD_CINDEX Difference_pvalue
#> 1           rand_forest_aorsf   0.6304887 0.04795519                NA
#> 2 proportional_hazards_glmnet   0.6102835 0.05812682        0.18248647
#> 3            survreg_flexsurv   0.5980181 0.06385587        0.40132173
#> 4             cox_ph_survival   0.5972575 0.05762681        0.47181813
#> 5              bag_tree_rpart   0.5830992 0.05837702        0.03812770
#> 6      decision_tree_partykit   0.5000000 0.00000000        0.09652871
#>   Chance_pvalue
#> 1   0.004995005
#> 2   0.004995005
#> 3   0.012987013
#> 4   0.037962038
#> 5   0.019980020
#> 6   1.000000000
```

- **`Difference_pvalue`**: for each resample, the C-index of the model
  minus that of the selected model, tested with the corrected resampled
  t-test (Nadeau and Bengio, 2003), which accounts for the resamples
  sharing most of their training samples. A p-value above 0.05 means the
  data cannot tell the two models apart.
- **`Chance_pvalue`**: the C-index of the out-of-fold risk scores of
  each model is compared with the C-index of the same scores after
  shuffling the outcomes 1000 times; the p-value is the share of
  shuffles in which the best of all the models reaches the observed
  C-index (max-T), so it accounts for picking the best of several
  models.

[`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
applies every model (or those named in `models`) to the test set, with
`Chance_pvalue` computed as in
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
and corrected (max-T) for the number of models;
[`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
makes another model the selected one:

``` r

pred_models <- compute_prediction_models(res_survival, X_test, time_var = time_test, event_var = event_test,
                                         models = summary(res_survival)$model[1:3])
pred_models$Summary[, c("Model", "Selected", "CV_CINDEX", "Test_CINDEX", "Chance_pvalue", "Test_HR")]
#>                         Model Selected CV_CINDEX Test_CINDEX Chance_pvalue
#> 1           rand_forest_aorsf     TRUE 0.6304887   0.6302187   0.008991009
#> 2 proportional_hazards_glmnet    FALSE 0.6102835   0.6312127   0.008991009
#> 3            survreg_flexsurv    FALSE 0.5980181   0.6371769   0.007992008
#>    Test_HR
#> 1 1.407305
#> 2 1.767655
#> 3 1.649583
```

``` r

plot_survival_performance(pred_models)$AUC
```

![Figure 6. Time-dependent AUC of the three best models in
cross-validation, on the test
set.](a2_survival_files/figure-html/fig-models-1.png)

Figure 6. Time-dependent AUC of the three best models in
cross-validation, on the test set.

``` r

res_second <- select_model(res_survival, summary(res_survival)$model[2])
res_second
#> pipeML model (survival)
#> Selected model: proportional_hazards_glmnet - trained on 117 samples and 8 features
#> Cross-validation C-index (mean over 3 resamples): 0.61 (SD 0.058)
#> 6 models compared: see summary() and autoplot()
```

To compare the model with clinical variables or a published signature,
see the [baselines
article](https://verapancaldilab.github.io/pipeML/articles/a7_model_checks.md).
[`compute_label_shuffle()`](https://verapancaldilab.github.io/pipeML/reference/compute_label_shuffle.md)
reruns the pipeline on shuffled outcomes (time and event shuffled
together), as in the [classification
article](https://verapancaldilab.github.io/pipeML/articles/a1_classification.html#shuffled-training-labels),
with the C-index:

``` r

shuffled <- compute_label_shuffle(res_survival, X_train, test_data = X_test, time_var = time_test, event_var = event_test)
plot_label_shuffle(shuffled)
```
