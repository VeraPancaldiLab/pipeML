# Apply the imputation, feature selection and scaling learned on the training samples to new samples

Apply the imputation, feature selection and scaling learned on the
training samples to new samples

## Usage

``` r
prepare_test_features(test_data, custom_output, cohort = NULL)
```

## Arguments

- test_data:

  Data frame of the features of the new samples (samples in rows), with
  the covariate columns if any: the raw features if no fold function was
  given to
  [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md),
  otherwise the features built for the new samples (for example by the
  `test` function of `custom_features`).

- custom_output:

  Custom output of a function made by
  [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
  (`Custom_output` of
  [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)),
  with `Selected_features`, `Scaling` and, if used, `Imputation` and
  `Covariates`.

- cohort:

  Cohort of each new sample, for within-cohort scaling and ComBat.
  `NULL`: the new samples are one new cohort, scaled with their own mean
  and SD (ComBat: their own location and scale).

## Value

The selected features and the covariates of the new samples, with
missing values filled and scaled.

## Examples

``` r
data(data_example_classification)
X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
y <- data_example_classification$target
set.seed(123)
train_idx <- caret::createDataPartition(y, p = 0.7, list = FALSE)
# Scaling, and selection of the 20 features with the highest univariate AUROC,
# learned inside each fold
res <- train_models(features_train = X[train_idx, ], target_var = y[train_idx],
                    task_type = "classification", positive_class = "1",
                    methods = "LASSO", k_folds = 3, n_rep = 1,
                    custom_features = with_fold_processing(scaling = "pooled",
                                                           feature_selection = "auc"))
#> 
#> Running ML models with fold 1 
#> 
#> Running ML models with fold 2 
#> 
#> Running ML models with fold 3 
#> 
#> Running LASSO ....................
#> Best ML model found:  LASSO 
#> Returning model trained
res$Custom_output$Selected_features
#> [1] "Cell.size"       "Cell.shape"      "Bare.nuclei"     "Bl.cromatin"    
#> [5] "Epith.c.size"    "Cl.thickness"    "Marg.adhesion"   "Normal.nucleoli"
#> [9] "Mitoses"        
# The same selection and scaling, learned on all training samples, applied to new samples
X_test <- prepare_test_features(X[-train_idx, ], res$Custom_output)
head(X_test)
#>     Cell.size Cell.shape Bare.nuclei Bl.cromatin Epith.c.size Cl.thickness
#> 1  -0.7181030 -0.7578077  -0.7201187  -0.1950242    -0.563846    0.1994106
#> 2   0.2436062  0.2232461   1.7071148  -0.1950242     1.683094    0.1994106
#> 3  -0.7181030 -0.7578077  -0.4504261  -0.1950242    -0.563846   -0.5055170
#> 9  -0.7181030 -0.7578077  -0.7201187  -0.9968835    -0.563846   -0.8579809
#> 15  1.2053155  0.5502640   1.4374222   0.6068350     1.683094    1.2568021
#> 17 -0.7181030 -0.7578077  -0.7201187  -0.5959539    -0.563846   -0.1530532
#>    Marg.adhesion Normal.nucleoli    Mitoses
#> 1     -0.6477527      -0.6221425 -0.3608628
#> 2      0.7266594      -0.3013607 -0.3608628
#> 3     -0.6477527      -0.6221425 -0.3608628
#> 9     -0.6477527      -0.6221425  1.7998033
#> 15     2.4446745       0.6609846  1.2596368
#> 17    -0.6477527      -0.6221425 -0.3608628
```
