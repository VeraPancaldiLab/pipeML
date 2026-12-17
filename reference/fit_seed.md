# Seeds of the model fits

`fit_seed()`: seed of the fit of one hyperparameter setting in one fold
(`fold` = position of the fold in the folds, `setting` = row of the
grid), or of the final fits (`fold = 0, setting = 0`), from the base
seed of the run. `caret_seeds()`: the same seeds as caret's
`trainControl(seeds = )` (one vector per resample, then the final fit),
so that a model gets the same seed with and without a fold construction
function. `fold_index()`: position of a fold built by a fold
construction function among the folds (by its name, or its order when it
has none). `caret_setting_index()`: for each row of a grid, the fit of
caret's resamples that gives its predictions (models with submodels,
e.g. xgbTree with fewer `nrounds` or glmnet with other `lambda`, are
fitted once per combination of their other hyperparameters), whose seed
it takes.

## Usage

``` r
fit_seed(seed, fold, setting)

caret_seeds(seed, n_folds, n_settings)

fold_index(fold, folds, default)

caret_setting_index(method, grid)
```
