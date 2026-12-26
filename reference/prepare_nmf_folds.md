# Non-negative matrix factorization computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the factors of a non-negative matrix factorization
([`NMF::nmf()`](https://rdrr.io/pkg/NMF/man/nmf.html)) learned on the
training samples of each fold. The basis (features x factors) is learned
on the training samples; the factor scores of every sample (training and
others) are its non-negative least squares coefficients on that basis
([`nnls::nnls()`](https://rdrr.io/pkg/nnls/man/nnls.html)), so the
training and the new samples are scored the same way. Requires the NMF
and nnls packages.

## Usage

``` r
prepare_nmf_folds(
  rank = 5,
  method = "brunet",
  nrun = 1,
  seed = 123,
  tunable = list()
)
```

## Arguments

- rank:

  Integer. Number of factors. Default 5.

- method:

  Character. NMF algorithm (`method` of
  [`NMF::nmf()`](https://rdrr.io/pkg/NMF/man/nmf.html)). Default
  `"brunet"`.

- nrun:

  Integer. Number of runs of the algorithm (the best fit is kept).
  Default 1.

- seed:

  Integer. Seed of the random starting point of NMF, the same in every
  fit, so that the factors do not depend on the random numbers of the
  session. Default 123.

- tunable:

  Named list of candidate values of `rank`, `method` or `nrun`, tuned
  with the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features` and `basis`
(features x factors).

## Details

The features (samples x features) must be non-negative (e.g. expression
in TPM or log2(TPM + 1), cell type proportions). Features that are 0 in
all the training samples of a fold are left out of its factorization.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(tpm, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_nmf_folds(rank = 5))
compute_prediction(res, tpm_test, target_var = response_test)
} # }
```
