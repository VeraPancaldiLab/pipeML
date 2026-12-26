# easier immune response scores computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the easier scores
([`easier::compute_scores_immune_response()`](https://rdrr.io/pkg/easier/man/compute_scores_immune_response.html))
that are global dataset features, learned on the training samples of
each fold. chemokines: first principal component of the chemokine genes;
Davoli_IS: rank of each sample among the training samples, per gene;
RIR: genes centred on the training means, random gene sets matched on
their expression bins. On the training samples they equal easier's
scores. Requires the easier and easierData packages.

## Usage

``` r
prepare_easier_folds(
  scores = c("chemokines", "Davoli_IS", "RIR"),
  num_rounds = 1000,
  tunable = list()
)
```

## Arguments

- scores:

  Character vector. Any of `"chemokines"`, `"Davoli_IS"`, `"RIR"`
  (default: all).

- num_rounds:

  Integer. Number of random gene sets of RIR. Default 1000, as easier.

- tunable:

  Named list of candidate values of `scores` or `num_rounds`, tuned with
  the models (see
  [`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).

## Value

The `custom_features` argument of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
(see
[`fold_features()`](https://verapancaldilab.github.io/pipeML/reference/fold_features.md)).
The custom output of the final model has `features` and what is needed
to score new samples.

## Details

The other easier scores (CYT, Roh_IS, IFNy, Ayers_expIS, Tcell_inflamed,
TLS, IMPRES, MSI) are per-sample features: compute them with easier on
the training and test samples, add them as columns of the features and
name them in `independent_features`.

The features are gene expression in TPM (not log-transformed), samples x
genes, with HGNC symbols as column names. RIR gives three features
(`resF_down`, `resF_up`, `resF`).

## Examples

``` r
if (FALSE) { # \dontrun{
own <- c("CYT", "IFNy", "TLS")
per_sample <- function(tpm) as.data.frame(easier::compute_scores_immune_response(t(tpm), own))
res <- train_models(cbind(tpm, per_sample(tpm)), target_var = response, task_type = "classification",
                    positive_class = "R", custom_features = prepare_easier_folds(),
                    independent_features = own)
compute_prediction(res, cbind(tpm_test, per_sample(tpm_test)), target_var = response_test)
} # }
```
