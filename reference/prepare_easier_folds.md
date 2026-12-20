# easier immune response scores computed inside each fold

Features for `custom_features` of
[`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
and
[`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md):
the hallmarks of the immune response of easier
([`easier::compute_scores_immune_response()`](https://rdrr.io/pkg/easier/man/compute_scores_immune_response.html)).
CYT, Roh_IS, IFNy, Ayers_expIS, Tcell_inflamed, TLS, IMPRES and MSI use
each sample alone and are computed by easier. Three scores use the other
samples of the cohort: chemokines (first principal component of the
chemokine genes), Davoli_IS (rank of each sample among the samples, per
gene) and RIR (genes centred on the mean of the cohort; random gene sets
matched on the expression bins of the cohort). They are learned on the
training samples of each fold: a new sample is projected on the training
principal component, ranked among the training samples, and centred and
compared with random gene sets drawn on the training samples. The scores
of one sample alone are computed once on all the training samples,
before the cross-validation (they are found by computing the scores on a
synthetic matrix and on half of its samples: a score is of one sample
alone if no sample changes); with `scores` in `tunable`, those of all
the candidates are always included. On the training samples the scores
are those of easier (genes matched by name). Requires the easier and
easierData packages.

## Usage

``` r
prepare_easier_folds(
  scores = c("CYT", "Roh_IS", "chemokines", "Davoli_IS", "IFNy", "Ayers_expIS",
    "Tcell_inflamed", "RIR", "TLS"),
  num_rounds = 1000,
  tunable = list()
)
```

## Arguments

- scores:

  Character vector. Names of the easier scores. Default: those of
  [`easier::compute_scores_immune_response()`](https://rdrr.io/pkg/easier/man/compute_scores_immune_response.html)
  (CYT, Roh_IS, chemokines, Davoli_IS, IFNy, Ayers_expIS,
  Tcell_inflamed, RIR, TLS); IMPRES and MSI can be added.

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

The features are gene expression in TPM (not log-transformed), samples x
genes, with HGNC symbols as column names. RIR gives three features
(`resF_down`, `resF_up`, `resF`).

## Examples

``` r
if (FALSE) { # \dontrun{
res <- train_models(tpm, target_var = response, task_type = "classification", positive_class = "R",
                    custom_features = prepare_easier_folds())
} # }
```
