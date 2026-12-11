# easier scores computed by easier

Internal helper of
[`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md):
[`easier::compute_scores_immune_response()`](https://rdrr.io/pkg/easier/man/compute_scores_immune_response.html).

## Usage

``` r
run_easier(x, scores)
```

## Arguments

- x:

  TPM (samples x genes).

- scores:

  Names of easier scores.

## Value

Data frame (samples x scores).
