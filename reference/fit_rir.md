# Learn RIR (resistance program) scoring on the training samples

Internal helper of
[`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md):
easier's `get_OE_bulk()`, with the gene means, the expression bins and
the random gene sets of the training samples. The mean of the random
gene set scores of a sample is a weighted mean of its centred genes; the
weights are kept.

## Usage

``` r
fit_rir(log_tpm, programs, num_rounds)
```

## Arguments

- log_tpm:

  log2(TPM + 1), genes x training samples.

- programs:

  Named list of gene programs
  (`easierData::get_scores_signature_genes()$RIR`).

- num_rounds:

  Number of random gene sets.

## Value

List with `mean` (gene means) and, per program, `genes` and `random`
(weights).
