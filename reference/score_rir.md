# RIR scores of samples

Internal helper of
[`prepare_easier_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_easier_folds.md):
the scores of easier's `compute_RIR()`, with the genes centred on the
training means.

## Usage

``` r
score_rir(rir, log_tpm)
```

## Arguments

- rir:

  Output of
  [`fit_rir()`](https://verapancaldilab.github.io/pipeML/reference/fit_rir.md).

- log_tpm:

  log2(TPM + 1), genes x samples.

## Value

Data frame with `resF_down`, `resF_up`, `resF`.
