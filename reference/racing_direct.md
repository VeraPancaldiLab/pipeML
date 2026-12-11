# Direct communication features of RaCInG's kernel with given cell type profiles

Internal helper of
[`prepare_racing_folds()`](https://verapancaldilab.github.io/pipeML/reference/prepare_racing_folds.md):
[`RaCInG::prepare_input_files()`](https://VeraPancaldiLab.github.io/RaCInG_package/reference/prepare_input_files.html)
(files in a temporary folder) and
[`RaCInG::compute_racing_kernel()`](https://VeraPancaldiLab.github.io/RaCInG_package/reference/compute_racing_kernel.html),
keeping every feature.

## Usage

``` r
racing_direct(x, d, profile, cc_network, expr_threshold)
```

## Arguments

- x:

  TPM (samples x genes).

- d:

  Cell fractions (samples x cell types).

- profile:

  Expression profile of each cell type (genes x cell types).

- cc_network:

  Ligand-receptor network or `NULL`.

- expr_threshold:

  Expression threshold of the ligands and receptors.

## Value

Data frame (samples x features).
