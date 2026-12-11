# Run a fold construction function in a temporary folder

Internal helper of
[`compute_k_fold_CV()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV.md)
and
[`compute_k_fold_CV_survival()`](https://verapancaldilab.github.io/pipeML/reference/compute_k_fold_CV_survival.md)
(since 2026-12-07; before, the fold files were written to `Results/` in
the user's working directory). The fold function is run with the working
directory set to a new temporary folder, so the files it saves as
`Results/fold_<name>.rds` (the contract of fold construction functions,
unchanged) are written there and the user's working directory is not
touched.

## Usage

``` r
run_fold_function(fold_fun, args)
```

## Arguments

- fold_fun:

  The fold construction function.

- args:

  List of its arguments.

## Value

A list with `dir` (the temporary folder, to delete when done) and
`files` (paths of the fold files).

## Details

If no fold file is found there but new ones appear in `Results/` of the
user's working directory (a fold function whose parallel workers were
started before the call keeps their working directory), those are moved
to the temporary folder, with a warning.
