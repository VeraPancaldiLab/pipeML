# Bootstrap confidence intervals of the Brier score and the log-loss

As in
[`bootstrap_auc()`](https://verapancaldilab.github.io/pipeML/reference/bootstrap_auc.md),
the positives and the negatives are resampled separately.

## Usage

``` r
bootstrap_scores(y, yes, B = 1000)
```

## Arguments

- y:

  Logical: `TRUE` for the positive samples.

- yes:

  Predicted probability of the positive class.

- B:

  Integer. Number of bootstrap resamples. Default: 1000.

## Value

A data frame with the rows `Brier` and `LogLoss` and the columns `Lower`
and `Upper` (2.5th and 97.5th percentiles) and `Pvalue`: one-sided
bootstrap p-value of the model against the baseline that gives every
sample the proportion of positives,
`(1 + #resamples >= baseline) / (B + 1)`. The resampling is stratified,
so the baseline is the same in every resample.
