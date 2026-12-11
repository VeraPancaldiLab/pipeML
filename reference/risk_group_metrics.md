# Hazard ratio and log-rank test of two risk groups

Internal helper of
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
(survival).

## Usage

``` r
risk_group_metrics(time, event, high, threshold)
```

## Arguments

- time, event:

  Observed outcome of the samples.

- high:

  Logical: `TRUE` for the high-risk samples.

- threshold:

  Risk score separating the groups.

## Value

A one-row data frame: `Threshold`, `N_low`, `N_high`, hazard ratio of
the high-risk group (`HR`, Cox model) with its 95% confidence interval
(`HR_lower`, `HR_upper`) and log-rank p-value (`Logrank_pvalue`); `NA`
when a group is empty.
