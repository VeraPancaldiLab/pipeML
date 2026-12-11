# Kaplan-Meier curves by predicted risk group

Internal helper of
[`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
and
[`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md):
stratifies the samples into risk groups by their predicted risk scores,
draws the Kaplan-Meier curves of each group with the number at risk, the
log-rank test and the C-index with its confidence interval.

## Usage

``` r
plot_km_risk_groups(
  prediction,
  n_groups = 2,
  threshold = NULL,
  output_dir = NULL,
  file = "Survival_KM.pdf"
)
```

## Arguments

- prediction:

  The survival output of
  [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md):
  its `Predictions` hold the risk score and the observed `time` and
  `event` (1 = event, 0 = censored) of each test sample.

- n_groups, threshold, output_dir:

  As in
  [`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md).

- file:

  Name of the PDF file in `output_dir`.

## Value

Invisibly, a `km_plot` object.
