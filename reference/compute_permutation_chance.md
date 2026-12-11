# Chance level of the AUROC or C-index by permutation

The outcomes of the test samples are shuffled `n_perm` times; each time
the AUROC (classification) or the C-index (survival: the time and event
of a sample are shuffled together) of the same predictions is
recomputed. This gives the value reached without signal for these
samples. With several models predicting the same samples (one column
each), `p_adjusted` corrects for picking the best of them (max-T: the
share of permutations in which the best model reaches the observed
value).

## Usage

``` r
compute_permutation_chance(scores, outcome, n_perm = 1000)
```

## Arguments

- scores:

  Predicted scores: a vector, or a matrix with one column per model.
  Classification: higher scores for the positive class; survival: risk
  scores (higher = shorter survival).

- outcome:

  Classification: logical vector, `TRUE` for the positive samples.
  Survival: a
  [`survival::Surv`](https://rdrr.io/pkg/survival/man/Surv.html) object.

- n_perm:

  Number of permutations.

## Value

A data frame with one row per model: observed AUROC (`AUROC`) or C-index
(`CINDEX`), chance band (`Chance_lower`, `Chance_upper`: 2.5th and
97.5th percentiles of the permutation values), one-sided permutation
p-value and max-T adjusted p-value.

## Examples

``` r
set.seed(1)
positive <- rep(c(TRUE, FALSE), each = 20)
scores <- cbind(informative = rnorm(40) + positive, noise = rnorm(40))
pipeML:::compute_permutation_chance(scores, positive, n_perm = 200)
#>         Model AUROC Chance_lower Chance_upper     p_value  p_adjusted
#> 1 informative  0.85    0.3174375    0.6729375 0.004975124 0.004975124
#> 2       noise  0.53    0.3198125    0.6750625 0.338308458 0.552238806
```
