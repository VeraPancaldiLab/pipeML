# pipeML: A modular framework for leakage-free machine learning on omics data

pipeML learns global dataset features inside each cross-validation fold,
so that the held-out samples never influence the features the models are
trained on. Global dataset features are omics features whose computation
depends on the whole dataset, such as genes selected by differential
expression, pathway or transcription factor activity scores, principal
components, co-expression modules, batch-corrected profiles or cell-type
groups from deconvolution. Each feature construction step is a fold
function that learns its parameters on the training samples of a fold
and applies them to the held-out samples. The package provides prebuilt
fold functions for common omics analyses (dimensionality reduction,
co-expression networks, gene set scoring, differential expression and
enrichment, transcription factor activity, mechanistic modeling and
tumor microenvironment features), tunes their parameters together with
the model hyperparameters, and lets users write fold functions for their
own analyses. It trains and tunes classification and survival models
with repeated or leave-one-cohort-out cross-validation, selects the best
one, and evaluates it on test data or on held-out cohorts, with
confidence intervals, permutation chance levels, shuffled-label and
baseline model checks, and model explanations (SHAP values, permutation
importance, partial dependence).

## See also

Useful links:

- <https://verapancaldilab.github.io/pipeML/>

- Report bugs at <https://github.com/VeraPancaldiLab/pipeML/issues>

## Author

**Maintainer**: Marcelo Hurtado <marcelo.hurtado@inserm.fr>
([ORCID](https://orcid.org/0009-0004-6712-0864))

Authors:

- Vera Pancaldi <vera.pancaldi@inserm.fr>
  ([ORCID](https://orcid.org/0000-0002-7433-624X))
