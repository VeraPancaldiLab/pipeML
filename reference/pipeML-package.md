# pipeML: A flexible and modular machine learning framework designed to support leakage-free model training through custom cross-validation fold construction

pipeML enables users to recompute global dataset features independently
within each cross-validation fold, ensuring strict separation between
training and test data, while preserving compatibility with a wide range
of machine learning algorithms for both classification and survival
tasks. Features that depend on the whole dataset, such as cell-type
deconvolution, enrichment scores, correlations or network features, are
built by a user-supplied function on the training samples of each fold
and then applied to the validation samples, so that no information leaks
from the samples used to evaluate the models. The package trains and
tunes several models with repeated or leave-one-cohort-out
cross-validation, selects the best one, and evaluates it on test data or
on held-out cohorts, with confidence intervals, permutation chance
levels and model explanations (SHAP values, permutation importance,
partial dependence).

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
