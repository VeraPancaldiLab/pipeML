# Package index

## Train and test

Train, tune and select the models, and evaluate the selected model on
test data

- [`train_models()`](https://verapancaldilab.github.io/pipeML/reference/train_models.md)
  : Train machine learning or survival models with custom
  cross-validation
- [`print(`*`<pipeml_fit>`*`)`](https://verapancaldilab.github.io/pipeML/reference/pipeml_fit.md)
  [`summary(`*`<pipeml_fit>`*`)`](https://verapancaldilab.github.io/pipeML/reference/pipeml_fit.md)
  [`predict(`*`<pipeml_fit>`*`)`](https://verapancaldilab.github.io/pipeML/reference/pipeml_fit.md)
  [`autoplot(`*`<pipeml_fit>`*`)`](https://verapancaldilab.github.io/pipeML/reference/pipeml_fit.md)
  : Methods for models trained by pipeML
- [`compute_prediction()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction.md)
  : Compute Prediction Metrics for a Trained Machine Learning Model
- [`plot_classification_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_classification_performance.md)
  : ROC and precision-recall curves of classification predictions
- [`plot_survival_performance()`](https://verapancaldilab.github.io/pipeML/reference/plot_survival_performance.md)
  : Kaplan-Meier curves and time-dependent AUC of survival predictions

## Model comparison

Uncertainty of the cross-validation performance, performance of all the
models on new data, and choice of another model

- [`compute_leaderboard()`](https://verapancaldilab.github.io/pipeML/reference/compute_leaderboard.md)
  : Compare the cross-validation performance of the trained models
- [`compute_prediction_models()`](https://verapancaldilab.github.io/pipeML/reference/compute_prediction_models.md)
  : Predict test samples with several of the trained models
- [`select_model()`](https://verapancaldilab.github.io/pipeML/reference/select_model.md)
  : Use another of the trained models

## Variable importance

Model interpretability

- [`compute_shap_values()`](https://verapancaldilab.github.io/pipeML/reference/compute_shap_values.md)
  : Compute SHAP Values for Machine Learning Models
- [`plot_shap_summary()`](https://verapancaldilab.github.io/pipeML/reference/plot_shap_summary.md)
  : SHAP summary plot
- [`compute_permutation_importance()`](https://verapancaldilab.github.io/pipeML/reference/compute_permutation_importance.md)
  : Permutation importance of the features of the final model
- [`plot_partial_dependence()`](https://verapancaldilab.github.io/pipeML/reference/plot_partial_dependence.md)
  : Partial dependence plot

## Multi-cohort validation and fold-aware processing

Leave-one-dataset-out validation, and processing learned inside the
folds

- [`compute_lodo()`](https://verapancaldilab.github.io/pipeML/reference/compute_lodo.md)
  : Leave-one-dataset-out (LODO) training and prediction
- [`with_fold_processing()`](https://verapancaldilab.github.io/pipeML/reference/with_fold_processing.md)
  : Add feature selection and scaling to a fold construction function
- [`prepare_test_features()`](https://verapancaldilab.github.io/pipeML/reference/prepare_test_features.md)
  : Apply the imputation, feature selection and scaling learned on the
  training samples to new samples

## Package Data

Example data

- [`data_example_classification`](https://verapancaldilab.github.io/pipeML/reference/data_example_classification.md)
  : data_example_classification
- [`data_example_survival`](https://verapancaldilab.github.io/pipeML/reference/data_example_survival.md)
  : data_example_survival
- [`counts_example`](https://verapancaldilab.github.io/pipeML/reference/counts_example.md)
  : counts_example
- [`coldata_example`](https://verapancaldilab.github.io/pipeML/reference/coldata_example.md)
  : coldata_example
