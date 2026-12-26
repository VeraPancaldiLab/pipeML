#' Train machine learning or survival models with custom cross-validation
#'
#' Trains several models with repeated k-fold cross-validation and hyperparameter tuning, selects the best one and
#' trains it on all training samples. Classification (two classes) and survival tasks are supported, with:
#' \itemize{
#'   \item stratified k-fold cross-validation, stratified by cohort too when \code{batch_var} is given;
#'   \item leave-one-cohort-out cross-validation (\code{inner_cv});
#'   \item features built inside each fold by a user function (\code{custom_features}), so that global dataset
#'     features (computed from several samples at once) do not leak information from the validation samples.
#' }
#' Predict new samples with \code{compute_prediction()}.
#'
#' @param features_train A data frame (or matrix) of numeric features, with samples in rows and features in columns
#'   (with \code{custom_features}, the input of the fold function, e.g. gene expression, from which it builds the
#'   features in each fold). Covariate columns
#'   named in \code{covariates} can be of any type. Missing values stop the training unless \code{impute =
#'   "median"}.
#' @param task_type Character. Prediction task type: \code{"classification"} or \code{"survival"}.
#' @param target_var Character, factor or numeric vector. Class of each sample (classification): one value per sample, in the same order
#'   as the rows of \code{features_train}, without missing values. This and the other per-sample vectors
#'   (\code{time_var}, \code{event_var}, \code{batch_var}) must have one value per row; if they have names and
#'   \code{features_train} has row names, the names must be the same samples in the same order (otherwise an error).
#' @param positive_class A single value of \code{target_var} (same type), the positive class. All other values form the
#'   negative class. It is stored with the models, so \code{compute_prediction()} does not need it.
#' @param time_var Numeric vector. Survival/follow-up time of each sample, in the same order as the rows of
#'   \code{features_train} (required for survival tasks).
#' @param event_var Numeric vector of 0/1. Event indicator of each sample (1 = event occurred, 0 = censored), in the same order
#'   as the rows of \code{features_train} (required for survival tasks).
#' @param metric Character. Performance metric for model selection and tuning (classification):
#'   \itemize{
#'     \item \code{"AUROC"} - area under the ROC curve (used when \code{NULL})
#'     \item \code{"AUPRC"} - area under the precision-recall curve
#'     \item \code{"Brier"} - Brier score (mean squared difference between the predicted probability and the
#'       outcome; the lower, the better)
#'     \item \code{"LogLoss"} - log-loss (the lower, the better)
#'   }
#'   All of them are computed in every resample and reported in \code{CV_metrics}. None of them needs a decision
#'   threshold. The metrics at a threshold (sensitivity, specificity, balanced accuracy, F1, MCC) are computed on the
#'   test set by \code{compute_prediction()}, at the threshold of the model (see \code{threshold}): in
#'   cross-validation they could only be computed at 0.5, since the threshold is chosen afterwards on the same
#'   out-of-fold predictions.
#'   Survival models are always selected by the concordance index (C-index); \code{metric} is ignored.
#' @param k_folds Integer. Number of folds of the k-fold cross-validation: each fold is used once to validate the
#'   models trained on the other folds. Default: 10. Not used with \code{inner_cv = "leave_one_cohort_out"}.
#' @param n_rep Integer. Number of times the k-fold cross-validation is repeated with new random folds (\code{k_folds}
#'   x \code{n_rep} resamples). Default: 5. Not used with \code{inner_cv = "leave_one_cohort_out"}.
#' @param batch_var Character or factor vector. Cohort/batch of each sample, in the same order as the rows of \code{features_train}.
#'   With \code{inner_cv = "kfold"}, the folds are then stratified by cohort and outcome (each cohort needs at least
#'   \code{k_folds} samples for classification). The cohort is not used as a predictor. Required with
#'   \code{inner_cv = "leave_one_cohort_out"}.
#' @param inner_cv Character. How the training samples are split into folds to tune the hyperparameters and select
#'   the model. The two options answer different questions:
#'   \itemize{
#'     \item \code{"kfold"} (default): repeated k-fold cross-validation. The samples are split at random into
#'       \code{k_folds} folds (stratified by outcome, and by cohort when \code{batch_var} is given, so that every
#'       fold holds samples of every cohort); each fold is predicted by the models trained on the other folds, and
#'       this is repeated \code{n_rep} times with new random splits (\code{k_folds} x \code{n_rep} folds). The
#'       validation samples come from the same cohorts as the training samples, so the model selected is the one
#'       that best predicts new samples of these cohorts.
#'     \item \code{"leave_one_cohort_out"}: one fold per cohort of \code{batch_var}. The models are trained on all
#'       the other cohorts and validated on the whole left-out cohort (folds named \code{Out_} followed by the
#'       cohort). The validation samples always come from a cohort the models have not seen, so the model selected
#'       is the one that best predicts a new cohort (another centre, platform or batch): use it before predicting an
#'       external cohort, or inside \code{compute_lodo()}. \code{batch_var} is required (at least 2 cohorts, each
#'       with samples of both classes, or with events for survival). \code{k_folds} and \code{n_rep} are not used:
#'       the folds are fixed by the cohorts, so there is nothing to repeat. With few cohorts, the estimate rests on
#'       few folds and varies more; every cohort weighs the same in the mean, whatever its size.
#'   }
#' @param methods Character vector. Models to train, by name (see Details). Classification: \code{"BAG"},
#'   \code{"RF"}, \code{"C50"}, \code{"GLMNET"}, \code{"KNN"}, \code{"CART"}, \code{"LASSO"}, \code{"RIDGE"},
#'   \code{"SVM_radial"}, \code{"SVM_linear"}, \code{"XGboost"}, \code{"RANGER"}, \code{"PAM"}, \code{"SPLSDA"},
#'   \code{"SDA"}, \code{"NAIVE_BAYES"}. Survival: \code{"cox_ph_survival"}, \code{"proportional_hazards_glmnet"},
#'   \code{"survreg_flexsurv"}, \code{"decision_tree_partykit"}, \code{"bag_tree_rpart"}, \code{"rand_forest_aorsf"}.
#'   \code{NULL} (default): all of them; models whose package is not installed are then skipped with a warning (a
#'   model named in \code{methods} whose package is missing stops with an error). Names can be given in any case
#'   (\code{"lasso"} for \code{"LASSO"}); an unknown name stops with the list of available models.
#' @param custom_models Named list of other \pkg{caret} models to train in addition to \code{methods}
#'   (classification). Each element is a caret method name (e.g. \code{list(PLS = "pls")}, tuned on caret's default
#'   grid of 3 values per hyperparameter, computed once on the training data) or a list with \code{method} (a caret
#'   method name or a caret custom model definition) and \code{grid} (data frame of hyperparameter combinations, one
#'   column per hyperparameter), e.g. \code{list(PLS = list(method = "pls", grid = data.frame(ncomp = 1:5)))}.
#' @param tune_grids Named list of data frames replacing the default hyperparameter grid of the models with these
#'   names (the names of \code{methods}, in any case; one column per hyperparameter, named as in the default grid of
#'   the model, see Details; one row per combination), e.g.
#'   \code{list(KNN = data.frame(k = c(5, 15, 25)))} or
#'   \code{list(proportional_hazards_glmnet = expand.grid(penalty = 10^(-3:0), mixture = c(0.5, 1)))}.
#' @param stacking Logical. If \code{TRUE}, a stacked ensemble of the trained models is added as \code{"STACK"},
#'   trained on the out-of-fold predictions of the models (see Details). It is ranked with the other models and can
#'   be selected. Default: \code{FALSE}. Not available with tunable arguments of \code{custom_features}.
#' @param random_search \code{NULL} (default) or a positive whole number.
#'   \itemize{
#'     \item \code{NULL}: grid search. Every combination of the default grid of each model is evaluated; its values
#'       are fixed in pipeML or computed from the training data (see Details).
#'     \item A number, e.g. \code{random_search = 5}: random search. For each model, 5 new combinations are drawn at
#'       random over the range of each hyperparameter: they are not taken from the default grid (not its first 5
#'       rows). Classification: drawn by the random search of \pkg{caret} for each model (e.g. \code{lambda} of the
#'       glmnet models on a log scale, \code{k} of KNN as whole numbers). Survival: 5 rows drawn at random from a
#'       finer grid over the same ranges as the default grid (20 values per hyperparameter instead of 5). Any number
#'       can be given, also more than the size of the default grid; fewer combinations are evaluated if some are
#'       drawn twice (or, for survival, if the finer grid has fewer rows).
#'   }
#'   The combinations are drawn once, before the models are fitted, so every fold evaluates the same ones; they come
#'   from the random numbers of the session (use \code{set.seed()}). LASSO and RIDGE keep \code{alpha} at 1 and 0, a
#'   model without hyperparameters is trained once, and grids given in \code{tune_grids} or \code{custom_models} are
#'   used as they are.
#' @param custom_features Features built inside each fold, so that global dataset features are learned on the
#'   training samples of each fold only. Either a fold construction function, or a list with:
#'   \itemize{
#'     \item \code{build}: the fold construction function (see below);
#'     \item \code{test} (optional): a function \code{function(custom_output, test_data)} building the features of new
#'       samples from a table in the same format as \code{features_train}, with the custom output of \code{build}
#'       learned on all training samples (e.g. \code{multideconv::replicate_deconvolution_subgroups}). It is stored
#'       with the selected model (\code{$Model$Test_features}), so that \code{compute_prediction()} is given the test
#'       samples in the same format as \code{features_train} (e.g. gene expression) and builds their features itself;
#'     \item \code{fixed}: list of arguments of \code{build} fixed across cross-validation and final training;
#'     \item \code{tunable}: list of arguments of \code{build} tuned as hyperparameters (candidate values);
#'     \item \code{cohort_arg}: name of an argument of \code{build} that receives \code{batch_var}.
#'   }
#'   \code{build} is called with \code{data} (the training features plus the outcome: a \code{target} column coded
#'   \code{"no"}/\code{"yes"} for classification, \code{time} and \code{event} columns for survival), \code{folds} and
#'   \code{bestune}. It must remove the outcome columns before building features:
#'   \itemize{
#'     \item \code{bestune = NULL} - build the features of every fold (for every combination of the tunable
#'       arguments, if any) and save them. The function can run its own parallel workers for this.
#'     \item \code{bestune} provided - rebuild features on the full dataset using the selected parameters, and
#'       return a list with the features plus the outcome columns, any custom output, and \code{bestune}
#'       (with tunable arguments: a data frame with the selected values of these arguments).
#'   }
#'   The function should save each fold as \code{"Results/fold_<fold name>.rds"} (a relative path: pipeML runs it
#'   with the working directory set to a temporary folder, so these files never reach your working directory; give
#'   files the function reads as absolute paths), a list with:
#'   \itemize{
#'     \item \code{train_data} - training features plus the outcome columns
#'     \item \code{test_data} - test features (plus \code{time} and \code{event} for survival)
#'     \item \code{obs_test} - observed outcomes of the test samples, in the order of the rows of
#'       \code{test_data} (classification)
#'     \item \code{rowIndex} - row indices of the test samples in \code{data}
#'     \item \code{fold_name} - name of the fold
#'     \item \code{params} - data frame with the values of the tunable arguments used (only with tunable
#'       arguments)
#'   }
#'   With tunable arguments, the file of a fold contains a list with one such element per combination. Use
#'   \code{impute}, \code{feature_selection} and \code{scaling} to add imputation, feature selection and scaling
#'   learned inside the folds, after the features are built; \code{compute_prediction()} then applies them to the
#'   test samples.
#' @param independent_features Character. Only with \code{custom_features}: names of columns of \code{features_train}
#'   that are per-sample features (measured on each sample alone, not global dataset features), so they do not need
#'   to be built inside the folds, e.g. the expression of a biomarker such as PD-L1 (\code{"CD274"}), the tumour mutational
#'   burden or a score computed per sample. They must be numeric. The fold construction function does not receive
#'   them; they are added to the features it builds in each fold and to the test features, and are then used as any
#'   other feature (imputed, selected and scaled; penalized in the glmnet models, unlike \code{covariates}). The test
#'   samples given to \code{compute_prediction()} and \code{predict()} must have these columns. \code{NULL}
#'   (default): every column of \code{features_train} goes to the fold construction function.
#' @param scaling Character: \code{"none"} (default), \code{"pooled"} (each feature centred and scaled with the mean and SD of
#'   the training samples of each fold, applied to its validation samples and, for the final model, to the test
#'   samples), \code{"within_cohort"} (each cohort of \code{batch_var} with its own mean and SD; needs
#'   \code{batch_var}) or \code{"combat"} (batch effects between the cohorts of \code{batch_var} removed by ComBat,
#'   learned on the training samples; a new cohort gets its own location and scale, from its features only). Learned inside the folds, after \code{custom_features}. With \code{"within_cohort"} or \code{"combat"},
#'   \code{compute_prediction()} and \code{predict()} treat all the samples they are given as one new cohort, scaled
#'   with its own mean and SD: give them one cohort at a time, with enough samples. The default is \code{"none"} here
#'   but \code{"within_cohort"} in \code{compute_lodo()}: in \code{train_models()},
#'   any scaling sends classification through the custom-fold path, and SHAP
#'   values, permutation importance and partial dependence are then given on the scaled features. glmnet and the
#'   SVMs scale the features themselves and tree models do not depend on scale; KNN does, so scale features of
#'   very different ranges for it.
#' @param feature_selection Character. Feature selection learned on the training samples of each fold (after
#'   \code{custom_features}), and on all the training samples for the final model; \code{compute_prediction()} keeps
#'   the same features in the test samples. \code{"none"}: all the features are kept. \code{"auc"}: the 20 features with the largest univariate
#'   effect, |AUROC - 0.5| (survival: |C-index - 0.5|), so that features associated in either direction are kept.
#'   \code{"lasso"}: the features with a non-zero coefficient in a LASSO model (logistic, or Cox for survival) whose
#'   penalty is chosen by 5-fold cross-validation (\code{glmnet::cv.glmnet()}, \code{lambda.min}).
#'   \code{"boruta"} (classification only, needs the \pkg{Boruta} package): the features confirmed or tentative in
#'   \code{Boruta::Boruta()}. If fewer than 2 features are kept, the 2 with the largest univariate effect are used,
#'   with a warning. Covariates are never removed.
#'   Default: \code{"none"}.
#' @param covariates Character. Names of clinical covariate columns of \code{features_train}, e.g. age, sex or stage.
#'   Unlike \code{target_var} or \code{batch_var}, which are not predictors and are given as vectors, covariates are
#'   predictors: they stay in the feature table (and in the test features given to \code{compute_prediction()} and
#'   \code{predict()}), and \code{covariates} names them.
#'   They are always kept: the fold construction function does not receive them (its features are built from the
#'   other columns), and the feature selection never removes them. In LASSO, RIDGE, GLMNET and the elastic-net Cox
#'   model they are not penalized (\code{penalty.factor = 0}): their coefficients are not shrunk, and all the 0/1
#'   columns of a categorical covariate are kept together; the other models use them as any feature. Numeric
#'   covariates are used as they are (one coefficient per unit in linear models: code an ordinal variable such as
#'   stage as a factor if that is not wanted); character, factor or logical covariates become one 0/1 column per
#'   level except the first (the reference: the first level of a factor, otherwise the first in alphabetical order),
#'   named \code{<covariate>_<level>}. The test samples must have the same columns, without new levels. \code{NULL}
#'   (default): no covariates.
#' @param impute Character. \code{"none"} (default): stops if a feature has missing values. \code{"median"}: missing
#'   values of the features and of numeric covariates are filled with the median of the training samples of each
#'   fold (the medians of all training samples are used for the final model and the test samples). Missing values in
#'   a categorical covariate are not filled.
#' @param calibrate Logical (classification). If \code{TRUE}, the predicted probabilities of the selected model are
#'   calibrated by Platt scaling: a logistic curve, \code{1 / (1 + exp(-(a + b * log(p / (1 - p)))))}, fitted on its
#'   out-of-fold predictions \code{p} (selected hyperparameters, every repeat), maps them to the observed frequency of
#'   the positive class (\code{b < 1}: the model was overconfident; \code{b > 1}: its probabilities were squeezed
#'   towards the middle). The curve is stored in \code{$Model$Calibration} and applied by \code{compute_prediction()}
#'   and \code{predict()}. The ranking of the samples, and therefore AUROC and AUPRC, do not change; probability-based
#'   scores (Brier, log-loss) and the decision threshold do. The cross-validation results are not calibrated. Default:
#'   \code{FALSE}. Not available for survival: the survival probabilities come from each model's own baseline
#'   hazard, and recalibrating them is not a one-parameter step.
#' @param threshold Number or character. Decision threshold of the selected model, chosen on its out-of-fold predictions (selected
#'   hyperparameters, every repeat), so that the test samples are not used to choose it. Stored in
#'   \code{$Model$Threshold}; with \code{select_model()}, the threshold of the new model is chosen by the same rule.
#'   \itemize{
#'     \item Classification: samples with a predicted probability (calibrated with \code{calibrate = TRUE}) of at
#'       least the threshold are predicted as positive. A number between 0 and 1 (\code{NULL}, the default: 0.5),
#'       \code{"youden"} (maximum of sensitivity + specificity - 1), \code{c(sensitivity = 0.9)} (highest threshold
#'       reaching that sensitivity) or \code{c(specificity = 0.9)} (lowest threshold reaching that specificity).
#'       \code{compute_prediction()} reports the sensitivity, specificity, predictive values and balanced accuracy of
#'       the test samples at that threshold. The cross-validation results (\code{CV_metrics}) keep 0.5.
#'     \item Survival: risk score separating the low-risk and high-risk groups. Risk scores have no common scale
#'       between the fold models and the final model, so the rules choose a percentile, applied to the final model's
#'       risk scores on the training samples: \code{"median"} (50th percentile), \code{"logrank"} (the percentile,
#'       from the 10th to the 90th, whose cut of the out-of-fold risk scores has the largest log-rank statistic), or a
#'       number (a risk score of the final model). \code{NULL} (default): \code{"median"}, so the threshold is
#'       always fixed at training, never on the test samples. \code{compute_prediction()} reports the hazard ratio of the high-risk group and the
#'       log-rank test.
#'   }
#' @param ncores Integer. Number of CPU cores for parallelization (the cross-validation folds are processed in
#'   parallel). Default: \code{NULL}: the plan set with \code{future::plan()} is used (for example
#'   \code{future::plan(future::multisession, workers = 4)}, or a cluster scheduler with \pkg{future.batchtools}),
#'   and the computation is sequential if no plan was set. For classification with \code{custom_features}, the
#'   features of the folds are built first (in parallel only with \code{future::plan()}), then every model of every
#'   fold is trained in parallel (one thread each for XGboost and RANGER).
#' @param output_dir Character. Folder where the cross-validation performance plots are saved (created if
#'   needed). \code{NULL} (default): nothing is written.
#' @param baselines Named list of baseline models, each trained on its own variables, to show what the main model adds
#'   to them. Each element is either column names of \code{features_train} (e.g. a published signature, or the
#'   clinical covariates of the main model: \code{list(clinical = c("age", "stage"))}), or a data frame of other
#'   variables of the training samples, in the same order, that the main model does not use (e.g.
#'   \code{list(clinical = clinical_train)}; the test data given to \code{compute_prediction()} must then contain
#'   these columns too). Each baseline is trained with the same arguments as the main model (same folds, models,
#'   tuning and selection rule), without \code{custom_features} or \code{feature_selection}; categorical variables
#'   are coded as 0/1 columns, as covariates. They are stored in \code{$Baselines}, and \code{compute_prediction()}
#'   and \code{compute_lodo()} compare them with the main model on the same test samples (\code{Baseline_comparison},
#'   \code{plot_baselines()}). \code{NULL} (default): no baseline.
#' @param shuffle_labels Logical. \code{TRUE}: after training, the models are trained again \code{n_shuffles} times with the
#'   same arguments (all models, tuning and selection), after shuffling the outcome of the training samples (within
#'   each cohort when \code{batch_var} is given; survival times and events together). Shuffled labels carry no
#'   information, so the cross-validation AUROC (survival: C-index) of the model selected in each shuffle shows what
#'   the whole pipeline reaches by chance: with many features and few samples, the best of many tuned models can
#'   reach a high cross-validation AUROC on noise. Stored in \code{$Label_shuffle}; \code{compute_prediction()} adds
#'   the test AUROC (C-index) of the shuffles, and \code{plot_baselines()} draws them. It takes \code{n_shuffles} times
#'   the time of the training. Default \code{FALSE}. To do it later without training again: \code{compute_label_shuffle()}.
#' @param n_shuffles Integer. Number of shuffles with \code{shuffle_labels = TRUE}. Default 100.
#'
#' @details
#' Classification trains and tunes up to 16 algorithms with \pkg{caret}: bagged trees (\code{BAG},
#' \code{treebag}), random forest (\code{RF}, \code{rf}; \code{RANGER}, \code{ranger}), C5.0 (\code{C50}),
#' elastic net (\code{GLMNET}), lasso (\code{LASSO}), ridge (\code{RIDGE}), k-nearest neighbours (\code{KNN}),
#' CART (\code{CART}, \code{rpart}), radial and linear SVM (\code{SVM_radial}, \code{SVM_linear}), XGBoost
#' (\code{XGboost}, \code{xgbTree}), and four models suited to high-dimensional omics data: nearest shrunken
#' centroids (\code{PAM}, \code{pamr}), sparse PLS discriminant analysis (\code{SPLSDA}, \code{spls}), shrinkage
#' discriminant analysis (\code{SDA}, \code{sda}) and naive Bayes (\code{NAIVE_BAYES}, \code{naivebayes}). The
#' hyperparameter grids are the same with and without \code{custom_features}.
#' Survival trains and tunes 6 models with \pkg{parsnip} and \pkg{censored}: Cox PH (\code{cox_ph_survival}),
#' elastic-net Cox (\code{proportional_hazards_glmnet}), parametric AFT (\code{survreg_flexsurv}), conditional
#' inference tree (\code{decision_tree_partykit}), bagged CART (\code{bag_tree_rpart}) and oblique random survival
#' forest (\code{rand_forest_aorsf}). The best model is selected
#' by the cross-validation \code{metric} (classification) or C-index (survival); every model is trained on all
#' training samples with its tuned hyperparameters, so \code{select_model()} can switch to another one.
#'
#' \strong{Survival risk score.} Every survival model predicts a risk score for each sample (\code{predict()},
#' \code{compute_prediction()$Predictions$risk}, SHAP values, risk groups). A higher risk score means a higher risk: the event
#' (coded 1 in \code{event_var}, e.g. death or progression) is expected sooner, so a shorter predicted survival; a
#' lower risk score means the event is expected later. The risk score ranks the samples; it is not a probability, and
#' its scale depends on the model:
#' \itemize{
#'   \item \code{cox_ph_survival}, \code{proportional_hazards_glmnet}: the linear predictor of the Cox model, the log
#'     of the relative hazard (a difference of 1 between two samples means that the hazard of the first, its
#'     instantaneous rate of events, is e = 2.72 times that of the second);
#'   \item \code{survreg_flexsurv}: the linear predictor of the parametric (accelerated failure time) model, which
#'     increases with the predicted survival time, with its sign reversed;
#'   \item \code{decision_tree_partykit}, \code{bag_tree_rpart}, \code{rand_forest_aorsf}: the predicted survival
#'     time with its sign reversed (e.g. -400 for a predicted survival of 400 days);
#'   \item \code{STACK}: the linear predictor of its Cox meta-model (as for the Cox models).
#' }
#' The modelling library (\pkg{parsnip}) returns all these predictions so that higher values mean longer survival;
#' pipeML reverses their sign so that all the models are read the same way. Because the scales differ, the risk scores
#' of two models (or of models fitted on different samples, e.g. in different folds) cannot be compared directly: only
#' the order of the samples given by one model counts. The C-index measures that order: the share of comparable pairs
#' of samples in which the sample with the higher risk score has its event first (0.5: random, 1: perfect).
#'
#' Default grids (used with \code{random_search = NULL}): every combination of a set of values per hyperparameter.
#' The values are set in pipeML to cover the usual range of each hyperparameter with few fits, for example
#' \code{lambda} of LASSO, RIDGE and GLMNET 20 values from 0.001 to 1 on a log scale (GLMNET \code{alpha} 0.25, 0.5
#' and 0.75), KNN \code{k} 3, 5, 7, 9, 11, CART \code{cp} 10 values from 0.001 to 0.1, SVM_linear \code{C} 0.25 to 4,
#' XGboost \code{nrounds} 100, 300, 500, \code{max_depth} 3, 6, 9 and \code{eta} 0.01, 0.1, 0.3. Some are computed
#' from the training data: \code{mtry} of RF and RANGER (20%, 55% and 90% of the features), \code{sigma} of
#' SVM_radial (from the distances between samples) and \code{threshold} of PAM (from \code{pamr::pamr.train()});
#' they are computed once, so every fold uses the same values. Survival grids take 5 evenly spaced values over the
#' default range of each hyperparameter in \pkg{dials} (e.g. \code{penalty} from 1e-10 to 1 on a log scale,
#' \code{mixture} from 0 to 1), with \code{min_n} capped by the size of the folds. To see the values of a model,
#' train it and look at its results, e.g. \code{res$ML_Models$KNN$results} (classification) or
#' \code{res$ML_Models$proportional_hazards_glmnet$results} (survival). Hyperparameters of each model (the column names to use in
#' \code{tune_grids}) and number of combinations:
#' \itemize{
#'   \item Classification: \code{BAG} none (trained once); \code{RF} \code{mtry} (3); \code{C50} \code{trials},
#'     \code{model}, \code{winnow} (6); \code{GLMNET} \code{alpha}, \code{lambda} (60); \code{KNN} \code{k} (5);
#'     \code{CART} \code{cp} (10); \code{LASSO} and \code{RIDGE} \code{alpha} (fixed at 1 and 0), \code{lambda} (20);
#'     \code{SVM_radial} \code{sigma}, \code{C} (9); \code{SVM_linear} \code{C} (5); \code{XGboost}
#'     \code{nrounds}, \code{max_depth}, \code{eta}, \code{gamma}, \code{colsample_bytree},
#'     \code{min_child_weight}, \code{subsample} (27); \code{RANGER} \code{mtry}, \code{splitrule},
#'     \code{min.node.size} (12); \code{PAM} \code{threshold} (5); \code{SPLSDA} \code{K}, \code{eta},
#'     \code{kappa} (9); \code{SDA} \code{diagonal}, \code{lambda} (6); \code{NAIVE_BAYES} \code{laplace},
#'     \code{usekernel}, \code{adjust} (2).
#'   \item Survival: \code{cox_ph_survival} and \code{survreg_flexsurv} none; \code{proportional_hazards_glmnet}
#'     \code{penalty}, \code{mixture} (25); \code{decision_tree_partykit} \code{tree_depth}, \code{min_n} (25);
#'     \code{bag_tree_rpart} \code{trees} (5); \code{rand_forest_aorsf} \code{trees}, \code{min_n}, \code{mtry}
#'     (75).
#' }
#' Each combination is evaluated in every fold (\code{k_folds} x \code{n_rep} fits): with \code{random_search = 5},
#' GLMNET is tuned on 5 new random combinations instead of the 60 of its default grid.
#'
#' With \code{stacking = TRUE}, the meta-learner of the ensemble is trained on the out-of-fold predictions of the
#' models: a logistic regression (classification) or a Cox model on the scaled risk scores (survival), with
#' non-negative weights. Its cross-validation performance is estimated on the same resamples (for each resample, it
#' is trained on the out-of-fold predictions of the other samples). As for H2O's stacked ensembles, this estimate is
#' slightly optimistic, since the models' hyperparameters were selected on the same resamples. The final ensemble
#' combines the models trained on all training samples; its weights are in \code{$Stack_weights}.
#'
#' The models receive every feature given: no feature is removed before training (near-constant and highly correlated
#' features were removed before pipeML 0.0.3). When \code{custom_features} is provided, the features of each fold
#' are built by its function on the training part and applied to the held-out part, and the final models are trained
#' on the features it builds on all training samples. See \code{vignette("a5_custom_folds", package = "pipeML")}.
#'
#' The random numbers (folds, random models, random search) are drawn from the random number state of the session:
#' call \code{set.seed()} before this function for reproducible results (also with \code{ncores}). Randomness inside
#' a fold construction function that runs its own parallel workers is not covered: seed those workers inside it.
#'
#' @return A named list of class \code{pipeml_fit} (see \code{?pipeml_fit} for its \code{print()}, \code{summary()},
#'   \code{predict()} and \code{autoplot()} methods):
#' \describe{
#'   \item{Model}{The selected model, trained on all training samples: a caret \code{train} object
#'     (classification) or a list (survival) with the same elements: \code{$finalModel} (the fitted model;
#'     survival: a fitted workflow), \code{$bestTune} (the selected hyperparameters), \code{$resample} (the
#'     performance of the selected hyperparameters in each resample: \code{AUROC}, \code{AUPRC}, \code{Brier},
#'     \code{LogLoss}, or \code{CINDEX}, and \code{Resample}), \code{$results} (one row per hyperparameter
#'     combination: \code{Mean_<metric>}, \code{SD_<metric>} across resamples, as in \code{CV_metrics}),
#'     \code{$pred} (the out-of-fold predictions of every combination: \code{Resample}, \code{rowIndex}, the
#'     hyperparameters and \code{yes}, the probability of the positive class, or \code{risk}, the risk score) and
#'     \code{$trainingData} (the training features and outcome). Survival models also have \code{$model} (the
#'     model name). Its decision threshold is in \code{$Threshold} (see \code{threshold}).}
#'   \item{ML_Models}{All trained models, each trained on all training samples. Classification: models that predict
#'     the same value for all training samples are excluded.}
#'   \item{CV_metrics}{One row per model, with the mean and SD across the cross-validation folds of every metric
#'     (classification: \code{Mean_AUROC}, \code{SD_AUROC}, \code{Mean_AUPRC}, \code{SD_AUPRC}, \code{Mean_Brier},
#'     \code{SD_Brier}, \code{Mean_LogLoss}, \code{SD_LogLoss}, sorted by \code{metric}; survival:
#'     \code{Mean_CINDEX}, \code{SD_CINDEX}, sorted by the C-index). The selected model is the first row. See
#'     \code{compute_leaderboard()} to compare them.}
#'   \item{Custom_output}{Only with \code{custom_features}: the custom output returned by its function on all
#'     training samples and, with tunable arguments, the selected feature parameters in \code{$Parameters}.}
#'   \item{Custom_output_per_model}{Only with tunable arguments of \code{custom_features}: its custom output for each model
#'     (used by \code{select_model()}).}
#'   \item{Baselines}{Only with \code{baselines}: the output of \code{train_models()} for each baseline.}
#'   \item{Label_shuffle}{Only with \code{shuffle_labels = TRUE}: \code{Summary} (\code{Metric}
#'     (\code{CV_AUROC} or \code{CV_CINDEX}), the \code{Observed} value of the selected model, the mean, SD, 2.5th,
#'     50th and 97.5th percentiles of the values with shuffled labels (\code{Null_mean}, \code{Null_SD},
#'     \code{Null_lower}, \code{Null_median}, \code{Null_upper}) and \code{Pvalue}, \code{(1 + #shuffles >=
#'     observed) / (n_shuffles + 1)}), \code{Null_distribution} (one row per shuffle: the model selected,
#'     \code{Selected_model}, \code{"none"} when every model predicted a constant, counted as 0.5, and its value) and
#'     \code{Models} (the model selected in each shuffle).}
#' }
#' The arguments of the call (except \code{features_train} and \code{baselines}) are kept in
#' \code{attr(res, "arguments")}, so that the baselines and the shuffles are trained in the same way.
#' With a \code{test} function in \code{custom_features}, or with covariates, imputation, scaling or feature
#' selection, \code{Model$Test_features} holds the function building the test features and the
#' custom output of the selected model.
#'
#' @examples
#' # --- Classification ---
#' data(data_example_classification)
#' X <- data_example_classification[, setdiff(colnames(data_example_classification), "target")]
#' y <- data_example_classification$target
#' set.seed(123) # folds and random models are drawn from the random numbers of the session
#' # Two models and few folds, so that the example runs in seconds (by default, 16 models are compared)
#' res <- train_models(features_train = X,
#'                     target_var = y,
#'                     task_type = "classification",
#'                     positive_class = "1",
#'                     metric = "AUROC",
#'                     methods = c("LASSO", "CART"),
#'                     k_folds = 3,
#'                     n_rep = 1)
#' res
#' res$CV_metrics
#'
#' \dontrun{
#' # --- Survival (six models: takes a few minutes) ---
#' data(data_example_survival)
#' X <- data_example_survival[, setdiff(colnames(data_example_survival), c("time", "status"))]
#' set.seed(123)
#' res_survival <- train_models(features_train = X,
#'                              task_type = "survival",
#'                              time_var = data_example_survival$time,
#'                              event_var = data_example_survival$status,
#'                              k_folds = 5,
#'                              n_rep = 2,
#'                              ncores = 2)
#' res_survival
#' summary(res_survival)
#' }
#'
#' @export
train_models = function(features_train, task_type = c("classification", "survival"), target_var = NULL, positive_class = NULL,
                        time_var = NULL, event_var = NULL, metric = NULL, k_folds = 10, n_rep = 5, batch_var = NULL,
                        inner_cv = c("kfold", "leave_one_cohort_out"),
                        methods = NULL, custom_models = NULL, tune_grids = NULL, stacking = FALSE,
                        random_search = NULL, custom_features = NULL, independent_features = NULL,
                        scaling = c("none", "pooled", "within_cohort", "combat"),
                        feature_selection = c("none", "auc", "lasso", "boruta"), covariates = NULL,
                        impute = c("none", "median"), calibrate = FALSE, threshold = NULL, ncores = NULL,
                        output_dir = NULL, baselines = NULL, shuffle_labels = FALSE, n_shuffles = 100){

  inner_cv <- match.arg(inner_cv)
  scaling <- match.arg(scaling)
  feature_selection <- match.arg(feature_selection)
  impute <- match.arg(impute)
  arguments <- as.list(environment()) # kept for the shuffles and the baselines

  # ---------------------------------------------------------------------------
  # Validate task_type and required arguments
  # ---------------------------------------------------------------------------
  check_sample_vectors(features_train, target_var = target_var, time_var = time_var, event_var = event_var,
                       batch_var = batch_var)

  if (length(task_type) != 1) {
    stop("`task_type` must be provided: either 'classification' or 'survival'.\n")
  }

  if (task_type == "classification") {
    if (is.null(target_var) || is.null(positive_class)) {
      stop("For classification, both `target_var` and `positive_class` must be provided.\n")
    }
    if (anyNA(target_var)) {
      stop("`target_var` contains missing values (NA). Remove those samples from `features_train` and `target_var`.\n")
    }
    if (!positive_class %in% target_var || all(target_var == positive_class)) {
      stop("`target_var` must contain samples with and without `positive_class` ('", positive_class, "'). Values found: ",
           paste(unique(target_var), collapse = ", "), ".\n")
    }
    if (is.null(metric)) metric <- "AUROC"
  } else if (task_type == "survival") {
    if (is.null(time_var) || is.null(event_var)) {
      stop("For survival, both `time_var` and `event_var` must be provided.\n")
    }
    # as.numeric() on a factor returns the position of the levels (1/2), not the 0/1 values
    if (is.factor(event_var)) event_var <- suppressWarnings(as.numeric(as.character(event_var)))
    if (!all(event_var %in% c(0, 1))) {
      stop("`event_var` must be coded 1 = event, 0 = censored, without missing values.\n")
    }
    if (!is.null(metric)) {
      warning("`metric` was set, but the task is survival. The metric argument will be ignored.\n")
    }
    if (!is.null(custom_models)) stop("`custom_models` (caret models) is only available for classification.\n")
    if (isTRUE(calibrate)) stop("`calibrate` is only available for classification.\n")
  } else {
    stop("Invalid task_type. Must be either 'classification' or 'survival'.\n")
  }

  if (inner_cv == "leave_one_cohort_out" && is.null(batch_var)) {
    stop("When `inner_cv = \"leave_one_cohort_out\"`, `batch_var` (the cohort of each sample) must be provided.\n")
  }
  if (scaling %in% c("within_cohort", "combat") && is.null(batch_var)) {
    stop("`scaling = \"", scaling, "\"` needs `batch_var` (the cohort of each sample).\n")
  }
  check_threshold(threshold, task_type)
  # Survival: the risk groups are always defined at training (median risk score of the training samples)
  if (task_type == "survival" && is.null(threshold)) threshold <- "median"
  search <- check_search(random_search)

  # Baseline models: trained first, each from the random state of the main model, so they get the same folds and the
  # main model is the same as without them (see train_baselines())
  if (!is.null(baselines)) baselines <- train_baselines(baselines, features_train, arguments)

  # Model names in any case (e.g. "lasso" for "LASSO")
  available <- if (task_type == "classification") c(names(ml_model_registry()), names(custom_models)) else
    names(survival_model_registry())
  methods <- canonical_model_names(methods, available)
  if (is.list(tune_grids) && !is.null(names(tune_grids))) names(tune_grids) <- canonical_model_names(names(tune_grids), available)

  # Custom features: fold construction function, its arguments, and the function building the test features
  custom <- parse_custom_features(custom_features)
  if (!is.null(independent_features) && is.null(custom$build)) {
    stop("`independent_features` needs `custom_features`: without it, every feature is already used as it is.\n")
  }
  fixed_args <- custom$fixed
  if (!is.null(custom$cohort_arg)) {
    if (is.null(batch_var)) stop("`custom_features$cohort_arg` needs `batch_var`.\n")
    fixed_args[[custom$cohort_arg]] <- batch_var
  }

  # Clinical covariates, imputation, feature selection and scaling inside the folds (see setup_covariates())
  setup <- setup_covariates(features_train, covariates, impute, custom$build, custom$test, scaling, feature_selection,
                            independent_features)
  features_train <- setup$features
  fold_fun <- setup$fold_fun
  # Within-cohort scaling of with_fold_processing() needs the cohort of each sample
  # (and fold_features() gives it to fit() and project())
  if ((inherits(fold_fun, "pipeml_fold_processing") || inherits(fold_fun, "pipeml_fold_features")) &&
      !is.null(batch_var) && is.null(fixed_args$cohort)) {
    fixed_args$cohort <- batch_var
  }
  keep_names <- inherits(custom$build, "pipeml_fold_features")
  save_plots <- !is.null(output_dir)
  if (!save_plots) output_dir <- "Results" # not used: nothing is saved

  # ---------------------------------------------------------------------------
  # === CASE 1: CLASSIFICATION TASK ==========================================
  # ---------------------------------------------------------------------------

  if (task_type == "classification") {

    #Set training set for classification
    # fold_features(): the features keep their names (e.g. gene symbols such as HLA-A) for fit() and project(),
    # which give the models syntactic names; other fold functions get syntactic names, as before
    train_data = features_train %>%
      data.frame(check.names = !keep_names) %>%
      dplyr::mutate(Trait = target_var,
                    target = as.factor(ifelse(Trait == positive_class, 'yes', 'no'))) %>%
      dplyr::select(-Trait)

    train_data$target <- factor(train_data$target, levels = c("no", "yes"))  # Order, just in case to ensure positive class is not well defined

    if (!is.null(batch_var)) {
      train_data = train_data %>%
        dplyr::mutate(dataset = batch_var)
    }

    #Cross-validation training
    training = compute_k_fold_CV(train_data, k_folds = k_folds, n_rep = n_rep, metric = metric,
                                 LODO = !is.null(batch_var), ncores = ncores, return = save_plots,
                                 fold_construction_fun = fold_fun, fold_construction_args_fixed = fixed_args,
                                 fold_construction_args_tunable = custom$tunable,
                                 inner_cv = inner_cv,
                                 methods = methods, custom_models = custom_models, tune_grids = tune_grids,
                                 stacking = stacking, output_dir = output_dir, search = search$search,
                                 tune_length = search$tune_length,
                                 covariates = setup$covariates)

    # The positive class, so that compute_prediction() does not need it
    training$ML_Models <- lapply(training$ML_Models, function(m) { m$Positive_class <- positive_class; m })
    training$Model$Positive_class <- positive_class
  }

  # ---------------------------------------------------------------------------
  # === CASE 2: SURVIVAL ANALYSIS TASK =======================================
  # ---------------------------------------------------------------------------
  else if (task_type == "survival"){

    #Prepare training data
    df_features <- data.frame(features_train, check.names = !keep_names)
    if (!is.null(batch_var)) df_features$dataset <- batch_var
    df_outcome <- data.frame(time = time_var, event = as.numeric(event_var))

    #Run survival cross-validation and tuning
    training = compute_k_fold_CV_survival(
      df_features = df_features,
      df_outcome  = df_outcome,
      outcome_col = "time",
      event_col   = "event",
      k_folds = k_folds,
      n_rep = n_rep,
      ncores = ncores,
      LODO = !is.null(batch_var),
      batch_id = if (!is.null(batch_var)) "dataset" else NULL, # cohort column added above
      return = save_plots,
      fold_construction_fun = fold_fun,
      fold_construction_args_fixed = fixed_args,
      fold_construction_args_tunable = custom$tunable,
      output_dir = output_dir,
      inner_cv = inner_cv,
      methods = methods,
      tune_grids = tune_grids,
      stacking = stacking,
      search = search$search,
      tune_length = search$tune_length,
      covariates = setup$covariates
    )
  }

  # Platt scaling of the selected model, learned on its out-of-fold predictions
  if (isTRUE(calibrate)) training$Model$Calibration <- fit_calibration(training$Model)
  # Decision threshold, chosen on the out-of-fold predictions of the selected model
  if (!is.null(threshold) && !identical(threshold, 0.5)) {
    training$Model$Threshold <- fit_threshold(training$Model, threshold)
  }

  # Function building the features of new samples, kept with the selected model for compute_prediction()
  training$Model <- add_test_features(training$Model, setup$test_fun, training$Custom_output)
  training$Baselines <- baselines

  # pipeml_fit object: print(), summary(), predict() and autoplot() methods (see ?pipeml_fit); the list is unchanged
  attr(training, "task_type") <- task_type
  attr(training, "metric") <- metric
  attr(training, "calibrate") <- isTRUE(calibrate) # select_model() calibrates the model it selects
  attr(training, "threshold") <- threshold # and chooses its threshold
  attr(training, "arguments") <- arguments[setdiff(names(arguments), c("features_train", "baselines"))]
  # Variables of the data-frame baselines: not used by the main model, removed from its test data
  attr(training, "baseline_columns") <- unlist(lapply(Filter(is.data.frame, arguments$baselines), colnames))
  class(training) <- c("pipeml_fit", class(training))
  # Pipeline trained again on shuffled labels (after everything else, so the results above do not change)
  if (isTRUE(shuffle_labels)) training$Label_shuffle <- shuffle_training(training, features_train, n_shuffles)

  return(training)

}

#' Store the function building the test features in a model
#'
#' Internal helper of \code{train_models()} and \code{model_of()}.
#'
#' @param model A trained model.
#' @param test_construction_fun Function \code{function(custom_output, test_data)}, or \code{NULL}.
#' @param custom_output Custom output of the fold construction function for this model.
#'
#' @return \code{model}, with \code{$Test_features} if \code{test_construction_fun} is given.
#'
#' @keywords internal
add_test_features <- function(model, test_construction_fun, custom_output) {
  if (is.null(test_construction_fun)) return(model)
  model$Test_features <- list(fun = test_construction_fun, custom_output = custom_output)
  model
}

#' Check the random search argument
#'
#' @param random_search \code{NULL} or a number of random combinations per model.
#'
#' @return A list with \code{search} (\code{"grid"} or \code{"random"}) and \code{tune_length}.
#'
#' @keywords internal
check_search <- function(random_search) {
  if (!is.null(random_search) && !(is.numeric(random_search) && length(random_search) == 1 && random_search >= 1)) {
    stop("`random_search` must be NULL or a number of random hyperparameter combinations per model.\n")
  }
  list(search = if (is.null(random_search)) "grid" else "random",
       tune_length = if (is.null(random_search)) 10 else random_search)
}
