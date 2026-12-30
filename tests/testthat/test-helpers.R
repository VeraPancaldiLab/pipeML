test_that("default survival hyperparameter grids have no duplicated configurations", {
  set.seed(1)
  X <- data.frame(g1 = rnorm(60), g2 = rnorm(60), g3 = rnorm(60))  # small data: values are capped
  for (m in c("proportional_hazards_glmnet", "decision_tree_partykit", "bag_tree_rpart", "rand_forest_aorsf")) {
    grid <- tidyr::expand_grid(!!!pipeML:::get_default_hyperparams(m, train_x = X, v = 2))
    expect_equal(nrow(grid), nrow(dplyr::distinct(grid)), info = m)
  }
})

test_that("default survival grids only tune arguments that reach the engine, and work without train_x", {
  # parsnip does not pass cost_complexity to partykit
  expect_setequal(names(pipeML:::get_default_hyperparams("decision_tree_partykit")), c("tree_depth", "min_n"))
  # without train_x the forests have no mtry (engine default) instead of an error
  expect_setequal(names(pipeML:::get_default_hyperparams("rand_forest_aorsf")), c("trees", "min_n"))
  X <- data.frame(g1 = rnorm(60), g2 = rnorm(60), g3 = rnorm(60))
  expect_true(all(pipeML:::get_default_hyperparams("rand_forest_aorsf", train_x = X, v = 2)$mtry <= 3))
})

test_that("data_example_survival codes the event as 0/1", {
  expect_true(all(pipeML::data_example_survival$status %in% c(0, 1)))
  expect_true(all(c("time", "status") %in% colnames(pipeML::data_example_survival)))
})

test_that("ensure_caret() attaches caret", {
  pipeML:::ensure_caret()
  expect_true("package:caret" %in% search())
})

test_that("check_numeric_features() stops with a clear message on non-numeric features", {
  set.seed(1)
  d <- data.frame(a = rnorm(40), b = rnorm(40))
  expect_null(check_numeric_features(d))
  expect_error(check_numeric_features(cbind(d, grp = rep(c("x", "z"), each = 20))),
               "All features must be numeric. Non-numeric features: grp")
})

test_that("get_tune_grid() uses log-spaced lambda and estimates the svmRadial sigma from the features", {
  lambda <- pipeML:::get_tune_grid("lasso", NULL)$lambda
  expect_length(lambda, 20)
  expect_equal(range(lambda), c(0.001, 1))
  expect_equal(sum(lambda < 0.05), 11) # log-spaced (2 with the former evenly spaced grid): values spread over the small lambdas too

  set.seed(1)
  few  <- data.frame(matrix(rnorm(60 * 3), 60), target = "no")
  many <- data.frame(matrix(rnorm(60 * 300), 60), target = "no")
  g_few <- pipeML:::get_tune_grid("svmRadial", few)
  expect_equal(nrow(g_few), 9)
  expect_identical(pipeML:::get_tune_grid("svmRadial", few), g_few) # deterministic: same grid in every fold
  # the estimated sigma shrinks as features are added
  expect_lt(max(pipeML:::get_tune_grid("svmRadial", many)$sigma), min(g_few$sigma))
})

test_that("per-sample vectors must match the rows of the features", {
  X <- data.frame(a = 1:4, b = 4:1, row.names = c("s1", "s2", "s3", "s4"))
  y <- c(s1 = "R", s2 = "NR", s3 = "R", s4 = "NR")
  expect_null(pipeML:::check_sample_vectors(X, target_var = y, batch_var = NULL))
  expect_null(pipeML:::check_sample_vectors(X, target_var = unname(y))) # unnamed: taken by position
  expect_error(pipeML:::check_sample_vectors(X, target_var = y[1:3]), "one value per row")
  expect_error(pipeML:::check_sample_vectors(X, target_var = rev(y)), "not in the order")
  expect_error(pipeML:::check_sample_vectors(X, target_var = setNames(y, paste0("x", 1:4))), "are not the samples")
  expect_null(pipeML:::check_sample_vectors(data.frame(a = 1:4), target_var = y)) # automatic row names: not compared
  expect_error(train_models(X, target_var = rev(y), positive_class = "R"), "not in the order")
})

test_that("caret_train(): the fitted model does not keep the objects of the calling function", {
  d <- data.frame(x1 = rnorm(60), x2 = rnorm(60), target = factor(rep(c("no", "yes"), 30)))
  fit_with_big_object <- function() {
    big <- numeric(2e6) # 16 MB
    caret_train(target ~ ., data = d, method = "rpart", trControl = caret::trainControl(method = "none"),
                tuneGrid = data.frame(cp = 0.01), covariates = character(0))
  }
  expect_lt(length(serialize(fit_with_big_object(), NULL)), 5e6)
})
