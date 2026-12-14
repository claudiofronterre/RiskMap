# A minimal Gaussian fit, whose test sets are predicted by a mock. Its
# parameters are independent observations of variance 1, for the reference of
# its calibration.
make_assess_prediction_fit <- function(data, covariate) {
  fit <- list(
    formula = stats::as.formula(paste("y ~", covariate)),
    data = data,
    input_crs = sf::st_crs(data),
    family = "gaussian",
    estimate = list(beta = c(0, 0), sigma2 = 0, phi = 0),
    D = cbind(1, seq_len(nrow(data))),
    re = list(),
    cov_offset = NULL,
    nugget = "none",
    fixed_pars = list(sigma2_me = 0),
    sst = FALSE,
    units_m = rep(1, nrow(data)),
    y = data$y,
    ID_coords = seq_len(nrow(data)),
    coords = sf::st_coordinates(data),
    distance_units = "m",
    kappa = 0.5,
    call = list(denominator = quote(units_m)),
    model_id = covariate
  )
  class(fit) <- "RiskMap"
  fit
}

# Data at a few points of a line, with any other columns.
line_data <- function(...) {
  columns <- data.frame(...)
  points <- lapply(seq_len(nrow(columns)), function(i) st_point(c(1000 * i, 0)))
  st_sf(columns, geometry = st_sfc(points, crs = 32637))
}

# Draws of the linear predictor for any test set, those of `draws` at the rows
# with these values of `x1`.
mock_draws <- function(draws) {
  function(fit, newdata, control_mcmc, seed) draws[newdata$x1, , drop = FALSE]
}

mock_constant <- function(value) {
  function(fit, newdata, control_mcmc, seed) {
    matrix(value, nrow(newdata), 4000)
  }
}

assess <- function(...) assess_prediction(..., messages = FALSE)

test_that("assess_prediction() checks its arguments", {
  fit <- gaussian_intercept_model
  expect_input_error(assess_prediction(), "models")
  expect_input_error(assess(fit), "test_sets")
  expect_input_error(assess("fit", list(1:2)), "models", "a list of fits")
  expect_input_error(assess(list(), list(1:2)), "models")
  expect_input_error(assess(list(fit, 1), list(1:2)), "models")
  expect_input_error(assess(list(a = fit, a = fit), list(1:2)), "models",
                     "\"a\" is repeated")
  expect_input_error(assess(fit, "cluster"), "test_sets")
  expect_input_error(assess(fit, list(1:2), refit = "no"), "refit")
  expect_input_error(assess(fit, list(1:2), control_mcmc = "no"),
                     "control_mcmc")
  expect_input_error(assess(fit, list(1:2), seed = 1.5), "seed")
  expect_input_error(assess_prediction(fit, list(1:2), messages = "no"),
                     "messages")
})

test_that("the former arguments of assess_prediction() say what replaces them", {
  fit <- gaussian_intercept_model
  former <- list(
    method = list("cluster", "create_test_sets()"),
    fold = list(3, "create_test_sets()"),
    min_dist = list(3, "create_test_sets()"),
    size = list(3, "create_test_sets()"),
    iter = list(3, "create_test_sets()"),
    plot_fold = list(TRUE, "plot_test_sets()"),
    user_split = list(list(1:2), "in `test_sets`"),
    metrics = list("CRPS", "All metrics are always computed"),
    keep_par_fixed = list(FALSE, "`refit`"),
    which_metric = list("CRPS", "All metrics are always computed"),
    n_size = list(3, "create_test_sets()"),
    control_sim = list(1, "`control_mcmc`")
  )
  for (name in names(former)) {
    call <- c(list(fit), stats::setNames(former[[name]][1], name))
    expect_input_error(do.call(assess_prediction, call), name,
                       former[[name]][[2]])
  }
  # The former name of `models`, without any of the present arguments.
  expect_input_error(assess_prediction(object = list(fit), method = "cluster"),
                     "object", "It is now `models`")
  # Arguments with the same advice give it once.
  message <- tryCatch(assess(fit, method = "cluster", fold = 3),
                      error = conditionMessage)
  expect_length(gregexpr("Make the test sets", message)[[1]], 1L)
  # Also when test_sets is given, and a misspelt argument too.
  expect_input_error(assess(fit, list(1:2), keep_par_fixed = TRUE),
                     "keep_par_fixed", "`refit`")
  expect_input_error(assess(fit, list(1:2), refits = TRUE), "refits")
})

test_that("a fit or an unnamed list of fits has names in the results", {
  local_mocked_bindings(predict_test_set = mock_constant(0))
  fit <- gaussian_intercept_model
  expect_identical(unique(assess(fit, list(1:2))$scores$model), "Model 1")
  expect_identical(unique(assess(list(fit, fit), list(1:2))$scores$model),
                   c("Model 1", "Model 2"))
  expect_identical(unique(assess(list(a = fit, fit), list(1:2))$scores$model),
                   c("a", "Model 2"))
})

test_that("models of different observations can't be compared", {
  fit <- function(data, ...) glgpm(y ~ gp(), data = data, family = "gaussian",
                                   messages = FALSE, ...)
  first <- gaussian_intercept_model
  refused <- function(other, ...) {
    expect_input_error(assess(list(a = first, b = other), list(1:2)), "models",
                       ...)
  }
  refused(fit(gaussian_intercept_data[1:9, ]), sprintf("is fitted to 9 of them, and \"a\" to %d", fixture_n))
  refused(fit(gaussian_intercept_data[fixture_n:1, ]), "same rows in the same order")
  moved <- gaussian_intercept_data
  st_geometry(moved)[1] <- st_geometry(moved)[1] + c(1, 0)
  refused(fit(st_set_crs(moved, st_crs(gaussian_intercept_data))),
          "same rows in the same order")
  # Defect 17, a response on another scale.
  other <- gaussian_intercept_data
  other$y <- exp(other$y)
  refused(fit(other), "The responses of \"b\" and \"a\" differ")
  # Rounding in the last digits isn't a difference.
  rounded <- gaussian_intercept_data
  rounded$y <- (rounded$y / 3) * 3
  local_mocked_bindings(predict_test_set = mock_constant(0))
  expect_s3_class(assess(list(first, fit(rounded)), list(1:2)),
                  "RiskMap_cross_validation")
})

test_that("models of different denominators can't be compared", {
  data <- line_data(y = c(1, 2, 3), n = c(5, 5, 5))
  binomial <- function(units_m) {
    fit <- make_assess_prediction_fit(data, "1")
    fit$family <- "binomial"
    fit$units_m <- units_m
    fit$link_function <- list(inv = plogis, name = "logit")
    fit
  }
  expect_input_error(
    assess(list(a = binomial(c(5, 5, 5)), b = binomial(c(5, 5, 6))), list(1:2)),
    "models", "same denominators"
  )
  # A model without denominators has ones.
  poisson <- binomial(c(1, 1, 1))
  poisson$family <- "poisson"
  poisson$link_function <- list(inv = exp, name = "log")
  without <- poisson
  without$units_m <- NULL
  local_mocked_bindings(predict_test_set = mock_constant(0),
                        calibration_reference = independent_reference)
  out <- assess(list(a = poisson, b = without), list(1:2))
  expect_identical(out$scores$CRPS[1:2], out$scores$CRPS[3:4])
})

test_that("each model predicts from its own data", {
  seen <- list()
  local_mocked_bindings(
    predict_test_set = function(fit, newdata, ...) {
      seen[[fit$model_id]] <<- names(newdata)
      matrix(1, nrow(newdata), 2)
    }
  )
  out <- assess(
    list(model_x1 = make_assess_prediction_fit(
           line_data(y = 1:3, x1 = c(10, 20, 30)), "x1"),
         model_x2 = make_assess_prediction_fit(
           line_data(y = 1:3, x2 = c(100, 200, 300)), "x2")),
    list(2:3)
  )
  expect_setequal(seen$x1, c("y", "x1", "geometry"))
  expect_setequal(seen$x2, c("y", "x2", "geometry"))
})

test_that("the result has a row for each model and test observation", {
  local_mocked_bindings(predict_test_set = mock_constant(0))
  sets <- list(c(3, 1), list(train = 5:10, test = c(2, 3)))
  out <- assess(list(a = gaussian_no_cov_model, b = gaussian_model), sets)
  expect_s3_class(out, "RiskMap_cross_validation")
  expect_named(out, c("scores", "predictions", "calibration", "test_sets",
                      "refit", "pool", "family", "failures"),
               ignore.order = TRUE)
  expect_false(out$pool)
  expect_named(out$scores, c("model", "test_set", "row", "CRPS", "SCRPS",
                             "pit_lower", "pit_upper"))
  expect_identical(out$scores$model, rep(c("a", "b"), each = 4))
  expect_identical(out$scores$test_set, rep(c(1L, 1L, 2L, 2L), 2))
  expect_identical(out$scores$row, rep(c(3L, 1L, 2L, 3L), 2))
  expect_identical(row.names(out$scores), as.character(1:8))
  expect_s3_class(out$test_sets, "RiskMap_test_sets")
  expect_identical(out$test_sets$sets[[2]]$train, 5:10)
  expect_false(out$refit)
  expect_identical(out$family, c(a = "gaussian", b = "gaussian"))
  expect_named(out$failures, c("model", "test_set", "message"))
  expect_identical(nrow(out$failures), 0L)
  expect_named(out$calibration, c("area", "curves", "simulated",
                                  "simulated_pit"))
  expect_identical(out$calibration$area$model, c("a", "b"))
  expect_identical(unique(out$calibration$curves$model), c("a", "b"))
  expect_identical(nrow(out$calibration$curves), 202L)
  expect_named(out$calibration$simulated, c("a", "b"))
})


test_that("the scores of Gaussian models are those of their normal predictions", {
  # Every predictive distribution has mean 0 and standard deviation 1.
  data <- line_data(y = c(0, 0.5, -1, 2), x1 = 1:4)
  local_mocked_bindings(
    predict_test_set = mock_draws(matrix(c(-1, 0, 1), 4, 3, byrow = TRUE))
  )
  out <- assess(make_assess_prediction_fit(data, "x1"), list(1, 2:4), seed = 3)
  y <- data$y
  crps <- 2 * dnorm(y) + y * (2 * pnorm(y) - 1) - 1 / sqrt(pi)
  expect_equal(out$scores$CRPS, crps)
  # The negative of Bolin and Wallin's scaled CRPS, a loss (#230).
  expect_equal(out$scores$SCRPS,
               0.5 * (1 + crps * sqrt(pi) + log(2 / sqrt(pi))))
  expect_equal(out$scores$pit_lower, pnorm(y))
  expect_identical(out$scores$pit_upper, out$scores$pit_lower)
  u <- seq(0, 1, length.out = 1001)
  expect_equal(out$calibration$area$PIT_area,
               pit_area(t(stats::ecdf(pnorm(y))(u)), u))
})

test_that("a Gaussian prediction without spread has the absolute error", {
  data <- line_data(y = c(0, 0.5, -1, 0), x1 = 1:4)
  local_mocked_bindings(predict_test_set = mock_constant(0.25))
  out <- assess(make_assess_prediction_fit(data, "x1"), list(1:3), seed = 1)
  expect_equal(out$scores$CRPS, abs(data$y[1:3] - 0.25))
  expect_identical(out$scores$SCRPS, rep(NA_real_, 3))
  expect_identical(out$scores$pit_upper, c(0, 1, 0))
})

test_that("a Gaussian prediction that isn't finite is a failure", {
  data <- line_data(y = c(0, 0.5, -1, 0), x1 = 1:4)
  fit <- make_assess_prediction_fit(data, "x1")
  draws <- matrix(rnorm(40), 4)
  draws[2, 3] <- Inf
  local_mocked_bindings(predict_test_set = mock_draws(draws))
  expect_warning(out <- assess(fit, list(1, 2:3)), "1 of 2 test-set")
  expect_identical(out$failures$test_set, 2L)
  expect_match(out$failures$message, "at 1 test observation isn't finite")
  expect_identical(is.na(out$scores$CRPS), c(FALSE, TRUE, TRUE))
  # One draw has no standard deviation.
  local_mocked_bindings(predict_test_set = mock_draws(matrix(0, 4, 1)))
  expect_warning(out <- assess(fit, list(1, 2:3)), "2 of 2 test-set")
  expect_match(out$failures$message[2], "at 2 test observations isn't finite")
})

test_that("a sharper calibrated prediction has the lower scores (#230)", {
  fit <- make_assess_prediction_fit(line_data(y = c(0, 0), x1 = 1:2), "x1")
  scores_with <- function(spread) {
    local_mocked_bindings(
      predict_test_set = mock_draws(matrix(spread * c(-1, 0, 1), 2, 3,
                                           byrow = TRUE))
    )
    assess(fit, list(2))$scores
  }
  expect_lt(scores_with(0.5)$CRPS, scores_with(2)$CRPS)
  expect_lt(scores_with(0.5)$SCRPS, scores_with(2)$SCRPS)
})

# A minimal binomial fit with a probit link.
make_probit_fit <- function() {
  fit <- make_assess_prediction_fit(
    line_data(y = c(3, 9, 6), n = c(10, 10, 10)), "1"
  )
  fit$family <- "binomial"
  fit$units_m <- fit$data$n
  fit$estimate <- list(beta = 0, sigma2 = 0, phi = 0)
  fit$link_function <- list(inv = function(x) pnorm(x), name = "custom")
  fit
}

test_that("counts are scored with the inverse link of the model", {
  local_mocked_bindings(predict_test_set = mock_constant(1),
                        calibration_reference = independent_reference)
  out <- assess(list(probit = make_probit_fit()), list(2:3), seed = 1)
  exact_crps <- function(y, p) {
    F_k <- pbinom(0:10, 10, p)
    sum((F_k - as.numeric(0:10 >= y))^2)
  }
  expect_equal(out$scores$CRPS,
               vapply(c(9, 6), exact_crps, numeric(1), p = pnorm(1)))
  expect_equal(out$scores$pit_lower, pbinom(c(8, 5), 10, pnorm(1)))
  expect_equal(out$scores$pit_upper, pbinom(c(9, 6), 10, pnorm(1)))
})

test_that("a failed refit leaves the scores of its test set missing", {
  captured <- new.env()
  fit <- make_probit_fit()
  local_mocked_bindings(
    glgpm = function(..., data, invlink = NULL) {
      captured$invlink <- invlink
      if (nrow(data) == 1L) stop("refit failed")
      fit
    },
    predict_test_set = mock_constant(1),
    calibration_reference = independent_reference
  )
  expect_warning(
    out <- assess(list(probit = fit), list(2:3, 1), refit = TRUE),
    "1 of 2 test-set assessments failed, and their scores are missing"
  )
  expect_equal(captured$invlink$inv(1), pnorm(1))
  expect_identical(out$failures$model, "probit")
  expect_identical(out$failures$message, "refit failed")
  expect_identical(out$failures$test_set, 1L)
  expect_identical(out$scores$row, c(2L, 3L, 1L))
  expect_identical(is.na(out$scores$CRPS), c(TRUE, TRUE, FALSE))
  expect_true(is.finite(out$calibration$area$PIT_area))
  expect_true(out$refit)
  # Nothing was scored.
  expect_warning(out <- assess(list(probit = fit), list(2:3), refit = TRUE),
                 "1 of 1")
  expect_true(is.na(out$calibration$area$PIT_area))
  expect_true(is.na(out$calibration$area$PIT_area_expected))
  expect_null(out$calibration$curves)
  expect_true(is.na(summary(out)["probit", "CRPS"]))
  expect_input_error(plot(out), "x", "no scores")
  expect_input_error(plot(out, type = "score"), "x", "no CRPS")
})


test_that("only the observations that every model can use are scored", {
  data <- line_data(y = c(1, 2, 3), x1 = c(1, 2, NA), unused = c(1, NA, NA))
  local_mocked_bindings(predict_test_set = mock_constant(0))
  expect_warning(
    out <- assess(list(a = make_assess_prediction_fit(data, "x1"),
                       b = make_assess_prediction_fit(data, "1")), list(2:3)),
    "1 observation with missing values"
  )
  expect_identical(out$scores$row, c(2L, 2L))
  expect_input_error(assess(make_assess_prediction_fit(data, "x1"), list(3)),
                     "test_sets", "no test observation without missing values")
  # A test set can be left without observations.
  expect_warning(
    out <- assess(make_assess_prediction_fit(data, "x1"), list(1:2, 3)),
    "1 observation with missing values"
  )
  expect_identical(out$scores$test_set, c(1L, 1L))
  expect_identical(nrow(out$failures), 0L)
})

test_that("the test sets have the seeds they had, shared by the models", {
  seeds <- integer(0)
  local_mocked_bindings(
    predict_test_set = function(fit, newdata, control_mcmc, seed) {
      seeds <<- c(seeds, seed)
      matrix(0, nrow(newdata), 2)
    }
  )
  fit <- gaussian_intercept_model
  set.seed(1)
  state <- .Random.seed
  assess(list(fit, fit), list(1, 2, 3), seed = 9)
  expect_identical(.Random.seed, state)
  set.seed(9)
  expect_identical(seeds, rep(sample.int(.Machine$integer.max, 3), 2))
})

test_that("the seed reproduces an assessment and keeps the session's numbers", {
  skip_on_cran()
  set.seed(1)
  state <- .Random.seed
  run <- function(...) {
    assess(list(a = gaussian_model, b = gaussian_no_cov_model), list(1:4, c(2, 7)),
           ...)
  }
  first <- run(seed = 7)
  expect_identical(.Random.seed, state)
  expect_identical(run(seed = 7), first)
  expect_false(identical(run(seed = 8)$scores, first$scores))
  # Without a seed the numbers are the session's.
  set.seed(3)
  one <- run()
  expect_false(identical(.Random.seed, state))
  set.seed(3)
  expect_identical(run(), one)
})

test_that("a model has the same scores in any position", {
  skip_on_cran()
  fit <- gaussian_offset_model
  pair <- assess(list(a = fit, b = fit), list(1:3, 4:6), seed = 5)
  columns <- c("CRPS", "SCRPS", "pit_lower", "pit_upper")
  of <- function(model) {
    x <- pair$scores[pair$scores$model == model, columns]
    row.names(x) <- NULL
    x
  }
  expect_identical(of("a"), of("b"))
  expect_identical(pair$calibration$simulated$a, pair$calibration$simulated$b)
  alone <- assess(list(b = fit), list(1:3, 4:6), seed = 5)
  expect_identical(alone$scores[columns], of("b"))
  expect_identical(alone$calibration$area$PIT_area_expected,
                   pair$calibration$area$PIT_area_expected[2])
})

test_that("assess_prediction() says how the parameters are set", {
  local_mocked_bindings(predict_test_set = mock_constant(0))
  fits <- list(m0 = gaussian_no_cov_model, m1 = gaussian_model)
  said <- function(models) {
    paste(capture_messages(assess_prediction(models, list(1:2))), collapse = " ")
  }
  expect_match(said(fits), "fixed at the estimates from all the data")
  expect_match(said(fits), "different numbers of parameters")
  expect_no_match(said(list(a = fits$m0, b = fits$m0)), "different numbers")
  expect_no_message(assess(fits, list(1:2)))
  local_mocked_bindings(glgpm = function(...) gaussian_no_cov_model)
  expect_message(assess_prediction(fits, list(1:2, 3), refit = TRUE),
                 "re-estimated in each training set \\(4 model fits\\)")
})

test_that("a location with training and test observations is warned about", {
  data <- gaussian_data[c(1:10, 1:10), ]
  data$y <- data$y + rep(c(-0.3, 0.3, 0.1, -0.2), 5)
  fit <- glgpm(y ~ gp(), data = data, family = "gaussian", messages = FALSE)
  with_nugget <- glgpm(y ~ gp(nugget = TRUE), data = data, family = "gaussian",
                       fixed_pars = list(tau2 = 0.1), messages = FALSE)
  local_mocked_bindings(predict_test_set = mock_constant(0))
  expect_warning(assess(list(fit, with_nugget), list(c(2, 12), 11, c(4, 14))),
                 "In test set 2, some locations also have training")
  expect_no_warning(assess(fit, list(c(2, 12), 11)))
  expect_no_warning(assess(with_nugget, list(c(2, 12), c(1, 11))))
})

# The joint predictive mean and covariance of rows of a Gaussian fit, from the
# rest of its data.
exact_prediction <- function(fit, test, train = NULL) {
  p <- coef(fit)
  n <- length(fit$y)
  train <- train %||% setdiff(seq_len(n), test)
  spatial <- p$sigma2 * matern_correlation(
    dist(fit$coords[fit$ID_coords, ]), phi = p$phi, kappa = fit$kappa,
    return_sym_matrix = TRUE
  )
  same_site <- outer(fit$ID_coords, fit$ID_coords, "==")
  latent <- spatial + fitted_nugget_variance(fit) * same_site
  for (term in names(fit$re)) {
    latent <- latent + p$sigma2_re[[term]] *
      outer(fit$data[[term]], fit$data[[term]], "==")
  }
  observed <- latent + diag(p$sigma2_me %||% 0, n)
  mean <- as.numeric(fit$D %*% p$beta) + (fit$cov_offset %||% 0)
  weights <- observed[test, train] %*% solve(observed[train, train])
  list(mean = mean[test] +
         as.numeric(weights %*% (fit$y[train] - mean[train])),
       latent = latent[test, test] - weights %*% latent[train, test],
       outcome = observed[test, test] - weights %*% observed[train, test])
}

normal_crps <- function(y, mean, sd) {
  z <- (y - mean) / sd
  sd * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi))
}

# Twelve sites with three records each, in four groups of three sites, with a
# nugget, a random effect and a measurement error, at known parameters.
grouped_fit <- function() {
  set.seed(50)
  site <- rep(1:12, each = 3)
  coordinates <- cbind(runif(12, 0, 5e4), runif(12, 0, 5e4))[site, ]
  data <- st_as_sf(data.frame(
    x = coordinates[, 1], z = coordinates[, 2], covariate = rnorm(36),
    group = factor(rep(letters[1:4], each = 9)), y = rnorm(36, sd = 1.7)
  ), coords = c("x", "z"), crs = 32637)
  glgpm(y ~ covariate + gp(nugget = TRUE) + re(group), data = data,
        family = "gaussian", messages = FALSE,
        fixed_pars = list(beta = c(0.2, 0.5), sigma2 = 1, phi = 12, tau2 = 0.3,
                          sigma2_me = 0.25, sigma2_re = c(group = 0.8)))
}

test_that("test sets are predicted jointly, with the nugget and random effects", {
  skip_on_cran()
  fit <- grouped_fit()
  control <- set_control_mcmc(n_draws = 20000, burnin = 0, thin = 1)
  # The sites of a group, and one site of a group that the training data have.
  test <- 1:12
  exact <- exact_prediction(fit, test)
  link <- predict_test_set(condition_on_rows(fit, setdiff(1:36, test)),
                           fit$data[test, ], control, seed = 1)
  expect_identical(dim(link), c(12L, 20000L))
  expect_equal(rowMeans(link), exact$mean, tolerance = 0.03)
  expect_equal(stats::cov(t(link)), exact$latent, tolerance = 0.03,
               ignore_attr = TRUE)
})

test_that("the scores of Gaussian models with re() are those of their closed form", {
  skip_on_cran()
  fit <- grouped_fit()
  control <- set_control_mcmc(n_draws = 5000, burnin = 0, thin = 1)
  # A site of each group, whose other sites are in training, and whole groups,
  # whose levels are new.
  by_site <- lapply(0:2, function(k) which((rep(1:12, each = 3) - 1) %% 3 == k))
  by_group <- lapply(0:3, function(k) 9 * k + 1:9)
  for (sets in list(by_site, by_group)) {
    out <- assess(fit, sets, control_mcmc = control, seed = 2)
    expect_identical(nrow(out$failures), 0L)
    exact <- lapply(sets, function(test) {
      prediction <- exact_prediction(fit, test)
      sd <- sqrt(diag(prediction$outcome))
      data.frame(crps = normal_crps(fit$y[test], prediction$mean, sd),
                 pit = pnorm(fit$y[test], prediction$mean, sd))
    })
    exact <- do.call(rbind, exact)
    expect_equal(out$scores$CRPS, exact$crps, tolerance = 0.03)
    expect_equal(out$scores$pit_lower, exact$pit, tolerance = 0.03)
  }
})

test_that("the scores of counts with re() are those of their closed form", {
  skip_on_cran()
  # Almost no spatial variance, so that the effect of a group given its counts
  # has a density in one dimension.
  set.seed(51)
  data <- st_as_sf(data.frame(x = runif(12, 0, 5e4), z = runif(12, 0, 5e4),
                              group = rep(letters[1:3], each = 4),
                              y = c(9, 12, 7, 10, 0, 1, 0, 2, 3, 3, 5, 2),
                              n = rep(c(2, 1), 6)),
                   coords = c("x", "z"), crs = 32637)
  fit <- glgpm(
    y ~ gp() + re(group), data = data, family = "poisson", denominator = n,
    messages = FALSE, return_samples = FALSE, seed = 1,
    fixed_pars = list(beta = 0.8, sigma2 = 1e-6, phi = 1,
                      sigma2_re = c(group = 0.7))
  )
  out <- assess(fit, list(c(1, 2, 5, 6), 9:12), seed = 3,
                control_mcmc = set_control_mcmc(n_draws = 4000, burnin = 2000,
                                                thin = 10))
  expect_identical(nrow(out$failures), 0L)
  distribution <- function(row, train) {
    same <- train[data$group[train] == data$group[row]]
    density <- function(effect) vapply(effect, function(e) {
      prod(dpois(data$y[same], data$n[same] * exp(0.8 + e))) *
        dnorm(e, sd = sqrt(0.7))
    }, numeric(1))
    grid <- seq(-5, 5, length.out = 2001)
    weight <- density(grid) / sum(density(grid))
    vapply(0:200, function(k) {
      sum(weight * ppois(k, data$n[row] * exp(0.8 + grid)))
    }, numeric(1))
  }
  exact <- vapply(seq_len(nrow(out$scores)), function(i) {
    row <- out$scores$row[i]
    values <- distribution(row, out$test_sets$sets[[out$scores$test_set[i]]]$train)
    c(sum((values - (0:200 >= data$y[row]))^2), values[data$y[row] + 1])
  }, numeric(2))
  expect_equal(out$scores$CRPS, exact[1, ], tolerance = 0.04)
  expect_equal(out$scores$pit_upper, exact[2, ], tolerance = 0.04)
})

test_that("the reference of independent observations has their expected area", {
  # The working model of the mock is independent observations, so the areas
  # are about those of uniforms, 0.31 / sqrt(n).
  set.seed(52)
  n <- 60
  fit <- make_assess_prediction_fit(
    line_data(y = rnorm(n), x1 = seq_len(n)), "x1"
  )
  local_mocked_bindings(
    predict_test_set = mock_draws(matrix(rnorm(n * 100), n))
  )
  out <- assess(fit, list(1:30, 31:60), seed = 1)$calibration
  expect_equal(out$area$PIT_area_expected, 0.31 / sqrt(n), tolerance = 0.15)
  expect_gt(out$area$PIT_area_limit, out$area$PIT_area_expected)
  expect_identical(dim(out$simulated[[1]]), c(999L, 101L))
})

test_that("the reference re-estimates the parameters as the assessment does", {
  arguments <- list()
  local_mocked_bindings(
    calibration_reference = function(...) {
      arguments[[length(arguments) + 1L]] <<- list(...)
      independent_reference(...)
    },
    glgpm = function(...) gaussian_intercept_model,
    predict_test_set = mock_constant(0),
    reference_candidates = function(n_observations) n_observations
  )
  fit <- gaussian_intercept_model
  assess(fit, list(1:2, 3))
  assess(fit, list(1:2, 3), refit = TRUE)
  expect_identical(vapply(arguments, `[[`, TRUE, "refit"), c(FALSE, TRUE))
  # The number of observations decides the number of candidates.
  expect_identical(arguments[[1]]$n_candidates, length(fit$y))
})

test_that("the reference shows a step while it runs", {
  local_mocked_bindings(predict_test_set = mock_constant(0))
  withr::local_options(RiskMap.progress = TRUE, cli.dynamic = FALSE)
  run <- function(messages) {
    capture_messages(assess_prediction(list(a = gaussian_intercept_model),
                                       list(1:2), messages = messages))
  }
  lines <- grep("Simulating the calibration", run(TRUE), value = TRUE)
  expect_length(lines, 2L)
  expect_match(lines[1L], "of a correct model for \"a\"")
  expect_match(lines[2L], "\\[")
  expect_no_message(run(FALSE))
})

test_that("assess_prediction() refits the models of every family", {
  skip_on_cran()
  for (fit in list(gaussian_model, binomial_model, poisson_model)) {
    out <- assess(
      list(model = fit), list(1), refit = TRUE, control_mcmc = control_mcmc,
      seed = fixture_seed
    )
    expect_identical(nrow(out$failures), 0L)
    expect_true(is.finite(out$scores$CRPS))
    expect_true(out$refit)
  }
})

test_that("refits keep a custom CRS", {
  custom_data <- st_transform(
    gaussian_data,
    st_crs("+proj=utm +zone=37 +datum=WGS84 +units=m +no_defs")
  )
  fit <- glgpm(y ~ cov + gp(), data = custom_data, family = "gaussian",
               messages = FALSE)
  expect_true(is.na(st_crs(fit$data)$epsg))
  out <- assess(fit, list(1:2), refit = TRUE, control_mcmc = control_mcmc,
                seed = fixture_seed)
  expect_identical(nrow(out$failures), 0L)
})

# Pooled outcomes of groups, assess_prediction(pool = TRUE).

# The probabilities of a pooled count given joint draws of the means, the
# convolution of the counts of each draw, averaged over the draws.
brute_force_pooled <- function(units_m, means, density, limit) {
  out <- numeric(limit + 1)
  for (draw in seq_len(ncol(means))) {
    pooled <- 1
    for (i in seq_along(units_m)) {
      counts <- density(0:limit, units_m[i], means[i, draw])
      pooled <- stats::convolve(pooled, rev(counts), type = "open")
    }
    out <- out + pmax(pooled[seq_len(limit + 1)], 0)
  }
  out / ncol(means)
}

test_that("pooled counts have the exact distribution of their sum", {
  set.seed(60)
  units_m <- c(10, 25, 3, 40)
  check <- function(family, means, parameters, density, limit,
                    tolerance = 1e-9) {
    traits <- family_traits(family)
    y <- 12
    distribution <- pooled_count_distribution(y, units_m, means, parameters,
                                               traits)
    expected <- cumsum(brute_force_pooled(units_m, means, density, limit))
    # At the counts of the distribution, which are every count but for a
    # Poisson count above 100, whose distribution is that of one count.
    counts <- distribution$counts[distribution$counts %in% 0:limit]
    expect_equal(count_distribution_at(distribution, counts),
                 expected[counts + 1], tolerance = 1e-9)
    expect_true(all(c(y - 1, y) %in% distribution$counts))
    if (family != "poisson") {
      expect_identical(utils::tail(distribution$values, 1), 1)
    }
    expect_equal(count_crps(y, distribution),
                 sum((expected - (0:limit >= y))^2), tolerance = tolerance)
  }
  probabilities <- matrix(runif(4 * 30, 0.01, 0.6), 4)
  check("binomial", probabilities, list(),
        function(k, n, p) dbinom(k, n, p), sum(units_m))
  rates <- matrix(exp(rnorm(4 * 30, -1)), 4)
  check("poisson", rates, list(),
        function(k, n, mu) dpois(k, n * mu), 400, tolerance = 1e-4)
  check("negative_binomial", rates, list(theta = 1.5),
        function(k, n, mu) dnbinom(k, size = 1.5, mu = n * mu), 800)
  # A binomial draw at p = 1/2, whose generating function is zero on the
  # circle, and draws at 0 and 1.
  edges <- matrix(c(0.5, 0, 1, 0.5), 4, 3)
  check("binomial", edges, list(), function(k, n, p) dbinom(k, n, p),
        sum(units_m))
})

test_that("a pooled binomial count ends at its number of trials", {
  set.seed(21)
  traits <- family_traits("binomial")
  for (k in 1:50) {
    units_m <- sample(1:50, sample(1:4, 1))
    means <- matrix(runif(length(units_m) * 50, 0.05, 0.95), length(units_m))
    distribution <- pooled_count_distribution(0, units_m, means, list(), traits)
    expect_lte(max(distribution$counts), sum(units_m))
    expect_identical(count_distribution_at(distribution, sum(units_m)), 1)
  }
})

test_that("pooled binomial counts need whole denominators", {
  expect_error(
    pooled_count_distribution(3, c(5.5, 4), matrix(0.3, 2, 3), list(),
                              family_traits("binomial")),
    "whole numbers"
  )
})

test_that("the window of a pooled count can't be too wide", {
  local_mocked_bindings(pooled_count_width_limit = function() 10)
  expect_error(
    pooled_count_distribution(3, c(50, 50), matrix(0.5, 2, 3), list(),
                              family_traits("binomial")),
    "too many counts"
  )
})

# Six observations in three groups, a, b and c, along a line.
pooled_data <- function(...) {
  line_data(y = c(0.3, -0.5, 1, 2, 0.2, -1), x1 = 1:6,
            area = c("a", "a", "b", "b", "b", "c"), ...)
}

test_that("pool = TRUE scores the means of Gaussian groups", {
  data <- pooled_data()
  fit <- make_assess_prediction_fit(data, "x1")
  set.seed(61)
  draws <- matrix(rnorm(6 * 50), 6)
  local_mocked_bindings(predict_test_set = mock_draws(draws))
  sets <- create_test_sets(fit, groups = data$area)
  out <- assess(fit, sets, pool = TRUE, seed = 1)
  expect_true(out$pool)
  expect_named(out$scores, c("model", "test_set", "group", "CRPS", "SCRPS",
                             "pit_lower", "pit_upper"))
  expect_identical(out$scores$group, c("a", "b", "c"))
  expect_identical(out$scores$test_set, 1:3)
  members <- list(1:2, 3:5, 6)
  pooled <- t(vapply(members, function(rows) {
    colMeans(draws[rows, , drop = FALSE])
  }, numeric(50)))
  observed <- vapply(members, function(rows) mean(data$y[rows]), numeric(1))
  mean <- rowMeans(pooled)
  sd <- apply(pooled, 1, stats::sd)
  expect_equal(out$scores$CRPS, normal_crps(observed, mean, sd))
  expect_equal(out$scores$pit_lower, pnorm(observed, mean, sd))
  expect_identical(out$scores$pit_upper, out$scores$pit_lower)
  # The predictions of the means, with the number of observations pooled.
  expect_named(out$predictions, c("model", "test_set", "group", "n",
                                  "observed", "mean", "lower_90", "lower_50",
                                  "median", "upper_50", "upper_90"))
  expect_identical(out$predictions$n, c(2L, 3L, 1L))
  expect_equal(out$predictions$observed, observed)
  expect_equal(out$predictions$upper_90, qnorm(0.95, mean, sd))
  # A group of one observation has the scores of the observation.
  single <- assess(fit, list(6), seed = 1)
  expect_equal(single$scores$CRPS, out$scores$CRPS[3])
  expect_named(single$predictions, c("model", "test_set", "row", "observed",
                                     "mean", "lower_90", "lower_50", "median",
                                     "upper_50", "upper_90"))
  expect_equal(single$predictions[, -(2:3)], out$predictions[3, -(2:4)],
               ignore_attr = TRUE)
})

test_that("pool = TRUE scores the share of positives of binomial groups", {
  data <- line_data(y = c(3, 9, 6, 2, 1), n = c(10, 12, 8, 5, 4),
                    x1 = 1:5, area = c("a", "a", "b", "b", "b"))
  fit <- make_probit_fit()
  fit$data <- data
  fit$y <- data$y
  fit$units_m <- data$n
  fit$coords <- sf::st_coordinates(data)
  fit$ID_coords <- 1:5
  fit$D <- cbind(1, 1:5)
  set.seed(62)
  link <- matrix(rnorm(5 * 40, -0.5, 0.6), 5)
  local_mocked_bindings(predict_test_set = mock_draws(link),
                        calibration_reference = independent_reference)
  sets <- create_test_sets(fit, groups = "area")
  out <- assess(list(probit = fit), sets, pool = TRUE, seed = 1)
  for (k in 1:2) {
    rows <- list(1:2, 3:5)[[k]]
    total <- sum(data$n[rows])
    probabilities <- brute_force_pooled(
      data$n[rows], pnorm(link[rows, ]), function(k, n, p) dbinom(k, n, p),
      total
    )
    cumulative <- cumsum(probabilities)
    y <- sum(data$y[rows])
    expect_equal(out$scores$CRPS[k],
                 sum((cumulative - (0:total >= y))^2) / total,
                 tolerance = 1e-8)
    expect_equal(out$scores$pit_upper[k], cumulative[y + 1], tolerance = 1e-8)
    expect_equal(out$scores$pit_lower[k], cumulative[y], tolerance = 1e-8)
    expect_equal(out$predictions$observed[k], y / total)
    expect_equal(out$predictions$mean[k],
                 sum((0:total) * probabilities) / total, tolerance = 1e-8)
    expect_equal(out$predictions$lower_90[k] * total,
                 which(cumulative >= 0.05)[1] - 1)
  }
  # One binomial observation pooled alone has the scores of its share.
  alone <- assess(list(probit = fit),
                  create_test_sets(fit, groups = c("a", "b", "c", "d", "e")),
                  pool = TRUE, seed = 1)
  rows <- assess(list(probit = fit), as.list(1:5), seed = 1)
  expect_equal(alone$scores$CRPS, rows$scores$CRPS / data$n)
  expect_equal(alone$scores$pit_upper, rows$scores$pit_upper)
})

test_that("pool = TRUE needs test sets of groups", {
  fit <- make_assess_prediction_fit(pooled_data(), "x1")
  expect_input_error(assess(fit, list(1:2), pool = TRUE), "test_sets",
                     "must have groups")
  expect_input_error(assess(fit, create_test_sets(fit), pool = TRUE),
                     "test_sets", "must have groups")
  expect_input_error(assess(fit, list(1:2), pool = "yes"), "pool")
})

test_that("pooled outcomes leave out missing values, and groups without rows", {
  data <- pooled_data()
  data$x1[4] <- NA
  fit <- make_assess_prediction_fit(data, "x1")
  # Draws for the rows of the data, by their responses, which differ. Those of
  # the row with a missing value would make a score missing.
  draws <- matrix(rnorm(6 * 20), 6)
  draws[4, ] <- NA
  local_mocked_bindings(predict_test_set = function(fit, newdata, ...) {
    draws[match(newdata$y, data$y), , drop = FALSE]
  })
  groups <- factor(data$area, levels = c("a", "b", "c", "empty"))
  expect_warning(
    out <- assess(fit, create_test_sets(fit, groups = groups), pool = TRUE),
    "1 observation with missing values"
  )
  expect_identical(out$scores$group, c("a", "b", "c"))
  expect_identical(out$predictions$n, c(2L, 2L, 1L))
  expect_equal(out$predictions$observed[2], mean(data$y[c(3, 5)]))
  expect_true(all(is.finite(out$scores$CRPS)))
  # A group whose observations all have missing values has no outcome.
  data$x1[6] <- NA
  fit <- make_assess_prediction_fit(data, "x1")
  expect_warning(
    out <- assess(fit, create_test_sets(fit, groups = data$area), pool = TRUE),
    "2 observations with missing values"
  )
  expect_identical(out$scores$group, c("a", "b"))
})

test_that("a group tested in several test sets counts once in the summary", {
  data <- pooled_data()
  fit <- make_assess_prediction_fit(data, "x1")
  local_mocked_bindings(predict_test_set = mock_draws(matrix(rnorm(6 * 30), 6)))
  sets <- create_test_sets(fit, groups = "area", fraction = 0.5, repeats = 3,
                           seed = 1)
  out <- assess(list(a = fit, b = fit), sets, pool = TRUE, seed = 1)
  expect_identical(nrow(out$scores), 2L * 9L)
  expect_identical(out$scores$group[1:3], c("a", "b", "c"))
  scores <- out$scores[out$scores$model == "a", ]
  by_group <- tapply(scores$CRPS, scores$group, mean)
  summarised <- summary(out)
  expect_equal(summarised["a", "CRPS"], mean(by_group))
  expect_equal(attr(summarised, "n_observations"), c(a = 3, b = 3))
  expect_true(attr(summarised, "pooled"))
  printed <- squish(capture.output(print(out)))
  expect_match(printed, "Scores over 3 groups", fixed = TRUE)
  expect_match(printed, "The outcomes of each group of a test set are pooled, and each group counts once.", fixed = TRUE)
  expect_match(printed, "units of the mean of the response", fixed = TRUE)
  expect_match(printed, "predictive intervals of the groups", fixed = TRUE)
  expect_match(squish(capture.output(print(summary(out, reference = "a")))),
               "Scores over 3 groups", fixed = TRUE)
  table <- to_table(out, reference = "a")
  expect_s3_class(table, "knitr_kable")
})

test_that("a failed test set of groups leaves their scores missing", {
  data <- pooled_data()
  fit <- make_assess_prediction_fit(data, "x1")
  draws <- matrix(rnorm(6 * 20), 6)
  draws[4, 3] <- Inf
  local_mocked_bindings(predict_test_set = mock_draws(draws))
  sets <- create_test_sets(fit, "random", n_sets = 2, groups = "area", seed = 2)
  expect_warning(out <- assess(fit, sets, pool = TRUE), "1 of 2 test-set")
  failed <- out$failures$test_set
  missing <- out$scores$test_set == failed
  expect_true(all(is.na(out$scores$CRPS[missing])))
  expect_true(all(is.finite(out$scores$CRPS[!missing])))
  expect_true(all(is.na(out$predictions$median[missing])))
  # The groups of the failed test set keep their number of observations.
  expect_identical(sum(out$predictions$n), 6L)
  expect_true("b" %in% out$scores$group[missing])
})

test_that("binomial groups of one binary observation are binary outcomes", {
  data <- line_data(y = c(1, 0, 1, 1), n = 1, x1 = 1:4)
  fit <- make_probit_fit()
  fit$data <- data
  fit$y <- data$y
  fit$units_m <- data$n
  fit$coords <- sf::st_coordinates(data)
  fit$ID_coords <- 1:4
  fit$D <- cbind(1, 1:4)
  # Draws that differ, whose rounding is not exact.
  set.seed(21)
  local_mocked_bindings(predict_test_set = mock_draws(matrix(rnorm(4 * 50), 4)),
                        calibration_reference = independent_reference)
  one_each <- assess(list(probit = fit),
                     create_test_sets(fit, groups = 1:4), pool = TRUE)
  expect_true(binary_models(one_each)[["probit"]])
  pairs <- assess(list(probit = fit),
                  create_test_sets(fit, groups = c(1, 1, 2, 2)), pool = TRUE)
  expect_false(binary_models(pairs)[["probit"]])
})

test_that("the observations of a group are weighted by the slope of their mean", {
  traits <- family_traits("binomial")
  members <- list(1:2, 3)
  link <- matrix(c(0, 0, 2, 0, 0, 2), 3)
  weights <- pooled_weights(members, c(10, 30, 5), link, stats::plogis,
                            traits)
  # The slope of the mean is p (1 - p) times the trials, the same at both rows.
  expect_equal(weights[[1]], c(0.25, 0.75))
  expect_identical(weights[[2]], 1)
  gaussian <- pooled_weights(list(1:4), rep(1, 4), matrix(0, 4, 2), identity,
                             family_traits("gaussian"))
  expect_identical(gaussian[[1]], rep(0.25, 4))
})

test_that("the reference of pooled outcomes pools the working observations", {
  set.seed(63)
  n <- 12
  fit <- make_assess_prediction_fit(line_data(y = rnorm(n), x1 = seq_len(n)),
                                    "x1")
  working <- working_model(fit)
  test <- 1:6
  pool <- list(members = list(1:2, 3:6), weights = list(c(0.5, 0.5),
                                                        rep(0.25, 4)))
  run <- function(pool) {
    withr::with_seed(5, candidate_errors(
      working, list(list(test = test, left_out = test, pool = pool)), 50,
      n_candidates = 1L, refit = FALSE
    ))
  }
  by_observation <- run(NULL)
  pooled <- run(pool)
  expect_identical(dim(pooled), c(2L, 50L))
  # Independent observations of variance 1, so a group's mean has the sum of
  # their standardised errors over the square root of their number.
  errors <- qnorm(by_observation)
  expect_equal(pooled[1, ], pnorm(colSums(errors[1:2, ]) / sqrt(2)))
  expect_equal(pooled[2, ], pnorm(colSums(errors[3:6, ]) / sqrt(4)))
})

test_that("the reference of pooled outcomes has their correlation and weights", {
  # A working model of correlated observations, whose test observations are
  # pooled with unequal weights.
  n <- 8
  covariance <- exp(-as.matrix(dist(1:n)) / 3) + diag(0.2, n)
  working <- list(design = matrix(1, n, 1), theta = c(sigma2 = 1),
                  free = character(), covariance = function(theta) covariance)
  test <- 1:4
  pool <- list(members = list(1:2, 3:4), weights = list(c(0.3, 0.7),
                                                        c(0.5, 0.5)))
  run <- function(pool) {
    withr::with_seed(5, candidate_errors(
      working, list(list(test = test, left_out = test, pool = pool)), 40,
      n_candidates = 1L, refit = FALSE
    ))
  }
  by_observation <- run(NULL)
  pooled <- run(pool)
  # The covariance of the errors of the test observations given the others.
  conditional <- solve(solve(covariance)[test, test])
  errors <- qnorm(by_observation) * sqrt(diag(conditional))
  for (k in 1:2) {
    rows <- pool$members[[k]]
    weights <- pool$weights[[k]]
    spread <- sqrt(drop(t(weights) %*% conditional[rows, rows] %*% weights))
    expect_equal(pooled[k, ], pnorm(colSums(weights * errors[rows, ]) / spread))
  }
  # Without the correlation the spread would differ.
  expect_gt(abs(conditional[1, 2]), 0.05)
})

test_that("assess_prediction() pools the outcomes of fits of every family", {
  skip_on_cran()
  groups <- rep(c("west", "east"), length.out = fixture_n)
  groups[order(fixture_columns$x)] <- rep(c("west", "middle", "east"),
                                          length.out = fixture_n)
  control <- set_control_mcmc(n_draws = 200, burnin = 100, thin = 2)
  for (fit in list(gaussian_model, binomial_model, poisson_model)) {
    sets <- create_test_sets(fit, groups = groups)
    out <- assess(fit, sets, pool = TRUE, control_mcmc = control, seed = 1)
    expect_identical(nrow(out$failures), 0L)
    expect_identical(sort(out$scores$group), c("east", "middle", "west"))
    expect_true(all(is.finite(out$scores$CRPS)))
    expect_true(all(out$scores$pit_lower <= out$scores$pit_upper))
    expect_true(is.finite(out$calibration$area$PIT_area_limit))
    expect_identical(dim(out$calibration$simulated[[1]]), c(999L, 101L))
    expect_true(all(out$predictions$lower_90 <= out$predictions$upper_90))
  }
})

test_that("pooled Gaussian groups have the scores of their closed form", {
  skip_on_cran()
  fit <- grouped_fit()
  control <- set_control_mcmc(n_draws = 5000, burnin = 0, thin = 1)
  sets <- create_test_sets(fit, groups = "group")
  out <- assess(fit, sets, pool = TRUE, control_mcmc = control, seed = 2)
  exact <- do.call(rbind, lapply(sets$sets, function(set) {
    prediction <- exact_prediction(fit, set$test)
    m <- length(set$test)
    mean <- mean(prediction$mean)
    sd <- sqrt(sum(prediction$outcome)) / m
    y <- mean(fit$y[set$test])
    data.frame(crps = normal_crps(y, mean, sd), pit = pnorm(y, mean, sd))
  }))
  expect_equal(out$scores$CRPS, exact$crps, tolerance = 0.03)
  expect_equal(out$scores$pit_lower, exact$pit, tolerance = 0.03)
})
