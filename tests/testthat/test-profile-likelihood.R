test_that("profiles of a binomial fit have their grids, deviances and intervals", {
  skip_on_cran()
  profiles <- profile(binomial_model, parameters = c("cov", "sigma2"),
                      pairs = list(c("sigma2", "phi")), n_points = 5,
                      n_grid = 3, n_draws = 200, seed = 1, messages = FALSE)
  expect_s3_class(profiles, "RiskMap_profile")
  expect_named(profiles$marginal, c("beta.cov", "sigma2"))
  expect_named(profiles$joint, "sigma2:phi")
  expect_equal(nrow(profiles$joint[[1]]), 9L)
  for (marginal in profiles$marginal) {
    expect_gte(nrow(marginal), 5L)
    expect_gte(min(marginal$deviance, na.rm = TRUE), -1e-8)
  }
  intervals <- profiles$intervals
  expect_equal(intervals$parameter, c("beta.cov", "sigma2"))
  inside <- with(intervals, (is.na(profile_lower) | profile_lower <= estimate) &
                   (is.na(profile_upper) | estimate <= profile_upper))
  expect_true(all(inside))
  # Variances are reported on their natural scale.
  expect_equal(intervals$estimate[2], exp(binomial_model$estimate$sigma2))
})

test_that("profiles of a binomial fit have the labels of summary()", {
  profiles <- profile(binomial_model, parameters = "sigma2", n_points = 5,
                      n_draws = 200, seed = 1, messages = FALSE)
  summaries <- summary(binomial_model)
  expect_identical(unname(unlist(profiles$labels)),
                   c(rownames(summaries$reg_coef), rownames(summaries$sp),
                     rownames(summaries$ranef)))
  expect_identical(profiles$intervals$label, "Spatial process var.")
  # The ratio of the nugget to the spatial variance has no label in summary().
  nugget <- parameter_table("(Intercept)", fix_tau2 = TRUE,
                            distance_units = "km")
  expect_identical(profile_labels(nugget, c("sigma2", "nu2", "tau2")),
                   list(sigma2 = "Spatial process var.",
                        nu2 = "Nugget variance ratio",
                        tau2 = "Variance of the nugget"))
})

test_that("profiling restores the random number state", {
  set.seed(42)
  expected <- stats::runif(1)
  set.seed(42)
  invisible(profile(binomial_model, parameters = "cov", pairs = list(),
                    n_points = 5, n_draws = 200, seed = 1, messages = FALSE))
  expect_equal(stats::runif(1), expected)
})

test_that("without a seed, profile() draws one from the session and returns it (N7)", {
  skip_on_cran()
  set.seed(42)
  drawn <- sample.int(.Machine$integer.max, 1L)
  expected <- stats::runif(1)
  set.seed(42)
  profiles <- profile(binomial_model, parameters = "cov", pairs = list(),
                      n_points = 5, n_draws = 200, messages = FALSE)
  # The draw of the seed is the only change to the session's stream.
  expect_identical(stats::runif(1), expected)
  expect_identical(profiles$settings$seed, drawn)
  again <- profile(binomial_model, parameters = "cov", pairs = list(),
                   n_points = 5, n_draws = 200, seed = drawn, messages = FALSE)
  expect_identical(again$marginal, profiles$marginal)
  set.seed(42)
  expect_identical(profile(binomial_model, parameters = "cov", pairs = list(),
                           n_points = 5, n_draws = 200,
                           messages = FALSE)$marginal, profiles$marginal)
  expect_input_error(profile(binomial_model, seed = -1, messages = FALSE),
                     "seed")
  expect_input_error(profile(binomial_model, seed = 1.5, messages = FALSE),
                     "seed")
  # A profile that fails leaves the stream as it was.
  set.seed(42)
  expected <- stats::runif(1)
  set.seed(42)
  expect_input_error(profile(binomial_model, parameters = "kappa",
                             messages = FALSE), "parameters")
  expect_identical(stats::runif(1), expected)
  # A Gaussian profile has no bank, so it draws no seed.
  set.seed(42)
  expected <- stats::runif(1)
  set.seed(42)
  gaussian <- profile(gaussian_intercept_model, parameters = "phi",
                      n_points = 5, messages = FALSE)
  expect_identical(stats::runif(1), expected)
  expect_null(gaussian$settings$seed)
})

test_that("profile rejects fits and settings it cannot handle", {
  uncertified <- binomial_model
  uncertified$mcml_history <- NULL
  expect_error(profile(uncertified), "binomial, Poisson and negative binomial")
  expect_error(profile(binomial_model, parameters = "kappa", messages = FALSE),
               "must name parameters of the fit")
  expect_error(profile(binomial_model, n_points = 2), "n_points")
  expect_error(profile(binomial_model, level = 1.5), "level")
})

fit_binomial_link <- function(family, invlink = NULL) {
  glgpm(y ~ cov + gp(), data = binomial_data, family = family,
        invlink = invlink, denominator = denominator,
        control_mcmc = control_mcmc, seed = fixture_seed,
        control_mcml = fixture_control_mcml, messages = FALSE)
}
link_fits <- list(probit = fit_binomial_link(binomial("probit")),
                  cloglog = fit_binomial_link(binomial("cloglog")),
                  custom = fit_binomial_link("binomial", stats::pnorm))

# The inverse link with which profile() builds its engine, or
# list(missing = TRUE) when it passes none.
capture_profile_invlink <- function(fitted) {
  captured <- NULL
  local_mocked_bindings(
    make_adaptive_mcml_engine = function(..., invlink = list(missing = TRUE)) {
      captured <<- invlink
      stop("engine captured")
    }
  )
  expect_error(profile(fitted, parameters = "sigma2", n_draws = 200,
                       seed = 1, messages = FALSE), "engine captured")
  captured
}

test_that("a profile rebuilds the likelihood with the link of the fit", {
  for (fitted in link_fits) {
    invlink <- capture_profile_invlink(fitted)
    expect_identical(invlink$inv, fitted$link_function$inv)
    expect_identical(invlink$d1, fitted$link_function$d1)
    expect_identical(invlink$d2, fitted$link_function$d2)
    expect_identical(invlink$link, fitted$link_function$link)
  }
  expect_identical(capture_profile_invlink(link_fits$probit)$link, "probit")
  # A canonical link passes none, so the engine takes the canonical path.
  expect_null(capture_profile_invlink(binomial_model))
  expect_null(capture_profile_invlink(poisson_model))
})

test_that("a profile with a named link has the log-likelihood of the fit", {
  for (link in c("probit", "cloglog")) {
    fitted <- link_fits[[link]]
    problem <- make_profile_problem(fitted, 2000L, 1L)
    # The fit's log-likelihood is on its own bank of 500 draws, with a Monte
    # Carlo standard error of about 0.01 to 0.02. With the logit link in place
    # of the fit's, the two differed by 1.04 for probit and 3.50 for cloglog.
    expect_lt(abs(problem$value(problem$estimate) - fitted$log_lik), 0.05)
    expect_lt(abs(problem$max_loglik - fitted$log_lik), 0.05)
    # The maximum on the bank is the fit's estimate up to Monte Carlo error,
    # a few hundredths of a standard error by the certificates of these fits.
    # With the logit link it moved by up to 1.4 standard errors for probit
    # and 3.2 for cloglog.
    moved <- (problem$bank_estimate - problem$estimate) /
      problem$standard_errors
    expect_lt(max(abs(moved)), 0.1)
  }
})

# A profile whose engine is built without any 'invlink', as before profiles
# took the link of the fit.
profile_without_link <- function(fitted, settings) {
  build_engine <- make_adaptive_mcml_engine
  local_mocked_bindings(
    make_adaptive_mcml_engine = function(..., invlink) build_engine(...)
  )
  do.call(profile, c(list(fitted), settings))
}

test_that("a profile of a canonical fit is that of an engine given no link", {
  skip_on_cran()
  settings <- list(parameters = c("cov", "sigma2"), n_points = 5,
                   n_draws = 200, seed = 1, messages = FALSE)
  for (fitted in list(binomial_model, poisson_model)) {
    expect_identical(do.call(profile, c(list(fitted), settings)),
                     profile_without_link(fitted, settings))
  }
})

test_that("the profile plot returns one object, draws nothing and has its panels", {
  skip_on_cran()
  profiles <- profile(binomial_model, parameters = c("sigma2", "phi"),
                      pairs = list(c("sigma2", "phi")), n_points = 5,
                      n_grid = 3, n_draws = 200, seed = 1, messages = FALSE)
  # plot() runs on a device of its own, since another test may have left one
  # open, and anything drawn would be in that device's display list.
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  withr::defer(if (device %in% grDevices::dev.list()) grDevices::dev.off(device))
  grDevices::dev.control("enable")
  corner <- plot(profiles)
  # One joint profile with both marginals is a corner plot: the first
  # marginal above the joint profile, the second on its right.
  expect_s3_class(corner, "patchwork")
  expect_length(corner, 4L)
  expect_s3_class(corner[[2]], "spacer")
  expect_identical(corner[[3]]$labels$title, "Joint profile")
  expect_identical(corner[[1]]$labels$title, profiles$labels$sigma2)
  expect_identical(corner[[4]]$labels$title, profiles$labels$phi)
  # Without the joint profile, the marginal panels side by side.
  marginals <- plot(profiles, pairs = character())
  expect_s3_class(marginals, "patchwork")
  expect_length(marginals, 2L)
  expect_output(print(profiles), "Profile likelihood")
  # A single panel is a ggplot.
  panel <- function(scale, parameters = character(), pairs = character()) {
    plot(profiles, parameters = parameters, pairs = pairs, scale = scale)
  }
  panels <- list(sigma2 = panel("loglik", "sigma2"),
                 phi = panel("loglik", "phi"),
                 "sigma2:phi" = panel("loglik", pairs = "sigma2:phi"))
  expect_true(all(vapply(panels, ggplot2::is_ggplot, logical(1))))
  expect_false(any(vapply(panels, inherits, logical(1), what = "patchwork")))
  expect_null(grDevices::recordPlot()[[1]])
  grDevices::dev.off(device)

  # The relative log-likelihood by default, minus half the deviance.
  deviance <- list(sigma2 = panel("deviance", "sigma2"),
                   phi = panel("deviance", "phi"),
                   "sigma2:phi" = panel("deviance", pairs = "sigma2:phi"))
  for (layer in 3:5) {
    expect_equal(ggplot2::layer_data(panels$sigma2, layer)$y,
                 -ggplot2::layer_data(deviance$sigma2, layer)$y / 2)
  }
  expect_equal(ggplot2::layer_data(panels$phi, 2)$yintercept,
               -stats::qchisq(0.95, 1) / 2)
  expect_equal(ggplot2::layer_data(deviance$phi, 2)$yintercept,
               stats::qchisq(0.95, 1))
  expect_equal(panels$sigma2$coordinates$limits$y,
               -rev(deviance$sigma2$coordinates$limits$y) / 2)
  expect_identical(panels$sigma2$labels$y, "Relative log-likelihood")
  expect_identical(deviance$sigma2$labels$y, "Profile deviance")
  expect_match(panels[["sigma2:phi"]]$labels$subtitle, "log-likelihood regions")
  expect_match(deviance[["sigma2:phi"]]$labels$subtitle, "deviance regions")
  # Short title and ridge entries: the axes name the parameters.
  expect_identical(panels[["sigma2:phi"]]$labels$title, "Joint profile")
  joint_layers <- panels[["sigma2:phi"]]$layers
  expect_setequal(unique(joint_layers[[length(joint_layers)]]$data$ridge),
                  c("best y for each x", "best x for each y"))
  # The joint regions are the same on both scales.
  regions <- function(panel) table(ggplot2::layer_data(panel, 1)$fill)
  expect_identical(regions(panels[["sigma2:phi"]]),
                   regions(deviance[["sigma2:phi"]]))
  expect_error(plot(profiles, scale = "likelihood"), "must be one of")
  expect_input_error(plot(profiles, parameters = character(),
                          pairs = character()), "parameters")
  # A profile with joint profiles only blames the empty pairs.
  joint_only <- profiles
  joint_only$marginal <- list()
  expect_input_error(plot(joint_only, pairs = character()), "pairs")

  # The axes of a joint profile end at the grid point next to its 95% region,
  # and the marginal panels of the corner plot share them.
  narrow <- profiles
  steps <- -3:3 / 2
  cells <- expand.grid(i = seq_along(steps), j = seq_along(steps))
  narrow$joint[[1]] <- structure(
    data.frame(first = profiles$estimate[["sigma2"]] + steps[cells$i],
               second = profiles$estimate[["phi"]] + steps[cells$j],
               deviance = ifelse(abs(cells$i - 4) <= 1 & abs(cells$j - 4) <= 1,
                                 1, 50)),
    pair = c("sigma2", "phi"))
  open <- narrow$intervals$parameter %in% c("sigma2", "phi")
  narrow$intervals[open, c("profile_lower", "profile_upper",
                           "wald_lower", "wald_upper")] <- NA
  limits <- function(name) exp(profiles$estimate[[name]] + c(-1, 1))
  joint_panel <- plot(narrow, parameters = character())
  expect_equal(joint_panel$coordinates$limits$x, limits("sigma2"))
  expect_equal(joint_panel$coordinates$limits$y, limits("phi"))
  corner <- plot(narrow)
  expect_equal(corner[[1]]$coordinates$limits$x, limits("sigma2"))
  expect_equal(corner[[4]]$coordinates$limits$x, limits("phi"))
  # A profile or Wald interval wider than the region widens the axis.
  narrow$intervals$profile_upper[narrow$intervals$parameter == "sigma2"] <-
    exp(profiles$estimate[["sigma2"]] + 1.2)
  expect_equal(plot(narrow, parameters = character())$coordinates$limits$x,
               exp(profiles$estimate[["sigma2"]] + c(-1, 1.5)))
  narrow$intervals$wald_lower[narrow$intervals$parameter == "phi"] <-
    exp(profiles$estimate[["phi"]] - 1.2)
  expect_equal(plot(narrow, parameters = character())$coordinates$limits$y,
               exp(profiles$estimate[["phi"]] + c(-1.5, 1)))
  # A region that reaches the edge of the grid keeps the whole grid.
  narrow$joint[[1]]$deviance <- 1
  expect_equal(plot(narrow, parameters = character())$coordinates$limits$y,
               exp(profiles$estimate[["phi"]] + c(-1.5, 1.5)))
})

test_that("profiles and their print and plot stop on an argument they don't use", {
  profiles <- profile(binomial_model, parameters = "phi", n_points = 5,
                      n_draws = 200, seed = 1, messages = FALSE)
  expect_input_error(profile(binomial_model, parameters = "phi",
                             n_points = 5, n_draws = 200, seed = 1,
                             messages = FALSE,
                             levels = 0.9),
                     "levels", "Check the spelling")
  expect_input_error(print(profiles, digits = 3), "digits")
  expect_input_error(plot(profiles, colour = "red"), "colour")
  expect_input_error(plot(profiles, "phi", NULL, "loglik", 1), "...")
})

test_that("profile() and plot_profile() take a pair as two names or as one", {
  profile_pairs <- function(pairs) {
    profile(gaussian_model, parameters = c("cov", "phi"), pairs = pairs,
            n_points = 5, n_grid = 3, messages = FALSE)
  }
  profiles <- profile_pairs(list(c("cov", "phi")))
  expect_named(profiles$joint, "beta.cov:phi")
  for (pairs in list("cov:phi", list("beta.cov:phi"), c(pairs = "cov:phi"),
                     list(c("cov", "phi"), "cov:phi", "beta.cov:phi"))) {
    expect_identical(profile_pairs(pairs)$joint, profiles$joint)
  }
  # Two names in a vector are taken for two pairs, and the error says how to
  # give one.
  expect_input_error(profile_pairs(c("cov", "phi")), "pairs",
                     "list(c(\"cov\", \"phi\"))")
  # plot_profile() takes the pairs and parameters that profile() takes.
  panel_data <- function(...) {
    ggplot2::layer_data(plot_profile(profiles, ...), 1L)
  }
  joint <- panel_data(parameters = character(), pairs = "beta.cov:phi")
  for (pairs in list(list(c("cov", "phi")), list(c("beta.cov", "phi")),
                     "cov:phi", list("cov:phi"))) {
    expect_identical(panel_data(parameters = character(), pairs = pairs),
                     joint)
  }
  expect_identical(panel_data(parameters = "cov", pairs = character()),
                   panel_data(parameters = "beta.cov", pairs = character()))
  # A profile named twice is drawn once, as one panel and not two.
  one_panel <- function(plot) {
    ggplot2::is_ggplot(plot) && !inherits(plot, "patchwork")
  }
  expect_true(one_panel(plot_profile(profiles, parameters = c("cov", "beta.cov"),
                                     pairs = character())))
  expect_true(one_panel(plot_profile(profiles, parameters = character(),
                                     pairs = list("cov:phi",
                                                  c("beta.cov", "phi")))))
  expect_input_error(plot_profile(profiles, pairs = "phi:cov"), "pairs",
                     "beta.cov:phi")
  expect_input_error(plot_profile(profiles, pairs = list("phi")), "pairs")
  expect_input_error(plot_profile(profiles, parameters = "sigma2"),
                     "parameters")
  # Pairs that are not two names of different parameters.
  for (pairs in list(c("cov", "phi"), list(c("cov", "phi", "sigma2")),
                     list(c("phi", NA)), list(c("phi", "phi")),
                     list(c("cov", "beta.cov")), list("phi:phi"), 1,
                     list(1:2), "sigma2:range")) {
    expect_input_error(profile_pairs(pairs), "pairs")
  }
})

test_that("a pair named first:second is split where both are parameters", {
  names <- c("beta.(Intercept)", "beta.x", "beta.z", "beta.x:z", "sigma2",
             "phi")
  expect_identical(read_profile_pairs("x:z:phi", names), list(c("x:z", "phi")))
  expect_identical(read_profile_pairs(list("beta.x:z:phi", c("x:z", "phi")),
                                      names),
                   list(c("beta.x:z", "phi"), c("x:z", "phi")))
  expect_identical(read_profile_pairs(c("x:phi", "sigma2:phi"), names),
                   list(c("x", "phi"), c("sigma2", "phi")))
  expect_identical(read_profile_pairs(NULL, names), list())
  expect_identical(read_profile_pairs(character(), names), list())
  expect_input_error(read_profile_pairs("x:y:phi", names), "pairs",
                     "can't be split")
  expect_input_error(read_profile_pairs("x:z:w",
                                        c(names, "beta.w", "beta.z:w")),
                     "pairs", "more than one way")
  expect_input_error(read_profile_pairs("phi", names), "pairs",
                     "first:second")
})

test_that("logarithmic axes are labelled with plain numbers", {
  expect_identical(plain_number_labels()(c(1e-5, 0.001, 0.03, 0.1, 1, 10, 1000)),
                   c("0.00001", "0.001", "0.03", "0.1", "1", "10", "1,000"))
  profile <- data.frame(value = log(c(1e-6, 1e-4, 0.01, 1)), loglik = 0,
                        deviance = c(9, 4, 0, 4))
  profiles <- structure(list(
    marginal = list(sigma2 = profile), estimate = c(sigma2 = log(0.01)),
    standard_errors = c(sigma2 = 2), labels = list(sigma2 = "Variance"),
    intervals = data.frame(parameter = "sigma2", label = "Variance",
                           estimate = 0.01, profile_lower = 1e-4,
                           profile_upper = 1, wald_lower = 0.0002,
                           wald_upper = 0.5),
    level = 0.95
  ), class = "RiskMap_profile")
  labels <- ggplot2::get_guide_data(plot_marginal_profile(profiles, "sigma2"),
                                    "x")$.label
  expect_true(length(labels) > 0)
  expect_false(any(grepl("e", labels)))
})

# A profile problem with an exact log-likelihood in two parameters.
make_toy_profile <- function(loglik, se = c(1, 1)) {
  names <- c("beta.a", "b")
  problem <- list(
    value = loglik, estimate = stats::setNames(c(0, 0), names), names = names,
    labels = list(beta.a = "a", b = "b"),
    standard_errors = stats::setNames(se, names),
    lower = c(-30, -30), upper = c(30, 30)
  )
  problem$control <- make_optimiser_control(1)
  best <- maximise_profile(problem, integer(), numeric(), c(0, 0))
  problem$bank_estimate <- best$par
  problem$max_loglik <- best$value
  problem
}

test_that("profile intervals are exact for a quadratic log-likelihood", {
  problem <- make_toy_profile(function(w) -0.5 * w[1]^2 - 0.5 * (w[2] - w[1])^2)
  profile <- profile_one_parameter(problem, "beta.a", 5L, 3)
  intervals <- profile_intervals(
    problem, list(beta.a = add_profile_deviance(profile, problem$max_loglik)),
    0.95)
  expect_equal(c(intervals$profile_lower, intervals$profile_upper),
               c(-1, 1) * stats::qnorm(0.975), tolerance = 1e-5)
  expect_type(profile$second_start, "logical")
})

test_that("a parameter of a family is profiled on its working scale and shown on its own", {
  # The size theta of a negative binomial family is fitted on the scale of
  # log(1 / theta), so its limits change places on the natural scale.
  centre <- -log(2)
  problem <- make_toy_profile(function(w) {
    -0.5 * (w[1] - centre)^2 - 0.5 * w[2]^2
  })
  problem$names <- c("theta", "b")
  names(problem$estimate) <- problem$names
  names(problem$standard_errors) <- problem$names
  problem$labels <- list(theta = "Negative binomial size", b = "b")
  problem$estimate[["theta"]] <- centre
  best <- maximise_profile(problem, integer(), numeric(), c(centre, 0))
  problem$bank_estimate <- best$par
  problem$max_loglik <- best$value
  profile <- profile_one_parameter(problem, "theta", 5L, 3)
  intervals <- profile_intervals(
    problem, list(theta = add_profile_deviance(profile, problem$max_loglik)),
    0.95)
  z <- stats::qnorm(0.975)
  expect_equal(intervals$estimate, 2)
  expect_equal(c(intervals$profile_lower, intervals$profile_upper),
               2 * exp(c(-z, z)), tolerance = 1e-5)
  expect_equal(c(intervals$wald_lower, intervals$wald_upper),
               2 * exp(c(-z, z)), tolerance = 1e-12)
  expect_identical(profile_natural("theta", -log(2)), exp(log(2)))
  expect_identical(profile_natural("sigma2_me", log(3)), exp(log(3)))
  expect_identical(profile_natural("beta.x", 0.5), 0.5)
})

test_that("a flat profile is extended with doubling steps and left open", {
  problem <- make_toy_profile(function(w) -0.001 * w[1]^2 - 0.5 * w[2]^2)
  profile <- profile_one_parameter(problem, "beta.a", 5L, 3)
  # Two regular steps of 1.5, then steps of 3, 6 and 12, five points a side.
  expect_equal(sort(profile$value),
               c(-24, -12, -6, -3, -1.5, 0, 1.5, 3, 6, 12, 24), tolerance = 1e-8)
  intervals <- profile_intervals(
    problem, list(beta.a = add_profile_deviance(profile, problem$max_loglik)),
    0.95)
  expect_true(is.na(intervals$profile_lower) && is.na(intervals$profile_upper))
})

test_that("a crossing between distant points is refined", {
  # The deviance is quadratic near the estimate and much steeper beyond 2,
  # so the interval ends are at 1.96 but the grid jumps over them.
  loglik <- function(w) {
    a <- abs(w[1])
    -0.5 * a^2 - 5 * max(a - 2, 0)^3 - 0.5 * w[2]^2
  }
  problem <- make_toy_profile(loglik, se = c(0.5, 1))
  profile <- profile_one_parameter(problem, "beta.a", 5L, 1)
  intervals <- profile_intervals(
    problem, list(beta.a = add_profile_deviance(profile, problem$max_loglik)),
    0.95)
  expect_equal(intervals$profile_upper, stats::qnorm(0.975), tolerance = 1e-4)
})

test_that("profiles on two cores equal those on one", {
  skip_on_cran()
  skip_on_os("windows")
  skip_if_not_installed("RhpcBLASctl")
  # The workers use one BLAS thread. The serial profile does too here, since
  # with several threads its sums are ordered differently and the profiles
  # agree only up to rounding.
  blas_threads <- RhpcBLASctl::blas_get_num_procs()
  omp_threads <- RhpcBLASctl::omp_get_max_threads()
  RhpcBLASctl::blas_set_num_threads(1L)
  RhpcBLASctl::omp_set_num_threads(1L)
  on.exit({
    RhpcBLASctl::blas_set_num_threads(blas_threads)
    RhpcBLASctl::omp_set_num_threads(omp_threads)
  }, add = TRUE)
  serial <- profile(binomial_model, parameters = c("cov", "sigma2"),
                    pairs = list(c("sigma2", "phi")), n_points = 5,
                    n_grid = 3, n_draws = 200, seed = 1, messages = FALSE)
  parallel <- profile(binomial_model, parameters = c("cov", "sigma2"),
                      pairs = list(c("sigma2", "phi")), n_points = 5,
                      n_grid = 3, n_draws = 200, seed = 1, cores = 2,
                      messages = FALSE)
  expect_identical(parallel$marginal, serial$marginal)
  expect_identical(parallel$joint, serial$joint)
  expect_identical(parallel$intervals, serial$intervals)
  expect_error(profile(binomial_model, cores = 0), "cores")
})

test_that("a coefficient is profiled in the user's units on the standardised scale", {
  problem <- make_profile_problem(binomial_model, 200L, 1L)
  index <- match("beta.(Intercept)", problem$names)
  value <- unname(problem$bank_estimate[index] + 0.3)
  standardised <- maximise_profile(problem, index, value,
                                   problem$bank_estimate)
  # The intercept stays fixed in the user's units, although centring mixes it
  # with the other coefficients on the standardised scale.
  expect_identical(unname(standardised$par[[index]]), value)
  expect_equal(problem$value(standardised$par), standardised$value,
               tolerance = 1e-8)
  # Started from its own solution, the optimiser stays there.
  again <- maximise_profile(problem, index, value, standardised$par)
  expect_equal(again$value, standardised$value, tolerance = 1e-3)
})

# A problem on a standardised scale with an exact log-likelihood: internal
# coefficients a1, a2 and a covariance parameter c, user coefficients
# b1 = a1 + a2 and b2 = a2, so that fixing b1 solves for a1.
make_scaled_problem <- function(bound = 30) {
  transform <- matrix(c(1, 0, 1, 1), 2)
  loglik <- function(internal) {
    -0.5 * ((internal[1] - 1)^2 + (internal[2] - 2)^2 + (internal[3] - 3)^2)
  }
  to <- function(w) c(solve(transform, w[1:2]), w[3])
  from <- function(x) c(drop(transform %*% x[1:2]), x[3])
  list(value = function(w) loglik(to(w)), names = c("beta.b1", "beta.b2", "c"),
       lower = c(-30, -30, -20), upper = c(30, 30, 20),
       internal = list(value = loglik, to = to, from = from,
                       transform = transform, p = 2L,
                       lower = c(-bound, -bound, -20),
                       upper = c(bound, bound, 20)),
       control = make_optimiser_control(1))
}

test_that("fixed coefficients and covariance parameters can come in any order", {
  problem <- make_scaled_problem()
  start <- c(3, 2, 3)
  first <- maximise_profile(problem, c(1, 3), c(4, 5), start)
  second <- maximise_profile(problem, c(3, 1), c(5, 4), start)
  expect_equal(second$value, first$value, tolerance = 1e-8)
  expect_equal(second$par, first$par, tolerance = 1e-6)
  # The reported log-likelihood is the one at the returned parameters.
  for (result in list(first, second)) {
    expect_equal(problem$value(result$par), result$value, tolerance = 1e-8)
  }
})

test_that("a coefficient solved from the constraint respects its bounds", {
  # With internal bounds of 1, fixing b1 = a1 + a2 at 2.4 needs a1 = 1.4 or
  # more, so the constraint is infeasible.
  problem <- make_scaled_problem(bound = 1)
  result <- maximise_profile(problem, 1, 2.4, c(0, 0, 3))
  expect_true(is.na(result$value))
  expect_identical(result$status, "infeasible")
})

test_that("a feasible constraint is solved from an infeasible start", {
  # Fixing b1 = a1 + a2 at 29 with b2 = a2 = -2 at the start needs a1 = 31,
  # outside the bounds of 30, although a1 = 14, a2 = 15 is feasible and is
  # the constrained maximum.
  problem <- make_scaled_problem()
  result <- maximise_profile(problem, 1, 29, c(0, -2, 3))
  expect_identical(result$status, "ok")
  expect_equal(result$value, -169, tolerance = 1e-6)
  expect_equal(unname(result$par), c(29, 15, 3), tolerance = 1e-4)
})

test_that("the nearest feasible coefficients meet the constraint and bounds", {
  constraint <- matrix(c(1, 1), 1)
  feasible <- feasible_coefficients(constraint, 29, c(31, -2), c(-30, -30),
                                    c(30, 30))
  expect_identical(feasible$status, "ok")
  expect_equal(sum(feasible$par), 29, tolerance = 1e-10)
  expect_true(all(abs(feasible$par) <= 30))
  # The projection of (31, -2) onto a1 + a2 = 29 within the bounds.
  expect_equal(feasible$par, c(30, -1), tolerance = 1e-4)
  impossible <- feasible_coefficients(constraint, 61, c(31, 30), c(-30, -30),
                                      c(30, 30))
  expect_identical(impossible$status, "infeasible")
})

test_that("a failure to find a value is not reported as infeasible", {
  problem <- make_scaled_problem()
  problem$internal$value <- function(internal) NA_real_
  result <- maximise_profile(problem, 1, 4, c(3, 2, 3))
  expect_true(is.na(result$value))
  expect_identical(result$status, "failed")
})

# A well-identified linear geostatistical model with a nugget: 40 locations
# with four observations each, so that the likelihood uses the Woodbury
# identity. The shared Gaussian fixtures have one observation at each of 20
# locations, so that their likelihood does not use it, and a nugget beside a
# measurement error needs replicates to be well identified.
replicated_data <- local({
  set.seed(21)
  n_locations <- 40L
  locations <- cbind(stats::runif(n_locations, 0, 20000),
                     stats::runif(n_locations, 0, 20000))
  correlation <- matern_correlation(dist(locations), phi = 4000, kappa = 0.5,
                                    return_sym_matrix = TRUE)
  field <- drop(t(chol(correlation)) %*% stats::rnorm(n_locations)) +
    stats::rnorm(n_locations, sd = sqrt(0.3))
  rows <- rep(seq_len(n_locations), each = 4L)
  data <- data.frame(x = locations[rows, 1], z = locations[rows, 2],
                     cov = stats::rnorm(length(rows)))
  data$y <- 1 + 0.5 * data$cov + field[rows] +
    stats::rnorm(length(rows), sd = sqrt(0.2))
  sf::st_as_sf(data, coords = c("x", "z"), crs = 32637)
})
replicated_fit <- glgpm(y ~ cov + gp(nugget = TRUE), data = replicated_data,
                        family = "gaussian", messages = FALSE)

test_that("the profile likelihood of a Gaussian fit is the likelihood of the fit", {
  for (fitted in list(gaussian_model, gaussian_offset_model, replicated_fit)) {
    problem <- make_gaussian_profile_problem(fitted)
    expect_equal(problem$value(problem$estimate), fitted$log_lik,
                 tolerance = 1e-10)
    expect_equal(problem$max_loglik, fitted$log_lik, tolerance = 1e-6)
  }
})

test_that("the Woodbury identity and direct factorisation give one likelihood", {
  expect_false(use_direct_gaussian_covariance(160L, 40L, NULL, TRUE))
  # The second fit has a random effect, so the latent effects have more than
  # one block.
  for (fitted in list(replicated_fit, gaussian_model)) {
    problem <- make_gaussian_profile_problem(fitted)
    scaling <- scale_spatial_coordinates(fitted$coords)
    likelihood <- function(woodbury) {
      make_gaussian_likelihood(
        y = fitted$y, D = standardize_design_matrix(fitted$D)$design,
        distances = pairwise_distances(scaling$coordinates),
        kappa = fitted$kappa, ID_coords = fitted$ID_coords,
        ID_re = if (is.null(fitted$ID_re)) NULL else as.matrix(fitted$ID_re),
        fix_tau2 = fit_fix_tau2(fitted), fix_var_me = fit_fix_var_me(fitted),
        woodbury = woodbury
      )
    }
    latent <- likelihood(TRUE)
    direct <- likelihood(FALSE)
    at_estimate <- problem$internal$to(pmax(problem$estimate, -10))
    p <- ncol(fitted$D)
    for (shift in c(0, 0.5, -2)) {
      internal <- at_estimate
      internal[-seq_len(p)] <- internal[-seq_len(p)] + shift
      expect_equal(latent$value(internal), direct$value(internal),
                   tolerance = 1e-10)
      expect_equal(latent$coefficients(internal),
                   direct$coefficients(internal), tolerance = 1e-8)
    }
  }
})

test_that("Gaussian profiles have every parameter, with the labels of summary()", {
  profiles <- profile(gaussian_model, pairs = list(c("sigma2", "phi")),
                      n_points = 5, n_grid = 3, n_draws = 1,
                      seed = 1, messages = FALSE)
  expect_named(profiles$marginal, names(unlist(gaussian_model$estimate)))
  expect_identical(nrow(profiles$joint[[1]]), 9L)
  summaries <- summary(gaussian_model)
  expect_identical(profiles$intervals$label,
                   c(rownames(summaries$reg_coef), rownames(summaries$sp),
                     rownames(summaries$family_parameters), rownames(summaries$ranef)))
  inside <- with(profiles$intervals,
                 (is.na(profile_lower) | profile_lower <= estimate) &
                   (is.na(profile_upper) | estimate <= profile_upper))
  expect_true(all(inside))
  expect_null(profiles$settings$n_draws)
  printed <- capture.output(print(profiles))
  expect_match(printed[1], "Profile likelihood", fixed = TRUE)
  expect_match(printed[2], "The likelihood is exact.", fixed = TRUE)
  expect_false(any(grepl("Monte Carlo", printed)))
  expect_lte(max(nchar(printed)), 80)
  # The other marginal panels in a row above the corner plot of the pair.
  figure <- plot(profiles)
  expect_s3_class(figure, "patchwork")
  expect_length(figure, 2L)
  others <- setdiff(names(profiles$marginal), c("sigma2", "phi"))
  expect_length(figure[[1]], length(others))
  expect_identical(
    vapply(seq_along(others), function(i) figure[[1]][[i]]$labels$title, ""),
    unname(unlist(profiles$labels[others]))
  )
  expect_length(figure[[2]], 4L)
  expect_identical(figure[[2]][[3]]$labels$title, "Joint profile")
})

test_that("a Gaussian profile point maximises the likelihood over the rest", {
  skip_on_cran()
  problem <- make_gaussian_profile_problem(replicated_fit)
  # The likelihood maximised over all the free parameters, the coefficients
  # included, without generalised least squares.
  brute_force <- function(index, value) {
    negative <- function(free) {
      working <- problem$estimate
      working[-index] <- free
      working[index] <- value
      -problem$value(working)
    }
    best <- stats::optim(problem$estimate[-index], negative, method = "BFGS",
                         control = list(reltol = 1e-14, maxit = 1000))
    -stats::optim(best$par, negative,
                  control = list(reltol = 1e-14, maxit = 5000))$value
  }
  for (index in seq_along(problem$names)) {
    value <- problem$estimate[[index]] + problem$standard_errors[[index]]
    point <- maximise_profile(problem, index, value, problem$bank_estimate)
    expect_identical(point$status, "ok")
    expect_identical(unname(point$par[index]), value)
    expect_equal(problem$value(point$par), point$value, tolerance = 1e-10)
    # The optimiser stops within about 1e-4 log-likelihood units.
    expect_lt(abs(point$value - brute_force(index, value)), 1e-4)
  }
})

test_that("Gaussian profiles of fixed variances match refits", {
  problem <- make_gaussian_profile_problem(replicated_fit)
  measurement <- match("sigma2_me", problem$names)
  # A point of the profile away from the estimate, at which the other
  # parameters move.
  value <- problem$estimate[[measurement]] + 0.3
  point <- maximise_profile(problem, measurement, value,
                            problem$bank_estimate)
  refit <- glgpm(y ~ cov + gp(nugget = TRUE), data = replicated_data,
                 family = "gaussian", fixed_pars = list(sigma2_me = exp(value)),
                 messages = FALSE)
  expect_lt(abs(point$value - refit$log_lik), 1e-4)
  # The nugget is profiled as its variance, so a fixed point is a model with
  # the nugget fixed at that variance.
  nugget <- match("tau2", problem$names)
  expect_false("nu2" %in% problem$names)
  expect_equal(problem$estimate[["tau2"]],
               replicated_fit$estimate$nu2 + replicated_fit$estimate$sigma2,
               tolerance = 1e-12)
  value <- problem$estimate[[nugget]] + 1
  point <- maximise_profile(problem, nugget, value, problem$bank_estimate)
  refit <- glgpm(y ~ cov + gp(nugget = TRUE), data = replicated_data,
                 family = "gaussian", fixed_pars = list(tau2 = exp(value)),
                 messages = FALSE)
  expect_lt(abs(point$value - refit$log_lik), 1e-4)
})

test_that("the Wald interval of the nugget variance is that of summary()", {
  profiles <- profile(replicated_fit, parameters = "tau2", n_points = 5,
                      seed = 1, messages = FALSE)
  expect_identical(profiles$labels$tau2, "Variance of the nugget")
  nugget <- summary(replicated_fit)$sp["Variance of the nugget", ]
  expect_equal(unlist(profiles$intervals[c("estimate", "wald_lower",
                                           "wald_upper")]),
               nugget, tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("a joint Gaussian profile can fix every covariance parameter", {
  # The variances of the nugget and the measurement error are held at their
  # estimates, so that the spatial variance and scale are the covariance
  # parameters left.
  estimates <- coef(replicated_fit)
  fitted <- glgpm(y ~ cov + gp(nugget = TRUE), data = replicated_data,
                  family = "gaussian",
                  fixed_pars = list(sigma2_me = estimates$sigma2_me,
                                    tau2 = estimates$tau2),
                  messages = FALSE)
  profiles <- profile(fitted, parameters = "phi",
                      pairs = list(c("sigma2", "phi")), n_points = 5,
                      n_grid = 3, seed = 1, messages = FALSE)
  joint <- profiles$joint[[1]]
  expect_true(all(is.finite(joint$loglik)))
  expect_true(all(joint$deviance >= -1e-8))
})

test_that("Gaussian profiles on two cores equal those on one", {
  skip_on_os("windows")
  serial <- profile(replicated_fit, parameters = c("cov", "sigma2"),
                    pairs = list(c("sigma2", "phi")), n_points = 5,
                    n_grid = 3, seed = 1, messages = FALSE)
  parallel <- profile(replicated_fit, parameters = c("cov", "sigma2"),
                      pairs = list(c("sigma2", "phi")), n_points = 5,
                      n_grid = 3, cores = 2, seed = 1, messages = FALSE)
  expect_identical(parallel$marginal, serial$marginal)
  expect_identical(parallel$joint, serial$joint)
  expect_identical(parallel$intervals, serial$intervals)
})

test_that("a poorly identified variance has an open profile interval", {
  skip_on_cran()
  # The Galicia lead data cannot tell the measurement error variance from
  # zero, so the profile stays below the cut-off down to the lower bound,
  # while the upper end is refined to the crossing of the cut-off.
  data(galicia)
  fitted <- glgpm(log(lead) ~ gp(kappa = 1.5), data = galicia,
                  family = "gaussian", distance_units = "km",
                  messages = FALSE)
  profiles <- profile(fitted, parameters = "sigma2_me", seed = 1,
                      messages = FALSE)
  interval <- profiles$intervals
  expect_true(is.na(interval$profile_lower))
  expect_equal(interval$profile_upper, 0.0763, tolerance = 2e-3)
  marginal <- profiles$marginal$sigma2_me
  below <- marginal$value < log(interval$estimate)
  expect_lt(max(marginal$deviance[below]), stats::qchisq(0.95, 1))
  expect_lt(min(marginal$value), -15)
  cutoff <- stats::qchisq(0.95, 1)
  expect_lt(min(abs(marginal$deviance - cutoff)), 0.01)
})

test_that("the subtitle of a marginal panel has one line per value", {
  interval <- data.frame(estimate = 0.0883, profile_lower = 0.03023,
                         profile_upper = NA, wald_lower = 0.03513,
                         wald_upper = 0.2217)
  expect_identical(
    profile_interval_text(interval, 0.95),
    paste("Estimate 0.0883", "95% profile interval 0.0302 to open",
          "95% Wald interval 0.0351 to 0.222", sep = "\n")
  )
})

test_that("the printed intervals have 4 significant digits within 80 characters", {
  intervals <- data.frame(
    parameter = c("beta.(Intercept)", "sigma2", "phi", "sigma2_me"),
    label = c("(Intercept)", "Spatial process var.", "Spatial corr. scale (km)",
              "Measurement error var."),
    estimate = c(0.7074203, 0.1712705, 9.020853, 0.01546019),
    profile_lower = c(0.5460122, 0.09442121, 6.502491, NA),
    profile_upper = c(0.8844612, 0.2649031, 16.230801, 0.07629123),
    wald_lower = c(0.5527617, 0.1033336, 5.3842374, 0.0001947321),
    wald_upper = c(0.8621455, 0.2838713, 15.1136955, 1.2283812)
  )
  lines <- format_profile_table(intervals)
  expect_length(lines, 6L)
  expect_lte(max(nchar(lines)), 80)
  expect_match(lines[1], "^ +Profile interval +Wald interval$")
  expect_match(lines[2], "^ +Parameter Estimate +Lower +Upper +Lower +Upper$")
  expect_identical(strsplit(trimws(sub(".*\\)", "", lines[5])), " +")[[1]],
                   c("9.021", "6.502", "16.23", "5.384", "15.11"))
  expect_identical(strsplit(trimws(sub(".*var\\.", "", lines[6])), " +")[[1]],
                   c("0.01546", "NA", "0.07629", "0.0001947", "1.228"))
  # Each column is right-aligned.
  expect_identical(length(unique(nchar(lines[-1]))), 1L)
})
