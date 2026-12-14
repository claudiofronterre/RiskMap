# Pooled outcomes of groups of test observations, for
# assess_prediction(pool = TRUE), and the predictive intervals of the outcomes
# that plot_cross_validation(type = "interval") draws.

##' The probabilities of the stored predictive quantiles, named after the
##' columns of the `predictions` of a cross-validation
##' @noRd
interval_probabilities <- function() {
  c(lower_90 = 0.05, lower_50 = 0.25, median = 0.5, upper_50 = 0.75,
    upper_90 = 0.95)
}

##' Score the pooled outcomes of the groups of a test set
##'
##' The outcome of a group is the mean of its observations for a Gaussian
##' model, the number of positives over the number tested for a binomial one,
##' and the total count for a Poisson or negative binomial one. Its predictive
##' distribution comes from the joint draws of the test set. For a Gaussian
##' model it is normal with the mean and standard deviation of the draws of
##' the mean of the group's outcomes, as for one observation
##' (`score_gaussian()`). For counts it is the distribution of the pooled count
##' given each joint draw of the means, averaged over the draws
##' (`pooled_count_distribution()`).
##' @param y,units_m The observations of the test set and their denominators.
##' @param outcomes For a Gaussian model, joint draws of the observations, and
##'   for counts, of their means, with an observation in each row.
##' @param link The joint draws of the linear predictor, for the weights of the
##'   observations in the reference of a correct model.
##' @param groups The group of each observation, a factor.
##' @param inverse_link The inverse link of the model.
##' @return A list with the `scores`, the `predictive` distributions of the
##'   pooled outcomes and the `pool` they come from, for
##'   `calibration_reference()`, and the `predictions` of the outcomes.
##' @noRd
score_pooled_test_set <- function(y, units_m, outcomes, link, groups,
                                  inverse_link, parameters, traits) {
  pooled <- droplevels(groups)
  members <- split(seq_along(y), pooled)
  pool <- list(groups = names(members), members = members,
               weights = pooled_weights(members, units_m, link, inverse_link,
                                        traits))
  if (!traits$discrete) {
    draws <- do.call(rbind, lapply(members, function(rows) {
      colMeans(outcomes[rows, , drop = FALSE])
    }))
    observed <- vapply(members, function(rows) mean(y[rows]), numeric(1))
    scored <- score_gaussian(observed, draws)
    scored$predictive$pool <- pool
    scored$predictions <- gaussian_predictions(observed, scored$predictive)
    return(scored)
  }
  check_count_means(outcomes, units_m, traits)
  totals <- vapply(members, function(rows) sum(y[rows]), numeric(1))
  distributions <- lapply(seq_along(members), function(k) {
    rows <- members[[k]]
    pooled_count_distribution(totals[k], units_m[rows],
                              outcomes[rows, , drop = FALSE], parameters,
                              traits)
  })
  # A binomial outcome is the share of positives, so its scores are those of
  # the count divided by the number tested.
  scale <- if (traits$whole_denominator) {
    vapply(members, function(rows) sum(units_m[rows]), numeric(1))
  } else {
    rep(1, length(members))
  }
  value <- function(f) vapply(seq_along(members), f, numeric(1))
  crps <- value(function(k) count_crps(totals[k], distributions[[k]])) / scale
  expected <- value(function(k) count_expected_crps(distributions[[k]])) /
    scale
  below <- value(function(k) {
    count_distribution_at(distributions[[k]], totals[k] - 1)
  })
  at <- value(function(k) count_distribution_at(distributions[[k]], totals[k]))
  # The expected count of a record is its denominator times its mean.
  means <- value(function(k) {
    rows <- members[[k]]
    mean(colSums(units_m[rows] * outcomes[rows, , drop = FALSE]))
  }) / scale
  list(scores = data.frame(CRPS = crps, SCRPS = scaled_crps(crps, expected),
                           pit_lower = below, pit_upper = at),
       predictive = list(distributions = distributions, pool = pool),
       predictions = count_predictions(totals / scale, means, distributions,
                                       scale))
}

##' The weights of the observations of each group in the reference of a
##' correct model
##'
##' The working model of the reference (`working_model()`) has a Gaussian
##' observation of the linear predictor for each record, as informative about
##' it as the record is. The pooled outcome of a group is about a weighted sum
##' of these, with the derivative of the expected outcome of each record with
##' respect to its linear predictor as its weight, the number of trials times
##' p (1 - p) for a binomial record with the logit link, for example. It is
##' averaged over the joint draws. A Gaussian outcome is the mean of the
##' observations, with equal weights.
##' @param members The positions of the observations of each group.
##' @return A list with the weights of the observations of each group, which
##'   add up to 1.
##' @noRd
pooled_weights <- function(members, units_m, link, inverse_link, traits) {
  lapply(members, function(rows) {
    if (!traits$discrete) return(rep(1 / length(rows), length(rows)))
    eta <- link[rows, , drop = FALSE]
    step <- 1e-5 * pmax(1, abs(eta))
    slope <- (inverse_link(eta + step) - inverse_link(eta - step)) / (2 * step)
    dim(slope) <- dim(eta)
    weights <- units_m[rows] * rowMeans(slope)
    # A group of records whose means hardly move with the linear predictor
    # weighs them equally.
    if (!is.finite(sum(weights)) || !sum(weights) > 0) {
      return(rep(1 / length(rows), length(rows)))
    }
    weights / sum(weights)
  })
}

##' The predictive distribution of a pooled count, averaged over the draws
##'
##' Given a joint draw of the means of the observations of a group, their
##' counts are independent and the pooled count is their sum. Its distribution
##' is that of a Poisson count with the total expected count for the Poisson
##' family, which `count_distribution()` gives. For the binomial and negative
##' binomial families it is found from the product of the probability
##' generating functions of the counts on the unit circle, inverted by a
##' discrete Fourier transform (`pooled_count_probabilities()`). The
##' distributions of the draws are then averaged.
##' @param y The observed pooled count.
##' @param units_m The denominators of the observations of the group.
##' @param means The draws of the mean of the inverse link of the
##'   observations, a matrix with a row for each.
##' @return A distribution as `count_distribution()` gives it, with a count for
##'   every count that the draws can give, and y - 1 and y.
##' @noRd
pooled_count_distribution <- function(y, units_m, means, parameters, traits) {
  # Counts without trials or a parameter of their own are Poisson counts,
  # whose sum is a Poisson count.
  if (!traits$whole_denominator && !length(traits$parameters)) {
    totals <- colSums(means * units_m)
    return(count_distribution(y, 1, totals, parameters, traits))
  }
  # The power of a binomial factor must be whole, as for count_distribution().
  if (traits$whole_denominator && any(units_m != round(units_m))) {
    riskmap_abort("The denominators of the family must be whole numbers to score its counts.")
  }
  pooled <- pooled_count_probabilities(units_m, means, parameters, traits)
  counts <- pooled$first + seq_along(pooled$probabilities) - 1
  # The last count has every probability, so that a count beyond the window,
  # such as the number of trials, has F = 1 exactly, as for one observation.
  cumulative <- pmin(cumsum(pooled$probabilities), 1)
  cumulative[length(cumulative)] <- 1
  at <- function(count) {
    position <- count - pooled$first + 1
    ifelse(position < 1, 0,
           cumulative[pmin(pmax(position, 1), length(cumulative))])
  }
  counts <- sort(unique(c(-1, y - 1, y, pooled$first - 1, counts)))
  list(counts = counts, values = cummax(c(0, at(counts[-1]))))
}

##' The probabilities of a pooled binomial or negative binomial count
##'
##' Averaged over the draws of the means. For each draw, the probability
##' generating function of the pooled count, the product of those of the
##' counts, is computed at the L-th roots of unity, and its discrete Fourier
##' transform gives the probability of each count modulo L. L is at least the
##' width of a window of counts outside which the draw has a probability below
##' `tolerance` (`pooled_count_windows()`), so each count of the window has its
##' own probability. The binomial factor is (1 - p + p z)^n, whose power is
##' whole, and the negative binomial one is (1 + mu (1 - z) / theta) ^ (-theta),
##' whose base has a positive real part on the circle, so the principal power
##' is the right one and both are exact. The function at the conjugate of a
##' root is the conjugate of its value there, so half of the roots are enough.
##' Probabilities are exact to about 10^-13, and the negative ones that
##' rounding gives are set to zero.
##' @param units_m,means As in `pooled_count_distribution()`.
##' @param tolerance The probability left outside the window of each draw.
##' @return A list with the probabilities of the counts from `first` on.
##' @noRd
pooled_count_probabilities <- function(units_m, means, parameters, traits,
                                       tolerance = 1e-12) {
  n_draws <- ncol(means)
  window <- pooled_count_windows(units_m, means, parameters, traits, tolerance)
  lowest <- window$lowest
  width <- max(window$highest - lowest) + 1
  if (!is.finite(width) || width > pooled_count_width_limit()) {
    riskmap_abort("The pooled counts of a group of test observations are spread over too many counts to be scored.")
  }
  size <- stats::nextn(max(width, 4), 2L)
  half <- size %/% 2L + 1L
  roots <- exp(2i * pi * (seq_len(half) - 1) / size)
  binomial <- traits$whole_denominator
  theta <- if (!binomial) family_size(parameters)
  first <- min(lowest)
  total <- numeric(max(lowest) - first + size)
  per_block <- max(1L, floor(2^21 / half))
  blocks <- split(seq_len(n_draws), (seq_len(n_draws) - 1L) %/% per_block)
  for (draws in blocks) {
    progress_spin()
    generating <- 1
    for (i in seq_along(units_m)) {
      mean <- rep(means[i, draws], each = half)
      generating <- generating * if (binomial) {
        (1 - mean + mean * roots)^units_m[i]
      } else {
        (1 + units_m[i] * mean / theta * (1 - roots))^(-theta)
      }
    }
    dim(generating) <- c(half, length(draws))
    whole <- rbind(generating, Conj(generating[(size %/% 2L):2L, ,
                                               drop = FALSE]))
    probabilities <- Re(stats::mvfft(whole)) / size
    for (k in seq_along(draws)) {
      start <- lowest[draws[k]]
      # The probabilities of the counts from `start`, which are those modulo
      # the size.
      order <- (start + seq_len(size) - 1) %% size + 1
      into <- start - first + seq_len(size)
      total[into] <- total[into] + probabilities[order, k]
    }
  }
  total <- pmax(total, 0)
  # Rounding leaves tiny values beyond the number of trials of a binomial
  # count, where its probability is zero.
  if (binomial) total[first + seq_along(total) - 1 > sum(units_m)] <- 0
  kept <- range(which(total > 0))
  list(first = first + kept[1L] - 1,
       probabilities = total[kept[1L]:kept[2L]] / sum(total))
}

##' The windows of counts of a pooled count, one for each draw
##'
##' Chernoff bounds from the cumulant generating function K of the pooled
##' count of each draw, P(S >= t) <= exp(K(s) - s t) and P(S <= t) <= exp(K(-s)
##' + s t) for s > 0, which hold at any such s. The best of a grid of values of
##' s gives each end, with half of `tolerance` beyond it. For a negative
##' binomial count, K is finite below log(1 + theta / mu) for the largest
##' expected count mu, and the grid of the upper end is below it.
##' @return A list with the `lowest` and `highest` count of each draw.
##' @noRd
pooled_count_windows <- function(units_m, means, parameters, traits,
                                 tolerance) {
  binomial <- traits$whole_denominator
  theta <- if (!binomial) family_size(parameters)
  # K at s for each draw, with s a number or a value for each draw.
  cumulant <- function(s) {
    s <- rep(s, each = nrow(means), length.out = length(means))
    terms <- if (binomial) {
      # log(1 - p + p e^s), also at p = 0 and p = 1.
      units_m * log_add_exp(log1p(-means), log(means) + s)
    } else {
      -theta * log1p(-units_m * means * expm1(s) / theta)
    }
    colSums(matrix(terms, nrow(means)))
  }
  bound <- log(2 / tolerance)
  steps <- 2^seq(-12, 6, by = 0.5)
  lower <- vapply(steps, function(s) (-bound - cumulant(-s)) / s,
                  numeric(ncol(means)))
  lowest <- pmax(0, floor(apply(matrix(lower, ncol(means)), 1L, max)))
  if (binomial) {
    upper <- vapply(steps, function(s) (cumulant(s) + bound) / s,
                    numeric(ncol(means)))
    highest <- pmin(sum(units_m),
                    ceiling(apply(matrix(upper, ncol(means)), 1L, min)))
  } else {
    # The grid is finite where every expected count is zero.
    largest <- apply(units_m * means, 2L, max)
    limit <- pmin(log1p(theta / largest), 64)
    shares <- c(2^seq(-10, -1.5, by = 0.5), 1 - 2^seq(-14, -1, by = 0.25))
    upper <- vapply(shares, function(share) {
      s <- share * limit
      (cumulant(s) + bound) / s
    }, numeric(ncol(means)))
    highest <- ceiling(apply(matrix(upper, ncol(means)), 1L, min))
  }
  list(lowest = lowest, highest = pmax(highest, lowest))
}

##' log(exp(a) + exp(b)), without overflow, and with one of them -Inf
##' @noRd
log_add_exp <- function(a, b) {
  pmax(a, b) + log1p(exp(-abs(a - b)))
}

##' The widest window of counts of a pooled count, beyond which it can't be
##' scored
##' @noRd
pooled_count_width_limit <- function() 2^22

##' The predictive quantiles of Gaussian outcomes, with their observed values
##' @param predictive The `mean` and `sd` of the normal predictive
##'   distributions (`score_gaussian()`).
##' @return A data frame with the `observed` values, the predictive `mean` and
##'   a column for each of `interval_probabilities()`.
##' @noRd
gaussian_predictions <- function(observed, predictive) {
  probabilities <- interval_probabilities()
  quantiles <- vapply(probabilities, function(p) {
    stats::qnorm(p, predictive$mean, predictive$sd)
  }, numeric(length(observed)))
  quantiles <- matrix(quantiles, length(observed),
                      dimnames = list(NULL, names(probabilities)))
  data.frame(observed = unname(observed), mean = unname(predictive$mean),
             quantiles)
}

##' The predictive quantiles of counts, with their observed values
##'
##' On the scale of the outcome, the count divided by `scale`.
##' @param observed,means The observed outcomes and their predictive means.
##' @param distributions The predictive distributions of the counts.
##' @noRd
count_predictions <- function(observed, means, distributions, scale) {
  probabilities <- interval_probabilities()
  quantiles <- t(vapply(seq_along(distributions), function(k) {
    count_quantile(distributions[[k]], probabilities) / scale[k]
  }, numeric(length(probabilities))))
  quantiles <- matrix(quantiles, length(distributions),
                      dimnames = list(NULL, names(probabilities)))
  data.frame(observed = unname(observed), mean = unname(means), quantiles)
}

##' The predictions of the observations of a test set, with their observed
##' values
##'
##' Binomial observations are given as the share of positives, and the others
##' on the scale of the response.
##' @param scored The result of `score_gaussian()` or `score_counts()`.
##' @param y,units_m,means As in `score_counts()`, or the joint draws of the
##'   observations of a Gaussian model as `means`.
##' @noRd
observation_predictions <- function(scored, y, units_m, means, traits) {
  if (!traits$discrete) {
    return(gaussian_predictions(y, scored$predictive))
  }
  scale <- if (traits$whole_denominator) units_m else rep(1, length(y))
  count_predictions(y / scale, rowMeans(units_m * means) / scale,
                    scored$predictive$distributions, scale)
}
