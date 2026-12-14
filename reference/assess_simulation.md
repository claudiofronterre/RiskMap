# Assess Simulations

Evaluates models using joint data and surface simulations.

## Usage

``` r
assess_simulation(
  simulation,
  models,
  spatial_scale,
  target = identity,
  aggregate = NULL,
  weights = NULL,
  boundaries = NULL,
  label = NULL,
  objective = c("mse", "bias", "coverage", if (!is.null(breaks)) "classify", if
    (!is.null(thresholds)) "exceedance"),
  breaks = NULL,
  thresholds = NULL,
  probability_breaks = c(0, 0.5, 1),
  level = 0.95,
  parameter_uncertainty = FALSE,
  parameter_draws = 50L,
  control_mcmc = set_control_mcmc(),
  seed = NULL,
  messages = getOption("RiskMap.messages", TRUE)
)
```

## Arguments

- simulation:

  Output from
  [`simulate_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/simulate_glgpm.md)
  with both data and surface, from a generating model without grouped
  [`re()`](https://claudiofronterre.github.io/RiskMap/reference/re.md)
  effects. The generating model can have any link.

- models:

  A named list of fitted models returned by
  [`glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/glgpm.md)
  or model specifications returned by
  [`specify_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/specify_glgpm.md).
  Each object defines a candidate model specification and is refitted to
  every simulated dataset; its estimated parameter values are not
  reused. Parameters that a fit holds with `fixed_pars` stay held in its
  refits, as does the size `theta` of a negative binomial specification.
  The response of a candidate must be a plain column name, and its other
  columns can have any name. When the models are classified, none can be
  called `"Class"`.

- spatial_scale:

  The scale(s) at which predictions are assessed: `"location"`, the
  locations of the prediction grid, `"area"`, or `c("location", "area")`
  to compute both from a single fit-and-predict pass over the
  simulations.

- target:

  A function that converts a numeric matrix of means to a numeric matrix
  of the scientific target, with the same dimensions. The mean is the
  probability for a binomial model, the mean per unit exposure for a
  Poisson model and the value itself for a Gaussian model. The default,
  [`identity()`](https://rdrr.io/r/base/identity.html), scores the mean
  itself, such as prevalence. Other targets are functions of the mean,
  such as [`qlogis()`](https://rdrr.io/r/stats/Logistic.html) to score
  prevalence on the logit scale, or `function(mu) pnorm((-2 - mu) / sd)`
  for the proportion of children stunted from a Gaussian model of
  height-for-age z-scores with residual standard deviation `sd`. See
  Details.

- aggregate:

  How the targets at the locations within an area are combined into the
  target of the area, as in
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md):
  one of `"mean"`, `"median"`, `"sum"`, `"min"` and `"max"`, or a
  function that receives a location-by-draw matrix and the location
  weights and returns one number for each draw. Required only when
  `spatial_scale` includes `"area"`.

- weights:

  `NULL` for locations weighted only by their coverage of the area, or
  the name of a numeric column of the prediction grid of `simulation`
  with non-negative weights of the locations, such as their population,
  as `weights` of
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).
  Used only when `spatial_scale` includes `"area"`, and an error with
  `aggregate = "min"` or `"max"`, which they don't affect.

- boundaries:

  An `sf` object containing only POLYGON or MULTIPOLYGON geometries that
  don't overlap, required if `spatial_scale` includes `"area"`.

- label:

  The name of the column of `boundaries` that holds distinct names of
  the areas. If `NULL`, the areas are named `"reg1"`, `"reg2"` and so
  on, in a column `"region"`.

- objective:

  The measures of predictive performance, one or more of `"mse"`, the
  mean squared error of the predictive mean, `"bias"`, its mean error,
  `"coverage"`, the share of true values within the prediction intervals
  at `level` and the mean width of those intervals, `"classify"`, the
  classification into the classes of `breaks`, and `"exceedance"`, the
  decisions on exceeding each of `thresholds` taken from the exceedance
  probability, with its Brier score. By default every measure that the
  other arguments allow, so the classification only when `breaks` are
  given and the decisions only when `thresholds` are given.

- breaks:

  A numeric vector of at least three finite, increasing class boundaries
  for classification, as in
  [`plot_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/plot_prediction.md).
  A class includes its upper boundary, the lowest class also includes
  the first boundary, and values beyond the boundaries belong to the end
  classes, so every value has a class. Required if `objective` includes
  `"classify"`, which it does by default when `breaks` are given, and an
  error otherwise.

- thresholds:

  One or more values of the target, each assessed on its own by
  `"exceedance"`, which they make part of the default `objective`. An
  error if given when `objective` doesn't include `"exceedance"`.

- probability_breaks:

  The classes of the exceedance probability that give the decisions, at
  least three strictly increasing probabilities from 0 to 1. A class
  includes its upper boundary and the lowest class also 0. The default,
  `c(0, 0.5, 1)`, decides for the more probable side of the threshold,
  and `c(0, 0.2, 0.8, 1)` leaves the units with a probability between
  0.2 and 0.8 undecided. Used only when `objective` includes
  `"exceedance"`, and an error if given otherwise.

- level:

  Number strictly between zero and one giving the probability covered by
  the prediction intervals, as in
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).
  Used only when `objective` includes `"coverage"`, and an error if
  given otherwise.

- parameter_uncertainty:

  `FALSE` (the default) for predictions at the estimated parameters of
  each refit, `TRUE` for predictions that also reflect the uncertainty
  of the estimates of every model, as in
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md),
  or a logical vector named by some of the models, for those models
  only. See Details.

- parameter_draws:

  Positive integer giving the number of parameter values drawn for each
  refit of a model with parameter uncertainty, as in
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).
  Default 50. Used only when `parameter_uncertainty` is `TRUE` for a
  model, and an error if given otherwise.

- control_mcmc:

  A control object for MCMC sampling, created with
  [`set_control_mcmc()`](https://claudiofronterre.github.io/RiskMap/reference/set_control_mcmc.md).
  Default is
  [`set_control_mcmc()`](https://claudiofronterre.github.io/RiskMap/reference/set_control_mcmc.md).

- seed:

  Optional non-negative integer that makes the assessment reproducible;
  see Details. The caller's random number state is restored on exit.
  When `NULL` (the default), the seeds of the simulations are drawn from
  the session's random number generator.

- messages:

  Logical, whether to report on the assessment, with a progress bar as
  described in
  [riskmap_progress](https://claudiofronterre.github.io/RiskMap/reference/riskmap_progress.md).
  Defaults to the option `RiskMap.messages`, or `TRUE` if it is not set.

## Value

A list of class `RiskMap_assess_simulation`:

- objective:

  One element per requested `spatial_scale` (`"location"` and/or
  `"area"`). Each holds, for the measures of `objective`, the matrices
  `mse`, `bias`, `coverage` and `width`, with one row per model and one
  column per simulation, `classify`, with, for each model, the
  classification metrics of each simulation and `counts`, an array of
  the counts of the true and predicted classes by simulation, and
  `exceedance`, with, for each threshold, `counts`, an array of the
  counts of the units by model, true side of the threshold, decided
  class and simulation, and `brier`, the Brier scores of each model and
  simulation.

- fits:

  A data frame with one row per model and simulation, giving the
  `status` of the fit (`"ok"` or `"failed"`), the error `message` of a
  failed fit and any `warnings`. A fit with a warning, such as one that
  found no maximum of the likelihood, is `"ok"` and has results.

- estimates:

  A list with, for each model, a matrix of the parameter estimates, one
  row per simulation.

- n_sim, spatial_scale:

  The number of simulations and the spatial scales assessed.

- n_units:

  The number of locations and of areas assessed, named by spatial scale.

- level:

  The level of the prediction intervals, when `objective` includes
  `"coverage"`.

- weights:

  The name of the column of weights, when given.

- probability_breaks:

  The classes of the exceedance probability, with `"exceedance"`.

- areas:

  When areas are assessed, a data frame with one row per model,
  simulation with a result and area, giving the `area` (its `label`),
  its true target (`truth`), the predictive mean, and, with
  `"coverage"`, the limits `lower` and `upper` of the prediction
  interval and, with `"classify"`, the classes `true_class` and
  `predicted_class`.

- parameter_uncertainty:

  A logical vector named by the models, `TRUE` for those that predict
  with the uncertainty of their parameters.

- parameter_draws:

  The number of parameter values drawn, when a model predicts with
  parameter uncertainty.

- area_decisions:

  When areas are assessed with `"exceedance"`, a data frame with one row
  per model, simulation with a result, area and threshold, giving the
  `exceedance` probability, whether the truth is `above` the threshold
  and the `decided` class of the probability.

## Details

Every model is scored on the scale of the mean, each through its own
inverse link, so the links of the generating model and of the candidates
need not agree. The true target at each grid location is `target()`
applied to the simulated mean, which is the generating model's inverse
link of the simulated linear predictor. That linear predictor includes
the covariates, any offset and, when the generating model has one, the
realised nugget. Each candidate is refitted to every simulated dataset,
its predictive draws of the linear predictor are mapped to the mean
through the inverse link of the refitted model, and `target()` is then
applied to those draws. A probit candidate on simulations from a logit
model is thus scored on the same prevalence as the truth. Candidates
predict with their own covariates and offset, and those with a nugget
include it in their predictions when the generating model has one. At a
prediction location that is also a sampled location, the true nugget is
the one of the data, so the prediction is of the spatial effect and that
nugget given the data. At any other location the nugget is a new one, as
in
[`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md),
and when areas are assessed the locations with the same coordinates
share it. Binomial, Poisson and negative binomial candidates are
refitted with the denominators or exposures of the generating model,
whatever their own.

The measures are computed for each simulation and model over the
locations or areas assessed. The mean squared error and the bias average
the squared and the plain differences between the predictive mean and
the true target. The coverage is the share of true targets within their
equal-tailed prediction intervals, which are computed from the
predictive draws as in
[`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md),
and the width is the mean width of those intervals. A bias near zero can
hide errors of opposite sign, and intervals that are too wide also
cover, so bias goes with the mean squared error and coverage with width.
[summary()](https://claudiofronterre.github.io/RiskMap/reference/summary.RiskMap_assess_simulation.md)
averages each measure over the simulations.

For the decisions on exceeding a threshold \\t\\, the exceedance
probability of a unit is the share of its predictive draws above \\t\\,
and the decision is the class of that probability in
`probability_breaks`. Each simulation keeps the counts of the units by
their true side of \\t\\ and their decision, and the Brier score, the
mean squared difference between the exceedance probability and 1 for a
unit truly above or 0 for one below, which scores the probabilities
without any cut-off.

For classification, the true class of a location or area is the class of
its true target, and the predicted class is the most probable one, which
holds the largest share of the predictive draws, with ties going to the
lowest class. `breaks` divide the truth and the draws in the same way.

The target receives the mean rather than the linear predictor, which is
what the `transform` argument of
[`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md)
receives, because models with different links share no linear-predictor
scale. Every link is monotone, so a target defined on the linear
predictor of a given link can be written as a function of the mean, as
[`qlogis()`](https://rdrr.io/r/stats/Logistic.html) gives the logit
scale.

The target of an area is `aggregate` applied to the targets at the grid
locations within it, which are assigned and weighted as in
[`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md)
with `boundaries`. A cell of a grid from
[`create_grid()`](https://claudiofronterre.github.io/RiskMap/reference/create_grid.md)
counts in each area by the fraction of the cell within it, and another
location counts whole in the area that contains it. With `weights`,
these fractions are multiplied by the weights of the locations, so that
for `aggregate = "mean"` the target of an area \\A\\ is \$\$T(A) =
\frac{\sum_i w_i c\_{iA} T(x_i)}{\sum_i w_i c\_{iA}},\$\$ where \\w_i\\
is the weight of location \\x_i\\ and \\c\_{iA}\\ the fraction of its
cell within \\A\\. The true target and the predictive draws of an area
are aggregated with the same weights. Areas without grid locations are
left out of the area-level assessment, with a warning, and so are those
whose locations have a total weight of zero when `aggregate` is
`"mean"`, `"median"` or `"sum"`. Predictive draws are joint within each
area, which is all that area-level targets need, and areas that share a
location are drawn jointly. The cells of a grid from
[`create_grid()`](https://claudiofronterre.github.io/RiskMap/reference/create_grid.md)
that cross the boundaries between neighbouring areas join them, so that
the areas of a country are usually drawn jointly over all their cells,
whose covariance matrix then sets the memory and time of each
prediction, as in
[`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).

With parameter uncertainty, the predictions of each refit are made as in
[`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md)
with `parameter_uncertainty = TRUE`. `parameter_draws` values of the
parameters are drawn from the approximate sampling distribution of the
estimate, the predictive draws are made at each value as at the
estimate, and they are pooled, with `control_mcmc` setting their total
number. A refit whose estimates have no usable covariance matrix fails,
and its results are missing. To compare plug-in predictions with
predictions that propagate the uncertainty of the same model, give the
model twice under two names, with `parameter_uncertainty` naming one of
them. The two share the data and the seed of each simulation, so their
refits are identical and the comparison is paired.

Each simulation has its own seed, derived from `seed` or, without one,
from the current random number generator state, and shared by all models
so that their fits and predictions use common random numbers. A fit or
prediction that fails does not stop the assessment: its results are
missing, and the failure is recorded in `fits` and reported in a
warning, as are warnings from the fits.

## See also

The methods for the result are
[print()](https://claudiofronterre.github.io/RiskMap/reference/print.RiskMap_assess_simulation.md)
and
[summary()](https://claudiofronterre.github.io/RiskMap/reference/summary.RiskMap_assess_simulation.md).
[`specify_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/specify_glgpm.md)
and
[`simulate_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/simulate_glgpm.md)
make the simulations.
[assessment](https://claudiofronterre.github.io/RiskMap/reference/assessment.md)
says which function answers which question about a model.

## Examples

``` r
library(sf)
#> Linking to GEOS 3.14.1, GDAL 3.12.2, PROJ 9.7.1; sf_use_s2() is TRUE
data(italy_sim)
italy_subset <- italy_sim[1:30, ]
italy_grid <- italy_subset[!duplicated(st_coordinates(italy_subset)), ]
model <- specify_glgpm(
  y ~ pop_dens + gp(), italy_subset, family = "gaussian",
  parameters = list(beta = c(1, 0.001), sigma2 = 1, phi = 20,
                    sigma2_me = 0.1)
)
simulations <- simulate_glgpm(
  model, nsim = 1, what = c("data", "surface"),
  prediction_grid = italy_grid, seed = 1
)
boundary <- st_sf(
  region = "study_area",
  geometry = st_convex_hull(st_union(italy_grid))
)
assessment <- assess_simulation(
  simulations,
  models = list(candidate = model),
  spatial_scale = c("location", "area"),
  aggregate = "mean",
  boundaries = boundary,
  messages = FALSE
)
```
