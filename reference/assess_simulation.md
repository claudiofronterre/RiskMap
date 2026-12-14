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
  boundaries = NULL,
  label = NULL,
  objective = c("mse", "bias", "coverage", if (!is.null(breaks)) "classify"),
  breaks = NULL,
  level = 0.95,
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
  weights and returns one number for each draw. Locations have equal
  weights. Required only when `spatial_scale` includes `"area"`.

- boundaries:

  An `sf` object containing only POLYGON or MULTIPOLYGON geometries,
  required if `spatial_scale` includes `"area"`.

- label:

  The name of the column of `boundaries` that holds distinct names of
  the areas. If `NULL`, the areas are named `"reg1"`, `"reg2"` and so
  on, in a column `"region"`.

- objective:

  The measures of predictive performance, one or more of `"mse"`, the
  mean squared error of the predictive mean, `"bias"`, its mean error,
  `"coverage"`, the share of true values within the prediction intervals
  at `level` and the mean width of those intervals, and `"classify"`,
  the classification into the classes of `breaks`. By default every
  measure that the other arguments allow, so the classification only
  when `breaks` are given.

- breaks:

  A numeric vector of at least three finite, increasing class boundaries
  for classification, as in
  [`plot_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/plot_prediction.md).
  A class includes its upper boundary, the lowest class also includes
  the first boundary, and values beyond the boundaries belong to the end
  classes, so every value has a class. Required if `objective` includes
  `"classify"`, which it does by default when `breaks` are given, and an
  error otherwise.

- level:

  Number strictly between zero and one giving the probability covered by
  the prediction intervals, as in
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).
  Used only when `objective` includes `"coverage"`, and an error if
  given otherwise.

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
  column per simulation, and `classify`, the classification metrics of
  each model and simulation.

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
locations that fall within it, with equal weight, unlike the exact
fractional coverage used by
[`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md)
with `boundaries`. Areas without grid locations are left out of the
area-level assessment, with a warning. Predictive draws are joint within
each area, which is all that area-level targets need.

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
