# Changelog

## RiskMap 2.0.0

RiskMap 2.0.0 is a redesign of the package. Almost every function of
1.0.0 was renamed, merged or removed, and no name of 1.0.0 remains as a
stub, so code written for 1.0.0 needs changing. The table gives the
replacement of each function of 1.0.0, and the main changes follow. The
full record of changes is in
[`notes/changes-2.0.md`](https://github.com/claudiofronterre/RiskMap/blob/main/notes/changes-2.0.md)
in the source repository.

### Functions of 1.0.0 and their replacements

| 1.0.0 | 2.0.0 |
|----|----|
| `glgpm(den, crs, convert_to_crs, scale_to_km, par0, S_samples, fix_var_me)` | `glgpm(denominator, distance_crs, distance_units)`. `fixed_pars` replaces `par0` and `fix_var_me`, `start_pars` takes any parameters by name, and `S_samples` is gone |
| `gp(nugget = 0)` | `gp(nugget = FALSE)`, or `TRUE` for a nugget, which `fixed_pars = list(tau2 = )` can hold |
| `set_control_sim()` | `set_control_mcmc(n_draws, burnin, thin, h, c1_h, c2_h)` for sampling and [`set_control_mcml()`](https://claudiofronterre.github.io/RiskMap/reference/set_control_mcml.md) for fitting |
| `summary(fit, conf_level)` | `summary(fit, level)` |
| [`to_table()`](https://claudiofronterre.github.io/RiskMap/reference/to_table.md) | [`to_table()`](https://claudiofronterre.github.io/RiskMap/reference/to_table.md), which returns a `knitr_kable` table instead of an `xtable` |
| `pred_over_grid()`, `pred_target_grid()`, `update_predictors()` | [`predict()`](https://rdrr.io/r/stats/predict.html), with every predictor in `newdata` |
| `pred_target_shp()` | `predict(boundaries, aggregate)` |
| [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of `pred_target_grid()` and `pred_target_shp()` results | [`plot_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/plot_prediction.md), or [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a [`predict()`](https://rdrr.io/r/stats/predict.html) result |
| `assess_pp()` | [`create_test_sets()`](https://claudiofronterre.github.io/RiskMap/reference/create_test_sets.md) for the test sets, and [`assess_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/assess_prediction.md), which takes `models`, `test_sets`, `refit` and `control_mcmc`. Every metric is computed |
| `plot_score()`, `plot_AnPIT()` | [`plot_cross_validation()`](https://claudiofronterre.github.io/RiskMap/reference/plot_cross_validation.md), or [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an [`assess_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/assess_prediction.md) result |
| `assess_sim()` | [`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md), which takes `simulation`, `target`, `aggregate`, `boundaries`, `label`, `objective` and `breaks` for `obj_sim`, `f_grid_target`, `f_area_target`, `shp`, `col_names`, `pred_objective` and `categories`, and `spatial_scale = "location"` for `"grid"` |
| [`summary()`](https://rdrr.io/r/base/summary.html) of `assess_pp()` and `assess_sim()` results | [`summary()`](https://rdrr.io/r/base/summary.html) of [`assess_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/assess_prediction.md) and [`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md) results |
| `glgpm_sim()`, `surf_sim()` | [`simulate_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/simulate_glgpm.md), with [`specify_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/specify_glgpm.md) for a model given by its parameters and `what = "surface"` for surfaces |
| `plot_sim_surf()` | [`plot_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/plot_simulation.md), or [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a [`simulate_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/simulate_glgpm.md) result |
| `s_variogram()`, `plot_s_variogram()` | [`variogram()`](https://claudiofronterre.github.io/RiskMap/reference/variogram.md) and [`plot_variogram()`](https://claudiofronterre.github.io/RiskMap/reference/plot_variogram.md), with `breaks` for `bins`, `n_permutations` for `n_permutation`, and `distance_crs` and `distance_units` for `convert_to_utm` and `scale_to_km` |
| `dist_summaries()` | [`summarise_distance()`](https://claudiofronterre.github.io/RiskMap/reference/summarise_distance.md), with `distance_crs` and `distance_units` |
| `propose_utm()` | [`propose_crs()`](https://claudiofronterre.github.io/RiskMap/reference/propose_crs.md), which chooses the CRS by its distortion of distances |
| `convex_hull_sf()` | [`create_convex_hull()`](https://claudiofronterre.github.io/RiskMap/reference/create_convex_hull.md) |
| `create_grid(shp, spat_res, grid_crs)` | `create_grid(boundaries, spacing, distance_crs)` |
| `check_mcmc()` | [`plot_mcmc()`](https://claudiofronterre.github.io/RiskMap/reference/plot_mcmc.md), with `locations` for `component`, and [`summarise_mcmc()`](https://claudiofronterre.github.io/RiskMap/reference/summarise_mcmc.md) |
| `matern_cor()` | [`matern_correlation()`](https://claudiofronterre.github.io/RiskMap/reference/matern_correlation.md) |
| `dast()`, `plot_mda()` | Removed. Models of mass drug administration move to a separate package |
| `Laplace_sampling_MCMC()`, `maxim.integrand()`, `matern.grad.phi()`, `matern.hessian.phi()`, `compute_ID_coords()` | Removed. Their work is internal |

### Main changes

#### Fitting

- [`glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/glgpm.md)
  fits Gaussian, binomial, Poisson and negative binomial models with a
  spatial Gaussian process,
  [`gp()`](https://claudiofronterre.github.io/RiskMap/reference/gp.md),
  and random effects,
  [`re()`](https://claudiofronterre.github.io/RiskMap/reference/re.md),
  and takes any link. Binomial, Poisson and negative binomial models are
  fitted by certified Monte Carlo maximum likelihood, which enlarges its
  samples until the Monte Carlo error of the estimates is small and
  reports a bound on that error. In binomial and Poisson fits, household
  effects whose children differ in covariates are integrated out, which
  makes such fits much faster.
- When the repeated Newton correction of a certified Monte Carlo maximum
  likelihood estimate stops short of its maximum by more than the
  certificate tolerates, the fit keeps the estimate it fitted, which is
  not certified, and its next stage starts from that estimate with more
  draws.
- Every parameter has one name, the same in `start_pars`, `fixed_pars`,
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`profile()`](https://rdrr.io/r/stats/profile.html) and
  [`parametric_bootstrap()`](https://claudiofronterre.github.io/RiskMap/reference/parametric_bootstrap.md),
  with `tau2` for the variance of the nugget.
  [`glgpm_parameters()`](https://claudiofronterre.github.io/RiskMap/reference/glgpm_parameters.md)
  lists the parameters of a model and
  [`?riskmap_parameters`](https://claudiofronterre.github.io/RiskMap/reference/riskmap_parameters.md)
  describes them. `start_pars` starts any of them, so
  `start_pars = coef(fit)` starts from another fit, and `fixed_pars`
  holds any of them, or all, in which case
  [`predict()`](https://rdrr.io/r/stats/predict.html) works with the
  given values.
- Gaussian fits no longer depend on the units of the response. With a
  standard deviation far from 1, a fit could stop at a lower maximum of
  the likelihood, often without spatial variance, or fail.
- [`glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/glgpm.md)
  stops when a binomial denominator isn’t a positive whole number, or a
  Poisson response isn’t whole or its exposure positive.
- [`glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/glgpm.md),
  [`specify_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/specify_glgpm.md)
  and
  [`simulate_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/simulate_glgpm.md)
  stop with a message that names the rows whose covariates give the
  model a term that isn’t finite, such as `log(0)`.
  [`simulate_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/simulate_glgpm.md)
  also names the rows with missing covariates, and
  [`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md)
  refuses a candidate model with such a term on the prediction grid.
- Data are `sf` objects. `distance_crs` and `distance_units` set the
  projection and the units of distances in every function that measures
  them, and
  [`propose_crs()`](https://claudiofronterre.github.io/RiskMap/reference/propose_crs.md)
  proposes a projection that keeps distances accurate.
- [`?glgpm`](https://claudiofronterre.github.io/RiskMap/reference/glgpm.md)
  lists the components of a fit that code may rely on.
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) work on fits, and with
  them [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`update()`](https://rdrr.io/r/stats/update.html). Every result
  records the version of RiskMap that made it.
- [`set_control_mcmc()`](https://claudiofronterre.github.io/RiskMap/reference/set_control_mcmc.md)
  sets the number of draws it keeps in `n_draws`, and
  [`set_control_mcml()`](https://claudiofronterre.github.io/RiskMap/reference/set_control_mcml.md)
  takes its sample sizes as `initial_draws`, `validation_draws` and
  `max_draws`.

#### Checking a fit

- [`check_computation()`](https://claudiofronterre.github.io/RiskMap/reference/check_computation.md)
  reports how a fit was computed and flags anything that needs
  attention, [`profile()`](https://rdrr.io/r/stats/profile.html) gives
  profile likelihoods and
  [`parametric_bootstrap()`](https://claudiofronterre.github.io/RiskMap/reference/parametric_bootstrap.md)
  bootstrap intervals for the parameters.

#### Prediction

- A single [`predict()`](https://rdrr.io/r/stats/predict.html) method
  predicts at new locations or over the areas given in `boundaries`,
  with exceedance probabilities, population weights, standardisation
  and, if asked, the uncertainty of the estimated parameters.
  [`plot_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/plot_prediction.md)
  maps the predictions,
  [`to_table()`](https://claudiofronterre.github.io/RiskMap/reference/to_table.md)
  tabulates them, and
  [`assess_extrapolation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_extrapolation.md)
  shows where they go beyond the data.
- Predictions of Gaussian models with
  [`re()`](https://claudiofronterre.github.io/RiskMap/reference/re.md)
  terms no longer depend on the labels of the groups, and joint
  predictions that include the random effects have the right covariance
  between them and the spatial process.
- Rows of `newdata` with a missing covariate, or with one that gives the
  model a term that isn’t finite, such as `log(0)`, get `NA` predictions
  with a warning.

#### Assessment and simulation

- [`assess_fit()`](https://claudiofronterre.github.io/RiskMap/reference/assess_fit.md)
  shows whether a model could have produced the data. It compares
  statistics of the data, their distribution and the variogram of the
  residuals from the covariates with those of datasets simulated from
  the model, which
  [`plot_simulation_check()`](https://claudiofronterre.github.io/RiskMap/reference/plot_simulation_check.md)
  draws. The statistics can be given by name or as functions.
  [`?assessment`](https://claudiofronterre.github.io/RiskMap/reference/assessment.md)
  says which function answers which question about a model.
- [`assess_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/assess_prediction.md)
  compares models by spatial cross-validation, on the test sets of
  [`create_test_sets()`](https://claudiofronterre.github.io/RiskMap/reference/create_test_sets.md)
  (leave-one-out, random, clusters or spaced), which
  [`plot_test_sets()`](https://claudiofronterre.github.io/RiskMap/reference/plot_test_sets.md)
  draws. Test sets are predicted jointly, with the random effects, and
  counts are scored with their exact distribution given the draws of the
  mean. Every score is a loss, so lower is better,
  [`summary()`](https://rdrr.io/r/base/summary.html) gives the
  differences from a reference model, and `PIT_area` is given with the
  limit that a correct model is below with a probability of 95%, from
  datasets simulated with their parameters estimated again. For binary
  outcomes the area is not a check of calibration, which
  [`assess_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/assess_prediction.md)
  says, so it is not shown, nor are the limit and the band.
  [`plot_cross_validation()`](https://claudiofronterre.github.io/RiskMap/reference/plot_cross_validation.md)
  draws the calibration with its 95% joint band, in all the data or by
  `groups` of observations, and maps the scores.
- Cross-validation checks predictions for areas too.
  [`create_test_sets()`](https://claudiofronterre.github.io/RiskMap/reference/create_test_sets.md)
  takes `groups`, the name of a column of the data or a vector, such as
  districts, and holds out one group at a time or divides the groups at
  random. With `fraction` below 1 each test set holds out that share of
  the locations of its groups, and leave-one-out test sets can be
  repeated. `assess_prediction(pool = TRUE)` then scores the pooled
  outcome of each group of a test set, the mean for Gaussian models, the
  positives over the tested for binomial models and the total count for
  Poisson and negative binomial models, from the joint draws of the
  group’s observations. The distribution of a pooled count is that of
  the sum of the counts given the draws, exact for binomial and negative
  binomial counts and on the grid of one count for Poisson counts, and
  the calibration of the pooled outcomes has the band and the limit of a
  correct model, simulated as for observations.
  `plot_cross_validation(type = "interval")` draws the predictive
  interval of each group, or of each test observation, with its observed
  value, and `groups` in
  [`plot_cross_validation()`](https://claudiofronterre.github.io/RiskMap/reference/plot_cross_validation.md)
  can name a column of the data
  ([\#404](https://github.com/claudiofronterre/RiskMap/issues/404)).
- [`specify_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/specify_glgpm.md)
  and
  [`simulate_glgpm()`](https://claudiofronterre.github.io/RiskMap/reference/simulate_glgpm.md)
  simulate data and surfaces from a model, and
  [`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md)
  assesses predictions on them.
- In
  [`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md)
  the classification is assessed by default only when `breaks` are
  given, every value belongs to a class, those beyond the `breaks` to
  the end classes, covariates can have any name, and a prediction at a
  sampled location uses what the data say about its nugget.
- [`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md)
  also assesses the bias of the predictive mean and the coverage and
  width of prediction intervals at `level`, by default with every
  measure that its arguments allow, and
  [`summary()`](https://rdrr.io/r/base/summary.html) gives each average
  with its Monte Carlo standard error and the differences of the models
  from `reference` over the same simulations
  ([\#433](https://github.com/claudiofronterre/RiskMap/issues/433)).
- In
  [`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md)
  the locations of an area are assigned and weighted as in
  [`predict()`](https://rdrr.io/r/stats/predict.html), so a cell of a
  grid from
  [`create_grid()`](https://claudiofronterre.github.io/RiskMap/reference/create_grid.md)
  counts by its share within each area, `weights` weights them, for
  example by population, and overlapping polygons stop
  ([\#435](https://github.com/claudiofronterre/RiskMap/issues/435)).
- [`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md)
  assesses decisions on exceeding `thresholds`, taken from the
  exceedance probability in the classes of `probability_breaks`, with
  their Brier score, and keeps the values of each area in `areas` and
  `area_decisions`. [`summary()`](https://rdrr.io/r/base/summary.html)
  pools the decision tables and the classification over the simulations,
  with their standard errors
  ([\#437](https://github.com/claudiofronterre/RiskMap/issues/437)).
- [`assess_simulation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_simulation.md)
  takes `parameter_uncertainty` and `parameter_draws`, as
  [`predict()`](https://rdrr.io/r/stats/predict.html) does, for all
  models or for those named, so plug-in and propagated predictions of
  one model can be compared
  ([\#440](https://github.com/claudiofronterre/RiskMap/issues/440)).

#### Plots, printing and messages

- Every plot has a function of its own, such as
  [`plot_variogram()`](https://claudiofronterre.github.io/RiskMap/reference/plot_variogram.md),
  [`plot_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/plot_prediction.md)
  and
  [`plot_cross_validation()`](https://claudiofronterre.github.io/RiskMap/reference/plot_cross_validation.md),
  which [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the
  result also calls, so users can call either. Each returns one ggplot
  or patchwork object, which is drawn when printed. Methods and plot
  functions stop on an argument they don’t use.
- Errors, warnings and messages are written with cli and have classes
  ([`?riskmap_conditions`](https://claudiofronterre.github.io/RiskMap/reference/riskmap_conditions.md)),
  long computations show their progress
  ([`?riskmap_progress`](https://claudiofronterre.github.io/RiskMap/reference/riskmap_progress.md)),
  and `options(RiskMap.messages = FALSE)` silences the messages.
- [`plot_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/plot_prediction.md)
  can add one north arrow and one scale bar to a figure, sized to the
  map and placed in its emptiest corners or in a corner given, and
  longitude and latitude axes on the outer maps with `axes = TRUE`.
- Packages that only some functions need, such as ggspatial for north
  arrows and scale bars, and jsonlite for
  [`get_worldpop()`](https://claudiofronterre.github.io/RiskMap/reference/get_worldpop.md),
  are suggested rather than imported, and those functions ask for them.
- RiskMap needs R 4.5.0 or later.
- Custom links, the negative binomial family, the penalised complexity
  priors of
  [`set_control_mcml()`](https://claudiofronterre.github.io/RiskMap/reference/set_control_mcml.md),
  [`crs_distortion()`](https://claudiofronterre.github.io/RiskMap/reference/crs_distortion.md)
  and the spatial indicator of
  [`assess_extrapolation()`](https://claudiofronterre.github.io/RiskMap/reference/assess_extrapolation.md)
  are experimental and may change in a minor release, as their help
  pages say.

#### Datasets

- `anopheles` is in WGS 84 / UTM zone 32N (EPSG:32632), where it was in
  Pseudo-Mercator, and `italy_sim` in UTM zone 33N, where it was in zone
  34N. These distort distances less over the data, so fits, variograms
  and grids made from these datasets change slightly.
- The covariates of the prediction grid `tz_covariates` now match those
  of `tz_malaria`. EVI, temperature, night-time light and precipitation
  come from the same rasters, so temperature is missing at 2 points and
  precipitation at 1, and ITN is a percentage with `NA` for missing
  values, where it was a proportion with -9999. The help pages give the
  source and units of each covariate, and population density is not in
  thousands, as they said.
- `liberia` has a column `coast_km`, the distance in kilometres from
  each village to the coast, and its help page now says that the counts
  are of people examined for nodules and of those with nodules, not of
  reported cases.
- The help page of `anopheles` says that the counts are the numbers of
  each species identified at places where *An. gambiae* was found, from
  a database compiled from published and unpublished studies that does
  not record how the mosquitoes were collected or with what effort.
