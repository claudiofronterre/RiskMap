# Plot a cross-validation

Draws the calibration of the models of a cross-validation by
[`assess_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/assess_prediction.md),
maps their scores, or draws the predictive intervals of the test
outcomes, as [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
the result does.

## Usage

``` r
plot_cross_validation(
  x,
  type = c("calibration", "score", "interval"),
  style = c("curve", "histogram"),
  score = c("CRPS", "SCRPS"),
  reference = NULL,
  model = NULL,
  groups = NULL,
  bins = 10,
  colour = "#00857F",
  ...
)

# S3 method for class 'RiskMap_cross_validation'
plot(x, ...)
```

## Arguments

- x:

  The result of
  [`assess_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/assess_prediction.md).

- type:

  What to draw, the `"calibration"` of each model (the default), a map
  of a `"score"`, or the predictive `"interval"` of each test outcome
  with its observed value.

- style:

  For the calibration, a `"curve"` (the default) or a `"histogram"`.

- score:

  For a map, the score to show, `"CRPS"` (the default) or `"SCRPS"`.

- reference:

  For a map, the name of a model. The other models are then mapped as
  differences from its scores.

- model:

  Names of the models to include, all of them by default.

- groups:

  For the calibration, optional groups of the rows of the data the
  models are fitted to, such as regions, as the name of a column of the
  data or as a vector with the group of each row. Each model then has a
  panel for each group. A factor gives the order of the groups.

- bins:

  The number of bins of a histogram, 5, 10 (the default) or 20.

- colour:

  For the calibration, the colour of the curves. The histograms and the
  bands have paler versions of it. For the intervals, the colour of the
  first model, and the others have colours of their own. The maps of
  scores have scales of their own and don't take it.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  arguments of `plot_cross_validation()`. For `plot_cross_validation()`,
  not used, and an error if given, so that a misspelt argument is not
  ignored. Add ggplot2 components to the plot with `+`.

## Value

A ggplot2 object, to which components can be added.

## Calibration

The curve is the cumulative distribution of the PIT values. For Gaussian
models it is their empirical distribution function, and for counts the
average nonrandomised PIT (AnPIT), which is the average of the empirical
distribution functions over the randomisation of the PIT. The curve of a
calibrated model stays close to the dashed identity line. An S-shaped
curve means that the predictive distributions are too narrow or too
wide, and a curve on one side of the line that they are too high or too
low.

The histogram shows the kind of departure. Its bars are the increases of
the curve over each bin, divided by the width of the bin, which is the
nonrandomised PIT histogram of Czado *et al.* (2009). A U shape means
that the predictive distributions are too narrow, a hump that they are
too wide, and a slope that they are too high or too low. The line at 1
is a perfectly calibrated model.

The shaded band of the curves, and the area between the dashed lines of
the histograms, are the 95% joint band of a correct model with the same
test sets. The whole curve, or all the bars together, of a correct model
is inside it with a probability of 95%. Where a curve is outside the
band, it is orange.

Each panel gives the area between the curve and the identity line,
`PIT_area`, and, after "Below", `PIT_area_limit`. It is a 95% limit and
not a certainty. The area of a correct model is below it with a
probability of 95%, and above it for one dataset in twenty.
[`assess_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/assess_prediction.md)
says how the band and the limit are computed and how to read the area.

For binary outcomes, with one trial in each test observation, the area,
the limit and the band are not a check of calibration. The panel of such
a model shows its curve or histogram without the area, the band or the
limit, and says that it is not a check of calibration for binary
outcomes. Compare these models by their scores.

## Calibration by groups

The curve and the histogram summarise all the test observations
together. A model can be too certain in one place and not certain enough
in another, and still look calibrated. With `groups`, each group has a
panel with the curve or the histogram of its observations, and with its
own area, limit and band. The title gives the number of observations in
brackets. Observations without a group are left out, and a group without
test observations has no panel. With several models, a group that only
some of them have scores for has an empty panel for the others. A group
whose observations all have one trial is of binary outcomes, also when
others have more, so it has no area, limit or band.

Choose a few groups, before looking at their calibration, that matter
for how the predictions are used, such as regions or urban and rural
areas. Don't make them from the outcome. Observations chosen because
they are low, for example, have low PIT values even under a correct
model. Each group of a correct model is above its limit with a
probability of 5%, so with many groups some are above it by chance, and
the band of a small group is wide.

The outcomes pooled by `assess_prediction(pool = TRUE)` are already
those of groups, so their calibration is drawn without `groups`.

## Predictive intervals

With `type = "interval"`, each test outcome has its 50% predictive
interval, the thick line, its 90% interval, the thin line, and the
median of its predictive distribution, the dot, with its observed value
as a cross. The models are side by side in colours of their own. The
outcomes of `assess_prediction(pool = TRUE)` are those of the groups,
with the name of each group on the axis, and the others are the test
observations, ordered by their observed values, with their rows on the
axis when there are at most 40. A binomial outcome is the share of
positives. With repeated test sets each repeat has a panel, the first
four of them. An observation in several test sets of a repeat has an
interval for each.

A cross outside the 90% interval of a model is an outcome that the model
predicts poorly. A correct model has about one cross in ten outside its
90% interval, but neighbouring outcomes are poorly predicted together,
so the number outside varies more than for independent outcomes.

## Scores

A location in several test sets, or with several observations, shows the
mean of its scores. Pooled outcomes are not mapped, since they belong to
groups rather than to locations, and their intervals show them. The
panels of the models share one colour scale, on which darker colours are
worse scores. Few locations often have scores far from the others, and
then the maps of the models look alike, and their differences from a
`reference` tell more. Negative differences are locations where the
model of the panel predicts better than the reference, in green, and
positive ones, in orange, where it predicts worse. Both scales end at
the 98th percentile, of the scores or of the sizes of the differences,
and what is beyond it has the colour of the end.

## References

Czado, C., Gneiting, T., & Held, L. (2009). Predictive model assessment
for count data. *Biometrics*, 65(4), 1254–1261.
[doi:10.1111/j.1541-0420.2009.01191.x](https://doi.org/10.1111/j.1541-0420.2009.01191.x)
.

## See also

[`assess_prediction()`](https://claudiofronterre.github.io/RiskMap/reference/assess_prediction.md),
and
[`plot_test_sets()`](https://claudiofronterre.github.io/RiskMap/reference/plot_test_sets.md)
for the test sets.

## Examples

``` r
data(italy_sim)
# italy_sim has ten rows at each location: take two rows at each of the
# first 25 locations
example_data <- italy_sim[sort(c(seq(1, 250, by = 10),
                                 seq(2, 250, by = 10))), ]
models <- list(
  intercept = glgpm(y ~ gp(), data = example_data, family = "gaussian",
                    messages = FALSE),
  covariate = glgpm(y ~ log(pop_dens) + gp(), data = example_data,
                    family = "gaussian", messages = FALSE)
)
test_sets <- create_test_sets(example_data, method = "cluster",
                              n_sets = 5, seed = 1)
result <- assess_prediction(models, test_sets, seed = 1, messages = FALSE)
# The calibration of each model, with the 95% band of a correct model. The
# area of a correct model is below the number given with a probability of 95%.
plot_cross_validation(result)

plot_cross_validation(result, style = "histogram")

# The calibration in the north and in the south of the data
northing <- sf::st_coordinates(example_data)[, 2]
half <- ifelse(northing > median(northing), "North", "South")
plot_cross_validation(result, model = "covariate", groups = half)

# Where the model with the covariate predicts better or worse
plot_cross_validation(result, type = "score", reference = "intercept")

# The predictive interval of each test observation
plot_cross_validation(result, type = "interval")
```
