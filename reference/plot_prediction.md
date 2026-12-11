# Map a RiskMap prediction

Draws a publication-ready map from the location-level or polygon-level
output returned by
[`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a prediction
does the same.

## Usage

``` r
plot_prediction(
  x,
  quantity = "response",
  summaries = NULL,
  spatial_scale = c("auto", "location", "area", "both"),
  aggregate = NULL,
  thresholds = NULL,
  palette = NULL,
  limits = NULL,
  breaks = NULL,
  north_arrow = FALSE,
  scale_bar = FALSE,
  axes = FALSE,
  ...
)

# S3 method for class 'RiskMap_prediction'
plot(x, ...)
```

## Arguments

- x:

  The result of
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).

- quantity:

  Predictive quantity to display, such as `"response"`, `"spatial"`,
  `"link"`, `"fixed"` (the fixed-effect contribution), or the name of a
  target supplied through `transform` in
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).
  Several quantities can be supplied, for example
  `c("fixed", "spatial")`, and are arranged like several summaries.
  Supply several quantities, or several summaries or thresholds, not
  both.

- summaries:

  Summaries to display, such as `"mean"`, `"median"`, `"lower"`,
  `"upper"`, `"sd"`, `"cv"`, `"interval_width"`, or `"exceedance"`, as
  in
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).
  When `NULL` (the default), the first summary requested in
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md)
  is shown. Several summaries are arranged in two columns, or one per
  row when `spatial_scale = "both"`. Ignored for `"fixed"` and
  `"offset"`, which have a single value.

- spatial_scale:

  Spatial scale to display. `"auto"` (the default) shows the polygon
  summaries when
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md)
  was given `boundaries`, and the location-level predictions otherwise.
  `"location"` and `"area"` select one scale, and `"both"` draws them
  side by side with a shared colour scale.

- aggregate:

  Within-polygon aggregation to display at the area scale, such as
  `"mean"` or `"sum"`. When `NULL`, the first aggregation calculated is
  used.

- thresholds:

  For exceedance maps, the response-scale thresholds to display, among
  those given to
  [`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md).
  They may be omitted when only one threshold was calculated. Several
  thresholds give one map each, arranged like several summaries.

- palette:

  Colour palette. `NULL` selects a default that depends on what the map
  shows: a calm-to-alarm sequential palette for predicted levels, a
  single-hue purple palette for absolute uncertainty (`"sd"`,
  `"interval_width"`), a single-hue green palette for the coefficient of
  variation (`"cv"`), which is relative to the mean, a blue-to-red
  palette centred at 0.5 for exceedance probabilities, and a palette
  centred at zero for signed effects such as `"spatial"` and `"link"`. A
  character vector of colours or the name of an HCL palette accepted by
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)
  can be supplied. Prefix a named palette with `"-"` to reverse it, for
  example `"-Viridis"`.

- limits:

  Optional two-element numeric vector fixing the colour limits. By
  default, limits adapt to the values displayed. Supply the same limits
  when separate maps must be compared directly. Exceedance probabilities
  always use limits from 0 to 1.

- breaks:

  Optional increasing numeric vector of class boundaries. When supplied,
  values are shown in classes, for example programme thresholds such as
  `c(0, 0.05, 0.1, 0.2, 1)`.

- north_arrow:

  `TRUE` to add a north arrow, which needs the ggspatial package, or the
  corner of the map to put it in, `"tr"`, `"tl"`, `"br"` or `"bl"`. With
  `TRUE` it goes in the top-right corner, unless the map leaves more
  room in another. Defaults to `FALSE`.

- scale_bar:

  `TRUE` to add a scale bar, which needs the ggspatial package, or the
  corner of the map to put it in, as for `north_arrow`. With `TRUE` it
  goes in the bottom-left corner, unless the map covers more of that
  corner than of another. Defaults to `FALSE`.

- axes:

  Logical. Label the axes with longitude and latitude, with ticks and
  axis lines. Defaults to `FALSE`.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  arguments of `plot_prediction()`. For `plot_prediction()`, arguments
  passed to the ggplot2 fill scale, for example `transform = "sqrt"` for
  skewed values.

## Value

A `ggplot` object. When several quantities, summaries or thresholds are
requested, a `patchwork` object combining one `ggplot` per map.

## Details

The legend title names the mapped quantity and is the only title. For
binomial models the response is labelled as prevalence and for Poisson
and negative binomial models as a rate. Probabilities are labelled as
percentages. The title can be replaced with `labs(fill = ...)`.

Grid cells created by
[`create_grid()`](https://claudiofronterre.github.io/RiskMap/reference/create_grid.md)
are drawn as squares clipped to the grid's study boundary, and the
boundary itself is outlined. Maps are ordinary `ggplot` objects drawn
with
[`ggplot2::geom_sf()`](https://ggplot2.tidyverse.org/reference/ggsf.html),
so further `sf` layers, such as survey locations, can be added in any
coordinate reference system.

When `spatial_scale = "both"`, the two scales are drawn side by side,
locations first, and share one colour scale so that colours mean the
same in both panels. This requires an aggregation on the same scale as
the locations (`"mean"`, `"median"`, `"min"` or `"max"`).

Outlines of the `boundaries` supplied to
[`predict.RiskMap()`](https://claudiofronterre.github.io/RiskMap/reference/predict.RiskMap.md)
are drawn automatically on location-level maps.

A figure has one north arrow and one scale bar. With several maps, the
arrow is on the map at the top right of the figure and the scale bar on
the map at its bottom left, and with both scales the arrow is on the
areas and the scale bar on the locations. Their size is a fraction of
the shorter side of the map, so that they keep their proportions
whatever its shape and size, except that the arrow is at least 0.8 cm
high, to stay legible on small maps. With `axes = TRUE`, three or four
longitudes and latitudes are labelled where the range of the map allows,
and with several maps only on the outer ones, the latitudes on the left
and the longitudes at the bottom. Labels too close together at the size
the figure is drawn are left out, and a larger figure shows them.

## Examples

``` r
data(italy_sim)
example_data <- italy_sim[1:50, ]
fit <- glgpm(y ~ gp(), data = example_data, family = "gaussian",
             messages = FALSE)
areas <- sf::st_sf(geometry = sf::st_make_grid(example_data, n = c(2, 1)))
prediction <- predict(fit, newdata = example_data, boundaries = areas,
                      aggregate = "mean", messages = FALSE)
plot_prediction(prediction)

plot_prediction(prediction, spatial_scale = "both")

# The same map
plot(prediction)
```
