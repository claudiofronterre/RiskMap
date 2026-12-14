legend_title <- function(map) ggplot2::get_labs(map)$fill

test_that("location predictions produce an adaptable prediction map", {
  points <- st_sf(
    response_mean = c(0.1, 0.4, 0.8),
    response_exceedance_0.2 = c(0.1, 0.55, 0.95),
    geometry = st_sfc(
      st_point(c(0, 0)), st_point(c(1, 0)), st_point(c(2, 0)), crs = 32631
    )
  )
  prediction <- structure(list(predictions = points, boundaries = NULL,
                               boundary_summary = NULL),
                          class = "RiskMap_prediction")

  map <- plot(prediction)
  exceedance_map <- plot(prediction, summaries = "exceedance", thresholds = 0.2)

  expect_s3_class(map, "ggplot")
  expect_no_error(ggplot_build(map))
  # Points with missing aesthetics are only dropped when the map is drawn.
  expect_no_warning(ggplot_gtable(ggplot_build(map)))
  expect_equal(map$scales$scales[[1L]]$limits, c(0, 0.8))
  expect_equal(exceedance_map$scales$scales[[1L]]$limits, c(0, 1))
  expect_equal(length(prediction_plot_palette(NULL)), 256L)
  expect_equal(
    prediction_plot_palette("-Viridis"),
    rev(grDevices::hcl.colors(256L, "Viridis"))
  )
})

test_that("a map of predictions at points not made by create_grid() draws every point", {
  points <- st_sf(
    response_mean = c(0.1, 0.4, 0.8),
    geometry = st_sfc(
      st_point(c(0, 0)), st_point(c(1, 0)), st_point(c(2, 0)), crs = 32631
    )
  )
  prediction <- structure(list(predictions = points, boundaries = NULL,
                               boundary_summary = NULL),
                          class = "RiskMap_prediction")
  map <- plot(prediction)
  # ggplot2 drops points with a missing aesthetic when it draws them, after
  # ggplot_build(), which keeps every row.
  expect_no_warning(drawn <- ggplot2::layer_grob(map, 1L)[[1L]])
  expect_length(drawn$x, 3L)
  expect_identical(drawn$gp$fill, ggplot2::layer_data(map, 1L)$fill)
})

test_that("polygon prediction maps select tidy summaries without reordering", {
  polygons <- st_sf(
    district = c("a", "b"),
    geometry = st_sfc(
      st_polygon(list(rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0)))),
      st_polygon(list(rbind(c(1, 0), c(2, 0), c(2, 1), c(1, 1), c(1, 0)))),
      crs = 32631
    )
  )
  summaries <- data.frame(
    boundary_id = rep(1:2, 2),
    aggregate = rep(c("mean", "sum"), each = 2),
    quantity = "response", summary = "mean", threshold = NA_real_,
    value = c(0.2, 0.7, 20, 70)
  )
  point_predictions <- st_sf(
    response_mean = c(0.25, 0.65),
    geometry = st_centroid(st_geometry(polygons))
  )
  prediction <- structure(
    list(
      predictions = point_predictions, boundaries = polygons,
      boundary_summary = summaries
    ),
    class = "RiskMap_prediction"
  )

  point_map <- plot(prediction)
  map <- plot(prediction, aggregate = "mean", limits = c(0, 1))

  expect_s3_class(point_map, "ggplot")
  expect_no_error(ggplot_build(point_map))
  expect_s3_class(map, "ggplot")
  expect_no_error(ggplot_build(map))
  expect_equal(map$layers[[1L]]$data$.prediction_value, c(0.2, 0.7))
  expect_equal(map$scales$scales[[1L]]$limits, c(0, 1))

  expect_error(plot(prediction, aggregate = "median"),
               "must be one of \"mean\" or \"sum\"")
})

test_that("plot arguments reject unavailable or ambiguous requests", {
  points <- st_sf(
    response_mean = 0.3,
    response_exceedance_0.2 = 0.7,
    response_exceedance_0.5 = 0.2,
    geometry = st_sfc(st_point(c(0, 0)), crs = 32631)
  )
  prediction <- structure(list(predictions = points, boundaries = NULL,
                               boundary_summary = NULL),
                          class = "RiskMap_prediction")

  expect_error(plot(prediction, quantity = "spatial"), "has no prediction column")
  expect_error(plot(prediction, aggregate = "mean"),
               "has no summaries over `boundaries`")
  expect_error(plot(prediction, summaries = "exceedance"),
               "thresholds.*must be given")
  expect_error(plot(prediction, limits = c(1, 0)), "increasing")
  expect_warning(
    map <- plot(prediction, summaries = "exceedance", thresholds = 0.2,
                limits = c(0.1, 0.9)),
    "always use limits"
  )
  expect_equal(map$scales$scales[[1L]]$limits, c(0, 1))
})

test_that("map defaults depend on what the map shows", {
  points <- st_sf(
    response_mean = c(0.05, 0.2, 0.35),
    response_cv = c(0.2, 0.3, 0.5),
    response_exceedance_0.2 = c(0.1, 0.5, 0.9),
    spatial_mean = c(-0.4, 0.1, 0.8),
    geometry = st_sfc(
      st_point(c(0, 0)), st_point(c(1, 0)), st_point(c(2, 0)), crs = 32631
    )
  )
  prediction <- structure(
    list(predictions = points, boundaries = NULL, boundary_summary = NULL,
         family = "binomial", summaries = c("mean", "cv", "exceedance"),
         thresholds = 0.2, level = 0.95),
    class = "RiskMap_prediction"
  )

  mean_scale <- plot(prediction)$scales$scales[[1L]]
  cv_scale <- plot(prediction, summaries = "cv")$scales$scales[[1L]]
  exceedance_scale <- plot(prediction,
                           summaries = "exceedance")$scales$scales[[1L]]
  spatial_scale <- plot(prediction, quantity = "spatial")$scales$scales[[1L]]

  expect_identical(legend_title(plot(prediction)), "Mean prevalence")
  expect_identical(legend_title(plot(prediction, summaries = "cv")),
                   "CV of prevalence")
  expect_identical(legend_title(plot(prediction, summaries = "exceedance")),
                   "Probability prevalence > 20%")
  expect_identical(legend_title(plot(prediction, quantity = "spatial")),
                   "Mean spatial effect")
  expect_identical(mean_scale$get_labels(), c("0%", "10%", "20%", "30%",
                                              "40%"))
  expect_identical(exceedance_scale$get_labels(),
                   c("0%", "25%", "50%", "75%", "100%"))
  expect_identical(cv_scale$get_labels(), c("0.2", "0.3", "0.4", "0.5"))
  expect_identical(spatial_scale$limits, c(-1, 1))
  expect_identical(spatial_scale$get_labels()[[1L]], "\u22121")
  expect_identical(prediction_plot_role("response", "interval_width"),
                   "uncertainty")
  expect_identical(prediction_plot_role("response", "sd"), "uncertainty")
  expect_false(identical(prediction_role_palette("level"),
                         prediction_role_palette("uncertainty")))
  # The coefficient of variation, relative to the mean, has colours of its own.
  expect_identical(prediction_plot_role("response", "cv"), "relative")
  expect_false(identical(prediction_role_palette("relative"),
                         prediction_role_palette("uncertainty")))
  # The darkest colour of the CV map is that of its palette, within one unit
  # of interpolation, and far from that of the absolute uncertainty.
  distance <- function(colour, palette) {
    max(abs(grDevices::col2rgb(colour) -
              grDevices::col2rgb(utils::tail(palette, 1L))))
  }
  expect_lte(distance(cv_scale$palette(1), prediction_role_palette("relative")), 1)
  expect_gt(distance(cv_scale$palette(1), prediction_role_palette("uncertainty")), 20)
})

test_that("the two sides of the signed palette differ in red-green colour blindness", {
  colours <- prediction_role_palette("signed")
  ends <- t(grDevices::col2rgb(colours[c(1L, length(colours))])) / 255
  lab <- function(rgb) {
    grDevices::convertColor(rgb, from = "sRGB", to = "Lab")
  }
  expect_lt(abs(diff(lab(ends)[, 1L])), 2)
  # Deuteranopia, by the matrix of Machado et al. (2009) for linear RGB
  deuteranopia <- rbind(c(0.367322, 0.860646, -0.227968),
                        c(0.280085, 0.672501, 0.047413),
                        c(-0.011820, 0.042940, 0.968881))
  linear <- ifelse(ends <= 0.04045, ends / 12.92,
                   ((ends + 0.055) / 1.055)^2.4)
  seen <- pmin(pmax(linear %*% t(deuteranopia), 0), 1)
  seen <- ifelse(seen <= 0.0031308, 12.92 * seen,
                 1.055 * seen^(1 / 2.4) - 0.055)
  expect_gt(sqrt(sum(diff(lab(seen))^2)), 40)
})

test_that("legend titles name the response of each family", {
  base <- list(level = 0.9)
  poisson <- structure(c(base, family = "poisson"),
                       class = "RiskMap_prediction")
  gaussian <- structure(c(base, family = "gaussian", response_name = "haz"),
                        class = "RiskMap_prediction")

  expect_identical(prediction_legend_title(poisson, "response", "mean", NULL),
                   "Mean rate")
  expect_identical(prediction_legend_title(gaussian, "response", "upper",
                                           NULL),
                   "Upper 90% limit of haz")
  expect_identical(prediction_legend_title(gaussian, "response",
                                           "exceedance", 1.5),
                   "Probability haz > 1.5")
  expect_identical(prediction_legend_title(gaussian, "stunting", "mean",
                                           NULL, aggregate = "sum"),
                   "Mean stunting (area sum)")
})

test_that("both spatial scales share one colour scale", {
  polygons <- st_sf(
    geometry = st_sfc(
      st_polygon(list(rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0)))),
      st_polygon(list(rbind(c(1, 0), c(2, 0), c(2, 1), c(1, 1), c(1, 0)))),
      crs = 32631
    )
  )
  summaries <- data.frame(
    boundary_id = rep(1:2, 2),
    aggregate = rep(c("mean", "sum"), each = 2),
    quantity = "response", summary = "mean", threshold = NA_real_,
    value = c(0.3, 0.5, 30, 50)
  )
  points <- st_sf(
    response_mean = c(0.1, 0.9),
    geometry = st_centroid(st_geometry(polygons))
  )
  prediction <- structure(
    list(predictions = points, boundaries = polygons,
         boundary_summary = summaries, family = "binomial",
         summaries = "mean", aggregate = c("mean", "sum")),
    class = "RiskMap_prediction"
  )

  default_map <- plot(prediction)
  location_map <- plot(prediction, spatial_scale = "location")
  both_map <- plot(prediction, spatial_scale = "both")

  expect_identical(default_map$layers[[1L]]$data$.prediction_value,
                   c(0.3, 0.5))
  expect_length(location_map$layers, 2L)
  expect_s3_class(both_map$facet, "FacetWrap")
  expect_identical(levels(both_map$layers[[1L]]$data$.spatial_scale),
                   c("Locations", "Area mean"))
  expect_no_error(ggplot_build(both_map))
  expect_identical(both_map$scales$scales[[1L]]$limits, c(0, 1))
  expect_setequal(
    unlist(lapply(both_map$layers, function(layer) {
      unique(as.character(layer$data$.spatial_scale))
    })),
    c("Locations", "Area mean")
  )
  expect_identical(legend_title(plot(prediction, aggregate = "sum")),
                   "Mean prevalence (area sum)")
  expect_error(plot(prediction, spatial_scale = "both", aggregate = "sum"),
               "when `spatial_scale` is \"both\"")
})

test_that("breaks give a binned map and several summaries give one row each", {
  points <- st_sf(
    response_mean = c(0.05, 0.2, 0.35),
    response_cv = c(0.2, 0.3, 0.5),
    geometry = st_sfc(
      st_point(c(0, 0)), st_point(c(1, 0)), st_point(c(2, 0)), crs = 32631
    )
  )
  prediction <- structure(
    list(predictions = points, boundaries = NULL, boundary_summary = NULL,
         family = "binomial", summaries = c("mean", "cv")),
    class = "RiskMap_prediction"
  )

  binned <- plot(prediction, breaks = c(0, 0.1, 0.2, 0.4))

  expect_s3_class(binned$scales$scales[[1L]], "ScaleBinned")
  expect_no_error(ggplot_build(binned))
  expect_error(plot(prediction, breaks = c(0, 0.2)), "at least three")
  expect_error(plot(prediction, breaks = c(0, 0.3, 0.2)), "increasing")

  skip_if_not_installed("patchwork")
  both <- plot(prediction, summaries = c("mean", "cv"))
  expect_s3_class(both, "patchwork")
  expect_length(both$patches$plots, 1L)
})

test_that("predictions from a fitted model print and plot at both scales", {
  areas <- st_sf(
    geometry = st_make_grid(gaussian_data, n = c(2, 1))
  )
  prediction <- predict(gaussian_intercept_model, newdata = gaussian_data,
                        boundaries = areas, aggregate = "mean",
                        seed = 1, messages = FALSE)

  expect_identical(prediction$response_name, "y")
  expect_output(print(prediction), "`plot(x, summaries = \"mean\")` maps it",
                fixed = TRUE)
  expect_identical(legend_title(plot(prediction)), "Mean y")
  expect_no_error(ggplot_build(plot(prediction, spatial_scale = "both")))
})

test_that("grid maps draw clipped cells and accept extra sf layers", {
  boundary <- st_sf(geometry = st_sfc(
    st_polygon(list(rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 0)))),
    crs = 32631
  ))
  grid <- create_grid(boundary, spacing = 2, distance_units = "m",
                      keep = "overlap")
  grid$response_mean <- seq(0.1, 0.9, length.out = nrow(grid))
  grid$fixed <- seq(-2, -1, length.out = nrow(grid))
  prediction <- structure(
    list(predictions = grid, boundaries = NULL, boundary_summary = NULL,
         family = "binomial", summaries = "mean"),
    class = "RiskMap_prediction"
  )

  map <- plot(prediction)
  cells <- map$layers[[1L]]$data
  expect_s3_class(map$layers[[1L]]$geom, "GeomSf")
  expect_true(all(as.numeric(st_area(cells)) <= 4 + 1e-8))
  expect_true(all(lengths(st_within(cells, st_buffer(boundary, 1e-6))) > 0))
  expect_length(map$layers, 2L)
  outline <- map$layers[[2L]]$data
  expect_equal(as.numeric(st_area(outline)), as.numeric(st_area(boundary)))
  expect_true(is.na(map$layers[[2L]]$aes_params$fill))

  points <- st_transform(st_sf(geometry = st_sfc(st_point(c(5, 2)),
                                                 crs = 32631)), 4326)
  with_points <- map + geom_sf(data = points, inherit.aes = FALSE)
  built <- ggplot_build(with_points)
  cell_box <- st_bbox(built$data[[1L]]$geometry)
  point_box <- st_bbox(built$data[[3L]]$geometry)
  expect_true(point_box[["xmin"]] >= cell_box[["xmin"]] &&
                point_box[["xmax"]] <= cell_box[["xmax"]])
  expect_true(all(st_geometry_type(cells) %in%
                    c("POLYGON", "MULTIPOLYGON")))

  relabelled <- map + labs(fill = "Prevalence in children")
  expect_identical(legend_title(relabelled), "Prevalence in children")

  fixed_map <- plot(prediction, quantity = "fixed")
  expect_identical(legend_title(fixed_map), "Fixed effects")
  expect_identical(fixed_map$scales$scales[[1L]]$limits, c(-2, 2))
  fixed_limited <- plot(prediction, quantity = "fixed", limits = c(-3, 3))
  expect_identical(fixed_limited$scales$scales[[1L]]$limits, c(-3, 3))
})

test_that("several summaries at one scale are arranged in a grid", {
  skip_if_not_installed("patchwork")
  points <- st_sf(
    response_mean = c(0.05, 0.2, 0.35),
    response_cv = c(0.2, 0.3, 0.5),
    response_interval_width = c(0.1, 0.2, 0.3),
    geometry = st_sfc(
      st_point(c(0, 0)), st_point(c(1, 0)), st_point(c(2, 0)), crs = 32631
    )
  )
  prediction <- structure(
    list(predictions = points, boundaries = NULL, boundary_summary = NULL,
         family = "binomial", summaries = c("mean", "cv")),
    class = "RiskMap_prediction"
  )
  maps <- plot(prediction, summaries = c("mean", "cv", "interval_width"))
  expect_identical(maps$patches$layout$ncol, 2L)
  side_margins <- vapply(c(maps$patches$plots, list(maps)), function(map) {
    as.numeric(map$theme$plot.margin[2L])
  }, numeric(1))
  expect_true(all(side_margins == 14))
})

test_that("several quantities are drawn in one call", {
  skip_if_not_installed("patchwork")
  points <- st_sf(
    response_mean = c(0.05, 0.2, 0.35),
    spatial_mean = c(-0.5, 0.1, 0.6),
    fixed = c(-0.3, 0, 0.3),
    geometry = st_sfc(
      st_point(c(0, 0)), st_point(c(1, 0)), st_point(c(2, 0)), crs = 32631
    )
  )
  prediction <- structure(
    list(predictions = points, boundaries = NULL, boundary_summary = NULL,
         family = "binomial", summaries = "mean"),
    class = "RiskMap_prediction"
  )
  maps <- plot(prediction, quantity = c("fixed", "spatial"),
               limits = c(-1, 1))
  panels <- c(maps$patches$plots, list(maps))
  expect_length(panels, 2L)
  expect_identical(maps$patches$layout$ncol, 2L)
  expect_identical(vapply(panels, legend_title, character(1)),
                   c("Fixed effects", "Mean spatial effect"))
  for (panel in panels) {
    expect_identical(panel$scales$scales[[1L]]$limits, c(-1, 1))
  }
  expect_error(plot(prediction, quantity = c("fixed", "spatial"),
                    summaries = c("mean", "sd")),
               "several quantities or several summaries")
  expect_error(plot(prediction, quantity = c("spatial", "spatial")),
               "distinct names of predicted quantities")
})

test_that("the print of a prediction names the model, the places and the draws", {
  prediction <- function(...) {
    structure(modifyList(list(predictions = data.frame(id = 1:2),
                              family = "gaussian", response_name = "y",
                              joint = FALSE, summaries = "mean"),
                         list(...)),
              class = "RiskMap_prediction")
  }
  expect_match(squish(capture.output(print(prediction()))),
               "Linear geostatistical model of y, at 2 locations, with marginal draws.",
               fixed = TRUE)
  one <- prediction(joint = TRUE, boundaries = data.frame(area = 1:3))
  one$predictions <- data.frame(id = 1)
  expect_match(squish(capture.output(print(one))),
               "at 1 location and 3 areas, with joint draws.", fixed = TRUE)
  # A link other than the canonical one is named, as in the print of the fit.
  probit <- prediction(family = "binomial", link = "probit")
  expect_match(squish(capture.output(print(probit))),
               "Binomial geostatistical model with probit link of ",
               fixed = TRUE)
  custom <- prediction(family = "binomial", link = "custom")
  expect_match(squish(capture.output(print(custom))),
               "with a custom link of ", fixed = TRUE)
  # A prediction without a family says only where and how.
  plain <- prediction(family = NULL, type = NULL)
  expect_match(squish(capture.output(print(plain))), "Prediction -* At 2 locations.")
})

test_that("predict() records a link other than the canonical one", {
  data <- gaussian_data
  expect_null(predict(gaussian_model, newdata = data[1:2, ],
                      messages = FALSE)$link)
})

test_that("plot() takes summaries and thresholds as predict() names them", {
  skip_on_cran()
  points <- st_sf(
    response_mean = c(0.1, 0.4, 0.8),
    response_exceedance_0.2 = c(0.1, 0.55, 0.95),
    response_exceedance_0.5 = c(0.01, 0.3, 0.9),
    geometry = st_sfc(
      st_point(c(0, 0)), st_point(c(1, 0)), st_point(c(2, 0)), crs = 32631
    )
  )
  prediction <- structure(
    list(predictions = points, boundaries = NULL, boundary_summary = NULL,
         family = "binomial", summaries = c("mean", "exceedance"),
         thresholds = c(0.2, 0.5), level = 0.95),
    class = "RiskMap_prediction"
  )
  # Several thresholds give one exceedance map each.
  maps <- plot(prediction, summaries = c("mean", "exceedance"),
               thresholds = c(0.2, 0.5))
  panels <- c(maps$patches$plots, list(maps))
  expect_identical(
    vapply(panels, legend_title, character(1)),
    c("Mean prevalence", "Probability prevalence > 20%",
      "Probability prevalence > 50%")
  )
  expect_identical(maps$patches$layout$ncol, 2L)
  one <- plot(prediction, summaries = "exceedance", thresholds = 0.5)
  expect_false(inherits(one, "patchwork"))
  expect_identical(legend_title(one), "Probability prevalence > 50%")

  expect_input_error(plot(prediction, summaries = "exceedance"), "thresholds")
  expect_input_error(plot(prediction, summaries = "exceedance",
                          thresholds = 0.3), "thresholds")
  expect_input_error(plot(prediction, summaries = "mean", thresholds = 0.2),
                     "thresholds")
  expect_input_error(plot(prediction, summaries = "exceedance",
                          thresholds = c(0.2, 0.2)), "thresholds")
  expect_input_error(plot(prediction, summaries = "exceedance",
                          thresholds = "0.2"), "thresholds")
  expect_input_error(plot(prediction, summaries = c("mean", "mean")),
                     "summaries")
  # The old name stops with the new one, and `threshold` partially matches.
  expect_input_error(plot(prediction, summary = "mean"), "summary",
                     "`summaries`")
  expect_identical(
    legend_title(plot(prediction, summaries = "exceedance", threshold = 0.5)),
    "Probability prevalence > 50%"
  )
})

test_that("a north arrow and a scale bar ask for ggspatial, and only they do", {
  points <- st_sf(
    response_mean = c(0.1, 0.4, 0.8),
    geometry = st_sfc(
      st_point(c(0, 0)), st_point(c(1, 0)), st_point(c(2, 0)), crs = 32631
    )
  )
  prediction <- structure(list(predictions = points, boundaries = NULL,
                               boundary_summary = NULL),
                          class = "RiskMap_prediction")
  asked <- character()
  local_mocked_bindings(
    check_installed = function(pkg, ...) {
      asked <<- c(asked, pkg)
      invisible(TRUE)
    },
    .package = "rlang"
  )
  plain <- plot(prediction)
  expect_identical(asked, character())
  skip_if_not_installed("ggspatial")
  decorated <- plot(prediction, north_arrow = TRUE, scale_bar = TRUE)
  expect_identical(asked, "ggspatial")
  expect_length(decorated$layers, length(plain$layers) + 2L)
})

test_that("a figure has one north arrow and one scale bar (#415)", {
  skip_if_not_installed("ggspatial")
  prediction <- predict(
    gaussian_model, prediction_data, boundaries = st_sf(geometry = squares),
    aggregate = "mean", summaries = c("mean", "sd", "exceedance"),
    thresholds = c(0, 1), seed = 1, messages = FALSE
  )
  # The panels of the layers of a geom, 1 for the locations and 2 for the areas
  panels <- function(map, geom) {
    built <- ggplot2::ggplot_build(map)
    is_geom <- vapply(map$layers, function(layer) inherits(layer$geom, geom),
                      logical(1))
    unlist(lapply(built$data[is_geom], function(data) {
      as.integer(as.character(data$PANEL))
    }))
  }
  both <- plot(prediction, spatial_scale = "both", north_arrow = TRUE,
               scale_bar = TRUE)
  expect_identical(panels(both, "GeomNorthArrow"), 2L)
  expect_identical(panels(both, "GeomScaleBar"), 1L)

  # Of several maps, the arrow is on the map at the top right of the figure
  # and the scale bar on the map at its bottom left.
  counts <- function(figure, geom) {
    vapply(seq_len(length(figure)), function(index) {
      length(panels(figure[[index]], geom))
    }, integer(1))
  }
  decorated <- function(...) {
    plot(prediction, spatial_scale = "location", north_arrow = TRUE,
         scale_bar = TRUE, ...)
  }
  four <- decorated(summaries = c("mean", "sd", "exceedance"),
                    thresholds = c(0, 1))
  expect_identical(counts(four, "GeomNorthArrow"), c(0L, 1L, 0L, 0L))
  expect_identical(counts(four, "GeomScaleBar"), c(0L, 0L, 1L, 0L))
  three <- decorated(summaries = c("mean", "sd", "exceedance"),
                     thresholds = 0)
  expect_identical(counts(three, "GeomNorthArrow"), c(0L, 1L, 0L))
  expect_identical(counts(three, "GeomScaleBar"), c(0L, 0L, 1L))
  one_column <- plot(prediction, summaries = c("mean", "sd"),
                     spatial_scale = "both", north_arrow = TRUE,
                     scale_bar = TRUE)
  expect_identical(counts(one_column, "GeomNorthArrow"), c(1L, 0L))
  expect_identical(counts(one_column, "GeomScaleBar"), c(0L, 1L))
})

test_that("the arrow and the scale bar go in the emptiest corners, or where asked (#415)", {
  # An L-shaped map covers every corner but the top right.
  l_shape <- st_union(st_sfc(st_polygon(list(rbind(
    c(0, 0), c(10, 0), c(10, 4), c(4, 4), c(4, 10), c(0, 10), c(0, 0)
  ))), crs = 32631))
  expect_identical(emptiest_map_corner(l_shape, 1.5, 1.5, "tr"), "tr")
  expect_identical(emptiest_map_corner(l_shape, 1.5, 1.5, "bl"), "tr")
  # The preferred corner wins a tie, here among three covered corners.
  expect_identical(emptiest_map_corner(l_shape, 1.5, 1.5, "bl", taken = "tr"),
                   "bl")
  # Two corners have room for the box, and only the top left has room around
  # it. The preferred corner wins unless that room is asked for.
  notched <- st_sfc(st_polygon(list(rbind(
    c(0, 0), c(10, 0), c(10, 8), c(8, 8), c(8, 10), c(4, 10), c(4, 6), c(0, 6),
    c(0, 0)
  ))), crs = 32631)
  expect_identical(emptiest_map_corner(notched, 1.5, 1.5, "tr"), "tr")
  expect_identical(emptiest_map_corner(notched, 1.5, 1.5, "tr", room = 2),
                   "tl")

  skip_if_not_installed("ggspatial")
  prediction <- predict(gaussian_model, prediction_data, seed = 1,
                        messages = FALSE)
  location <- function(map, geom) {
    layer <- Filter(function(layer) inherits(layer$geom, geom), map$layers)
    layer[[1L]]$aes_params$location
  }
  asked <- plot(prediction, north_arrow = "bl", scale_bar = "tr")
  expect_identical(location(asked, "GeomNorthArrow"), "bl")
  expect_identical(location(asked, "GeomScaleBar"), "tr")
  expect_input_error(plot(prediction, north_arrow = "top"), "north_arrow")
  expect_input_error(plot(prediction, scale_bar = NA), "scale_bar")

  # Predictions that fill the upper-right half of a square cover its top-right
  # corner, so the arrow goes to the empty bottom left, and the bar to another
  # corner. A corner given to the bar is not used by the arrow.
  cells <- expand.grid(x = seq(0, 10, by = 0.25), y = seq(0, 10, by = 0.25))
  cells <- cells[cells$x + cells$y >= 10, ]
  upper <- function(crs, scale = 1, shift = c(0, 0)) {
    points <- st_as_sf(data.frame(x = shift[[1L]] + scale * cells$x,
                                  y = shift[[2L]] + scale * cells$y,
                                  response_mean = cells$x / 10),
                       coords = c("x", "y"), crs = crs)
    structure(list(predictions = points, boundaries = NULL,
                   boundary_summary = NULL),
              class = "RiskMap_prediction")
  }
  half <- upper(32631)
  automatic <- plot(half, north_arrow = TRUE, scale_bar = TRUE)
  expect_identical(location(automatic, "GeomNorthArrow"), "bl")
  expect_true(location(automatic, "GeomScaleBar") %in% c("tl", "br"))
  given <- plot(half, north_arrow = TRUE, scale_bar = "bl")
  expect_false(identical(location(given, "GeomNorthArrow"), "bl"))
  # The same in longitude and latitude, without s2, lwgeom or messages.
  degrees <- upper(4326, scale = 0.03, shift = c(34.6, -0.6))
  expect_no_message(longlat <- plot(degrees, north_arrow = TRUE,
                                    scale_bar = TRUE))
  expect_identical(location(longlat, "GeomNorthArrow"), "bl")
})

test_that("the north arrow has a least size on small maps (#415)", {
  skip_if_not_installed("ggspatial")
  prediction <- predict(gaussian_model, prediction_data, seed = 1,
                        messages = FALSE)
  map <- plot(prediction, north_arrow = TRUE)
  arrow <- Filter(function(layer) inherits(layer$geom, "GeomNorthArrow"),
                  map$layers)[[1L]]
  # The height in cm on a square panel of the given side
  height <- function(side) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grid::pushViewport(grid::viewport(width = grid::unit(side, "cm"),
                                      height = grid::unit(side, "cm")))
    grid::convertHeight(arrow$geom_params$height, "cm", valueOnly = TRUE)
  }
  expect_equal(height(3), 0.8)
  expect_equal(height(12), 1.2)
})

test_that("axes label a few longitudes and latitudes, on the outer maps (#415)", {
  prediction <- predict(gaussian_model, prediction_data, seed = 1,
                        summaries = c("mean", "sd", "exceedance"),
                        thresholds = 0, messages = FALSE)
  expect_s3_class(plot(prediction)$theme$axis.text, "element_blank")
  labelled <- plot(prediction, axes = TRUE)
  graticule <- ggplot2::ggplot_build(labelled)$layout$panel_params[[1L]]$graticule
  for (type in c("E", "N")) {
    labels <- unique(graticule$degree_label[graticule$type == type])
    expect_gte(length(labels), 1L)
    expect_lte(length(labels), 4L)
  }
  expect_s3_class(labelled$theme$axis.text, "element_text")
  expect_s3_class(labelled$theme$axis.line.x, "element_line")
  expect_identical(labelled$theme$axis.text.y$hjust, 1)
  # Two maps side by side: latitudes on the left map only, and longitudes on
  # both, since neither has a map below it.
  figure <- plot(prediction, summaries = c("mean", "sd"), axes = TRUE)
  expect_s3_class(figure[[2L]]$theme$axis.text.y, "element_blank")
  expect_s3_class(figure[[1L]]$theme$axis.text.x, "element_text")
  expect_s3_class(figure[[2L]]$theme$axis.text.x, "element_text")
  # Three maps: the first has a map below it, so no longitudes, and the
  # second has none below it.
  three <- plot(prediction, summaries = c("mean", "sd", "exceedance"),
                axes = TRUE)
  expect_s3_class(three[[1L]]$theme$axis.text.x, "element_blank")
  expect_s3_class(three[[1L]]$theme$axis.line.x, "element_blank")
  expect_s3_class(three[[2L]]$theme$axis.text.x, "element_text")
  expect_s3_class(three[[3L]]$theme$axis.text.x, "element_text")
  expect_s3_class(three[[3L]]$theme$axis.text.y, "element_text")
  expect_s3_class(three[[2L]]$theme$axis.text.y, "element_blank")
  expect_input_error(plot(prediction, axes = "yes"), "axes")
})

test_that("the axes have two to four longitudes, also across the antimeridian", {
  panel <- function(longitudes, latitudes) {
    list(list(data = st_sf(geometry = st_sfc(
      lapply(seq_along(longitudes), function(i) {
        st_point(c(longitudes[[i]], latitudes[[i]]))
      }), crs = 4326))))
  }
  # North Carolina, where pretty(n = 3) leaves a single longitude
  carolina <- prediction_graticule_breaks(panel(c(-84.3, -75.5), c(34, 36.5)))
  expect_gte(length(carolina$x), 2L)
  expect_lte(length(carolina$x), 4L)
  expect_true(all(carolina$x >= -84.3 & carolina$x <= -75.5))
  # Fiji, across 180 degrees
  fiji <- prediction_graticule_breaks(panel(c(177, -178), c(-18, -16)))
  expect_gte(length(fiji$x), 2L)
  expect_true(all(abs(fiji$x) >= 177))
  expect_true(all(fiji$x >= -180 & fiji$x <= 180))
})

test_that("longitudes without room are left out when the map is drawn (#415)", {
  # The number of longitudes drawn on a PDF of the given width, each with its
  # side as a string of its own
  drawn <- function(map, width) {
    file <- withr::local_tempfile(fileext = ".pdf")
    grDevices::pdf(file, width = width, height = 3, compress = FALSE)
    print(map)
    grDevices::dev.off()
    sum(grepl("\\([EW]\\) Tj", readLines(file, warn = FALSE),
              useBytes = TRUE))
  }
  points <- st_sf(
    response_mean = c(0.1, 0.2, 0.3, 0.4),
    geometry = st_sfc(st_point(c(-11.4, 4.4)), st_point(c(-7.4, 4.4)),
                      st_point(c(-11.4, 8.5)), st_point(c(-7.4, 8.5)),
                      crs = 4326)
  )
  prediction <- structure(
    list(predictions = points, boundaries = NULL, boundary_summary = NULL,
         family = "binomial", summaries = "mean"),
    class = "RiskMap_prediction"
  )
  map <- plot(prediction, axes = TRUE)
  expect_identical(drawn(map, 5), 4L)
  narrow <- drawn(map, 1.4)
  expect_gte(narrow, 2L)
  expect_lt(narrow, 4L)

  # The labels read as those of sf, whatever the `digits` option.
  withr::local_options(digits = 3)
  plain <- function(labels) {
    gsub("scriptscriptstyle\\(\" \"\\)| |\\*|\"", "", labels)
  }
  box <- st_bbox(c(xmin = -180, ymin = -10, xmax = 180, ymax = 10), crs = 4326)
  written <- function(values) {
    plain(vapply(longitude_labels(values), deparse1, character(1)))
  }
  for (values in list(c(-10, 0, 9.5), c(34.05, 34.1, 34.15))) {
    graticule <- st_graticule(box, lon = values, lat = 0)
    expect_identical(written(values),
                     plain(graticule$degree_label[graticule$type == "E"]))
  }
  expect_identical(written(c(-180, 178, 180)),
                   c("180degree", "178degreeE", "180degree"))

  # A single location may have no round longitude to label.
  prediction$predictions <- points[1L, ]
  expect_no_error(ggplot2::ggplotGrob(plot(prediction, axes = TRUE)))
  expect_length(longitude_labels(numeric()), 0L)
})

test_that("a threshold is found whatever the rounding of its last bits", {
  thresholds <- seq(0.1, 0.5, 0.1)
  expect_false(0.3 %in% thresholds)
  prediction <- predict(
    gaussian_model, prediction_data, boundaries = st_sf(geometry = squares),
    aggregate = "mean", summaries = c("mean", "exceedance"),
    thresholds = thresholds, seed = 1, messages = FALSE
  )
  for (spatial_scale in c("location", "area", "both")) {
    values <- lapply(list(0.3, thresholds[3]), function(threshold) {
      map <- plot_prediction(prediction, summaries = "exceedance",
                             spatial_scale = spatial_scale,
                             thresholds = threshold)
      layers <- lapply(ggplot2::ggplot_build(map)$data, `[[`, "fill")
      unlist(layers)
    })
    expect_identical(values[[1]], values[[2]])
  }
  expect_identical(
    prediction_plot_data(prediction, "response", "exceedance", NULL,
                         0.3)$data$.prediction_value,
    prediction$predictions$response_exceedance_0.3
  )
  area <- prediction_plot_data(prediction, "response", "exceedance", "mean", 0.3)
  rows <- prediction$boundary_summary
  expect_identical(
    area$data$.prediction_value,
    rows$value[rows$quantity == "response" & rows$threshold %in% thresholds[3]]
  )
  expect_input_error(
    plot_prediction(prediction, summaries = "exceedance", thresholds = 0.31),
    "thresholds"
  )
  # The columns of the locations have thresholds of seven digits.
  third <- predict(gaussian_model, prediction_data, summaries = "exceedance",
                   thresholds = c(1 / 3, 2 / 3), seed = 1, messages = FALSE)
  expect_s3_class(plot(third, thresholds = 1 / 3), "ggplot")
})
