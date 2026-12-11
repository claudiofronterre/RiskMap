##' Map a RiskMap prediction
##'
##' Draws a publication-ready map from the location-level or polygon-level
##' output returned by [predict.RiskMap()]. `plot()` of a prediction does the
##' same.
##'
##' @param x The result of [predict.RiskMap()].
##' @param quantity Predictive quantity to display, such as `"response"`,
##'   `"spatial"`, `"link"`, `"fixed"` (the fixed-effect contribution), or the
##'   name of a target supplied through `transform` in [predict.RiskMap()].
##'   Several quantities can be supplied, for example
##'   `c("fixed", "spatial")`, and are arranged like several summaries. Supply
##'   several quantities, or several summaries or thresholds, not both.
##' @param summaries Summaries to display, such as `"mean"`, `"median"`,
##'   `"lower"`, `"upper"`, `"sd"`, `"cv"`, `"interval_width"`, or
##'   `"exceedance"`, as in [predict.RiskMap()]. When `NULL` (the default), the
##'   first summary requested in [predict.RiskMap()] is shown. Several
##'   summaries are arranged in two columns, or one per row when
##'   `spatial_scale = "both"`.
##'   Ignored for `"fixed"` and `"offset"`, which have a single value.
##' @param spatial_scale Spatial scale to display. `"auto"` (the default) shows
##'   the polygon summaries when [predict.RiskMap()] was given `boundaries`,
##'   and the location-level predictions otherwise. `"location"` and `"area"`
##'   select one scale, and `"both"` draws them side by side with a shared
##'   colour scale.
##' @param aggregate Within-polygon aggregation to display at the area scale,
##'   such as `"mean"` or `"sum"`. When `NULL`, the first aggregation
##'   calculated is used.
##' @param thresholds For exceedance maps, the response-scale thresholds to
##'   display, among those given to [predict.RiskMap()]. They may be omitted
##'   when only one threshold was calculated. Several thresholds give one map
##'   each, arranged like several summaries.
##' @param palette Colour palette. `NULL` selects a default that depends on
##'   what the map shows: a calm-to-alarm sequential palette for predicted
##'   levels, a single-hue purple palette for absolute uncertainty (`"sd"`,
##'   `"interval_width"`), a single-hue green palette for the coefficient of
##'   variation (`"cv"`), which is relative to the mean, a blue-to-red palette
##'   centred at 0.5 for exceedance probabilities, and a palette centred at
##'   zero for signed effects such as `"spatial"` and `"link"`. A character vector of colours or the name of an
##'   HCL palette accepted by [grDevices::hcl.colors()] can be supplied. Prefix
##'   a named palette with `"-"` to reverse it, for example `"-Viridis"`.
##' @param limits Optional two-element numeric vector fixing the colour limits.
##'   By default, limits adapt to the values displayed. Supply the same limits
##'   when separate maps must be compared directly. Exceedance probabilities
##'   always use limits from 0 to 1.
##' @param breaks Optional increasing numeric vector of class boundaries. When
##'   supplied, values are shown in classes, for example programme thresholds
##'   such as `c(0, 0.05, 0.1, 0.2, 1)`.
##' @param north_arrow `TRUE` to add a north arrow, which needs the ggspatial
##'   package, or the corner of the map to put it in, `"tr"`, `"tl"`, `"br"`
##'   or `"bl"`. With `TRUE` it goes in the top-right corner, unless the map
##'   leaves more room in another. Defaults to `FALSE`.
##' @param scale_bar `TRUE` to add a scale bar, which needs the ggspatial
##'   package, or the corner of the map to put it in, as for `north_arrow`.
##'   With `TRUE` it goes in the bottom-left corner, unless the map covers
##'   more of that corner than of another. Defaults to `FALSE`.
##' @param axes Logical. Label the axes with longitude and latitude, with
##'   ticks and axis lines. Defaults to `FALSE`.
##' @param ... For `plot()`, the arguments of `plot_prediction()`. For
##'   `plot_prediction()`, arguments passed to the ggplot2 fill scale, for
##'   example `transform = "sqrt"` for skewed values.
##'
##' @details
##' The legend title names the mapped quantity and is the only title. For
##' binomial models the response is labelled as prevalence and for Poisson
##' and negative binomial models as a rate. Probabilities are labelled as percentages. The title can
##' be replaced with `labs(fill = ...)`.
##'
##' Grid cells created by [create_grid()] are drawn as squares clipped to the
##' grid's study boundary, and the boundary itself is outlined. Maps are ordinary `ggplot` objects drawn with
##' [ggplot2::geom_sf()], so further `sf` layers, such as survey locations,
##' can be added in any coordinate reference system.
##'
##' When `spatial_scale = "both"`, the two scales are drawn side by side,
##' locations first, and share one colour scale so that colours mean the same
##' in both panels. This requires an aggregation on
##' the same scale as the locations (`"mean"`, `"median"`, `"min"` or
##' `"max"`).
##'
##' Outlines of the `boundaries` supplied to [predict.RiskMap()] are drawn
##' automatically on location-level maps.
##'
##' A figure has one north arrow and one scale bar. With several maps, the
##' arrow is on the map at the top right of the figure and the scale bar on
##' the map at its bottom left, and with both scales the arrow is on the areas
##' and the scale bar on the locations. Their size is a fraction of the
##' shorter side of the map, so that they keep their proportions whatever its
##' shape and size, except that the arrow is at least 0.8 cm high, to stay
##' legible on small maps. With `axes = TRUE`, three or four longitudes and
##' latitudes are labelled where the range of the map allows, and with several
##' maps only on the outer ones, the latitudes on the left and the longitudes
##' at the bottom. Labels too close together at the size the figure is drawn
##' are left out, and a larger figure shows them.
##'
##' @return A `ggplot` object. When several quantities, summaries or
##'   thresholds are requested, a `patchwork` object combining one `ggplot`
##'   per map.
##' @examples
##' data(italy_sim)
##' example_data <- italy_sim[1:50, ]
##' fit <- glgpm(y ~ gp(), data = example_data, family = "gaussian",
##'              messages = FALSE)
##' areas <- sf::st_sf(geometry = sf::st_make_grid(example_data, n = c(2, 1)))
##' prediction <- predict(fit, newdata = example_data, boundaries = areas,
##'                       aggregate = "mean", messages = FALSE)
##' plot_prediction(prediction)
##' plot_prediction(prediction, spatial_scale = "both")
##' # The same map
##' plot(prediction)
##' @export
plot_prediction <- function(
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
    ...) {
  check_supplied(x)
  check_plot_object(x, "RiskMap_prediction", "plot_prediction", "predict")
  # `summary` is not a prefix of `summaries`, so the old name would reach the
  # fill scale through `...`.
  if ("summary" %in% names(match.call(expand.dots = FALSE)$...)) {
    abort_input("{.arg summary} is now {.arg summaries}, as in {.fn predict}.", arg = "summary")
  }
  spatial_scale <- match_choice(spatial_scale)
  spatial_scale_given <- !identical(spatial_scale, "auto")
  north_arrow <- check_map_corner(north_arrow, "north_arrow")
  scale_bar <- check_map_corner(scale_bar, "scale_bar")
  check_plot_flag(axes, "axes")
  if (!isFALSE(north_arrow) || !isFALSE(scale_bar)) {
    rlang::check_installed("ggspatial",
                           reason = "to draw a north arrow or a scale bar.")
  }
  if (!is.character(quantity) || !length(quantity) || anyNA(quantity) ||
      anyDuplicated(quantity)) {
    abort_input("{.arg quantity} must be distinct names of predicted quantities.", arg = "quantity")
  }
  if (!is.null(thresholds) &&
      (!is.numeric(thresholds) || !length(thresholds) || anyNA(thresholds) ||
         anyDuplicated(thresholds))) {
    abort_input("{.arg thresholds} must be distinct numbers.", arg = "thresholds")
  }
  if (length(quantity) > 1L &&
      (length(summaries) > 1L || length(thresholds) > 1L)) {
    several <- if (length(summaries) > 1L) "summaries" else "thresholds"
    abort_input("Give several quantities or several {several}, not both.", arg = several)
  }
  if (length(quantity) == 1L) {
    if (quantity %in% c("fixed", "offset")) {
      summaries <- "estimate"
    } else if (is.null(summaries)) {
      summaries <- default_prediction_summary(x)
    }
    if (!is.character(summaries) || !length(summaries) || anyNA(summaries) ||
        anyDuplicated(summaries)) {
      abort_input("{.arg summaries} must be distinct names of summaries.", arg = "summaries")
    }
    if (!is.null(thresholds) && !"exceedance" %in% summaries) {
      abort_input("{.arg thresholds} is used only when {.arg summaries} includes {.val exceedance}.", arg = "thresholds")
    }
  }

  # One map for each quantity, or for each summary and each threshold of an
  # exceedance map.
  maps <- if (length(quantity) > 1L) {
    lapply(quantity, function(one_quantity) {
      list(quantity = one_quantity, summaries = summaries,
           thresholds = thresholds)
    })
  } else {
    unlist(lapply(summaries, function(one_summary) {
      shown <- if (identical(one_summary, "exceedance")) thresholds
      if (length(shown) > 1L) {
        lapply(shown, function(one_threshold) {
          list(quantity = quantity, summaries = one_summary,
               thresholds = one_threshold)
        })
      } else {
        list(list(quantity = quantity, summaries = one_summary,
                  thresholds = shown))
      }
    }), recursive = FALSE)
  }
  if (length(maps) > 1L) {
    # Maps carry their legend on top, so two columns keep them readable.
    layout_columns <- if (spatial_scale == "both") 1L else
      min(2L, length(maps))
    n_maps <- length(maps)
    # One arrow and one scale bar serve the figure, the arrow on the map at
    # its top right and the scale bar on the map at its bottom left.
    arrow_map <- layout_columns
    scale_map <- (ceiling(n_maps / layout_columns) - 1L) * layout_columns + 1L
    maps <- lapply(seq_len(n_maps), function(index) {
      map <- maps[[index]]
      one <- plot_prediction(
        x, quantity = map$quantity, summaries = map$summaries,
        spatial_scale = spatial_scale, aggregate = aggregate,
        thresholds = map$thresholds, palette = palette, limits = limits,
        breaks = breaks,
        north_arrow = if (index == arrow_map) north_arrow else FALSE,
        scale_bar = if (index == scale_map) scale_bar else FALSE,
        axes = axes, ...
      )
      # Axes only at the outer edges of the figure, latitudes on the maps of
      # the first column and longitudes on those with no map below them.
      if (axes && (index - 1L) %% layout_columns != 0L) {
        one <- one + theme(axis.text.y = element_blank(),
                           axis.ticks.y = element_blank(),
                           axis.line.y = element_blank())
      }
      if (axes && index + layout_columns <= n_maps) {
        one <- one + theme(axis.text.x = element_blank(),
                           axis.ticks.x = element_blank(),
                           axis.line.x = element_blank())
      }
      one
    })
    # Side margins keep neighbouring legends apart at book and report widths.
    return(patchwork::wrap_plots(maps, ncol = layout_columns) &
             theme(plot.margin = margin(4, 14, 4, 14)))
  }
  summary <- summaries
  threshold <- thresholds

  has_areas <- !is.null(x$boundaries) && !is.null(x$boundary_summary)
  if (spatial_scale == "auto") {
    spatial_scale <- if (has_areas || !is.null(aggregate)) "area" else
      "location"
  }
  if (spatial_scale %in% c("area", "both") && !has_areas) {
    # An aggregation asked for on a prediction without areas is the mistake
    # when `spatial_scale` was left to choose itself.
    if (spatial_scale_given) {
      abort_input("{.arg x} has no summaries over {.arg boundaries}, so {.arg spatial_scale} can't be {.val {spatial_scale}}.", arg = "spatial_scale")
    }
    abort_input("{.arg x} has no summaries over {.arg boundaries}, so {.arg aggregate} can't be used.", arg = "aggregate")
  }
  if (spatial_scale %in% c("area", "both")) {
    aggregate <- select_prediction_plot_value(
      aggregate %||% unique(x$boundary_summary$aggregate)[[1L]],
      unique(x$boundary_summary$aggregate), "aggregate"
    )
  }
  if (spatial_scale == "both" &&
      !aggregate %in% c("mean", "median", "min", "max")) {
    same_scale <- c("mean", "median", "min", "max")
    abort_input("{.arg aggregate} must be {.or {.val {same_scale}}} when {.arg spatial_scale} is {.val both}, so that areas and locations share a scale.", arg = "aggregate")
  }

  panels <- list()
  if (spatial_scale %in% c("location", "both")) {
    panels$location <- prediction_plot_data(x, quantity, summary, NULL,
                                            threshold)
  }
  if (spatial_scale %in% c("area", "both")) {
    panels$area <- prediction_plot_data(x, quantity, summary, aggregate,
                                        threshold)
  }
  threshold <- panels[[1L]]$threshold
  role <- prediction_plot_role(quantity, summary)
  probability <- prediction_is_probability(x, quantity, summary) &&
    (spatial_scale == "location" ||
       aggregate %in% c("mean", "median", "min", "max") ||
       identical(summary, "exceedance"))

  values <- unlist(lapply(panels, function(panel) {
    panel$data$.prediction_value
  }), use.names = FALSE)
  if (role == "evidence" && !is.null(limits) &&
      !identical(as.numeric(limits), c(0, 1))) {
    riskmap_warn("{.arg limits} is ignored, because exceedance probabilities always use limits from 0 to 1.")
  }
  limits <- check_plot_limits(limits)
  breaks <- check_plot_breaks(breaks)
  # Default limits end on round values so the legend labels both ends.
  colour_limits <- switch(
    role,
    evidence = c(0, 1),
    signed = limits %||%
      (c(-1, 1) * max(abs(pretty(range(values, na.rm = TRUE), n = 4)))),
    limits %||% range(pretty(range(values, na.rm = TRUE), n = 4))
  )
  colours <- if (is.null(palette)) prediction_role_palette(role) else
    prediction_plot_palette(palette)

  facet_labels <- c(location = "Locations",
                    area = paste("Area", aggregate %||% ""))
  map <- ggplot()
  facet_levels <- unname(facet_labels[names(panels)])
  for (scale_name in names(panels)) {
    map <- add_prediction_layer(map, x, panels[[scale_name]],
                                facet_labels[[scale_name]], facet_levels)
  }
  if (length(panels) > 1L) {
    map <- map + facet_wrap(~ .spatial_scale, nrow = 1L)
  }

  map <- map + prediction_fill_scale(
    colours = colours, limits = colour_limits, values = values,
    breaks = breaks, role = role, probability = probability,
    ...
  ) +
    # Set through labs() so that users can replace it with labs(fill = ...).
    labs(fill = prediction_legend_title(
      x, quantity, summary, threshold,
      if (spatial_scale == "area") aggregate
    )) +
    theme_void() +
    theme(
      legend.position = "top",
      legend.justification = "center",
      strip.text = element_blank()
    )
  if (axes) {
    # coord_sf() reads the breaks of the position scales as longitudes and
    # latitudes.
    graticule <- prediction_graticule_breaks(panels)
    # Labels too close together at the size the map is drawn are left out,
    # and their ticks stay.
    labels_apart <- guide_axis(check.overlap = TRUE)
    map <- map +
      scale_x_continuous(breaks = graticule$x, labels = longitude_labels,
                         guide = labels_apart) +
      scale_y_continuous(breaks = graticule$y, guide = labels_apart)
    axis_colour <- "grey30"
    map <- map + theme(
      axis.text = element_text(size = 7.5, colour = axis_colour),
      axis.text.x = element_text(margin = margin(t = 2)),
      axis.text.y = element_text(hjust = 1, margin = margin(r = 2)),
      axis.ticks = element_line(colour = axis_colour, linewidth = 0.3),
      axis.ticks.length = unit(2, "pt"),
      axis.line.x = element_line(colour = axis_colour, linewidth = 0.3),
      axis.line.y = element_line(colour = axis_colour, linewidth = 0.3),
      # Keeps the longitudes of neighbouring panels apart, and the labels at
      # the edges of the figure whole.
      panel.spacing = unit(1, "lines"),
      plot.margin = margin(4, 8, 4, 8)
    )
  }
  # With both scales, one arrow and one scale bar serve the two panels, at the
  # outer corners of the figure.
  facet <- function(position) {
    if (length(panels) > 1L) {
      data.frame(.spatial_scale = factor(facet_levels[[position]],
                                         levels = facet_levels))
    }
  }
  corners <- prediction_map_corners(map, north_arrow, scale_bar,
                                     same_panel = length(panels) == 1L)
  # Sizes are fractions of the shorter side of the panel ("snpc"), so that
  # the arrow and the bar keep their proportions on any map. The arrow has a
  # least size, because its "N" has a fixed size and would cover the arrow on
  # the small panels of a figure of several maps.
  pad <- unit(0.025, "snpc")
  if (!isFALSE(north_arrow)) {
    map <- map + ggspatial::annotation_north_arrow(
      data = facet(length(facet_levels)), location = corners$north_arrow,
      which_north = "true", height = max(unit(0.1, "snpc"), unit(0.8, "cm")),
      width = max(unit(0.065, "snpc"), unit(0.52, "cm")),
      pad_x = pad, pad_y = pad,
      style = ggspatial::north_arrow_orienteering(line_width = 0.6,
                                                  text_size = 7)
    )
  }
  if (!isFALSE(scale_bar)) {
    map <- map + ggspatial::annotation_scale(
      data = facet(1L), location = corners$scale_bar, width_hint = 0.22,
      height = unit(0.018, "snpc"), pad_x = pad, pad_y = pad,
      text_cex = 0.6, line_width = 0.5
    )
  }
  map
}

#' Longitudes and latitudes labelled on the axes of a map, two to four of
#' each where the range allows, within the range of the predictions
#'
#' Longitudes of a map that crosses the antimeridian are found from 0 to 360
#' degrees and given back from -180 to 180.
#' @noRd
prediction_graticule_breaks <- function(panels) {
  geometry <- do.call(c, lapply(panels, function(panel) {
    sf::st_transform(sf::st_geometry(panel$data), 4326)
  }))
  box <- sf::st_bbox(geometry)
  longitudes <- c(box[["xmin"]], box[["xmax"]])
  if (diff(longitudes) > 180) {
    shifted <- sf::st_bbox(sf::st_shift_longitude(geometry))
    if (shifted[["xmax"]] - shifted[["xmin"]] < diff(longitudes)) {
      longitudes <- c(shifted[["xmin"]], shifted[["xmax"]])
    }
  }
  x <- graticule_axis_breaks(longitudes[[1L]], longitudes[[2L]])
  list(x = (x + 180) %% 360 - 180 + 360 * (x == 180),
       y = graticule_axis_breaks(box[["ymin"]], box[["ymax"]]))
}

#' Round values within a range, three or four where `pretty()` finds them,
#' otherwise every second or third of a longer sequence, otherwise two,
#' otherwise those there are
#' @noRd
graticule_axis_breaks <- function(from, to) {
  options <- lapply(2:8, function(n) {
    candidates <- pretty(c(from, to), n = n)
    candidates[candidates >= from & candidates <= to]
  })
  counts <- lengths(options)
  found <- which(counts %in% 3:4)
  if (length(found)) return(options[[found[[1L]]]])
  # pretty() can jump from one value in the range to five or more.
  longer <- which(counts > 4L)
  if (length(longer)) {
    values <- options[[longer[[1L]]]]
    return(values[seq(1L, length(values), by = ceiling(length(values) / 4))])
  }
  found <- which(counts == 2L)
  if (length(found)) return(options[[found[[1L]]]])
  options[[which.max(counts)]]
}

#' Longitudes as plotmath, written as sf writes them, with half a space on
#' each side, so that two labels a space apart or less count as overlapping
#' @noRd
longitude_labels <- function(values) {
  if (!length(values)) return(character())
  side <- c("*W", "", "*E")[sign(values) + 2]
  side[abs(values) == 180] <- ""
  space <- 'scriptscriptstyle(" ")'
  # Ten digits whatever the `digits` option
  degrees <- format(abs(values), digits = 10, trim = TRUE)
  parse(text = paste0(space, '*"', degrees, '"*degree', side, "*", space),
        keep.source = FALSE)
}

#' The corners of a map for its north arrow and scale bar
#'
#' A corner given by the user is kept. Otherwise the arrow goes in the top
#' right and the scale bar in the bottom left, unless the map covers more of
#' that corner than of another, measured on a box the size of the arrow or of
#' the bar and its label. Among corners alike for the arrow, the one with most
#' room around it wins, since the arrow has a least size and takes more of a
#' small panel. On one panel the bar avoids the arrow's corner.
#' @noRd
prediction_map_corners <- function(map, north_arrow, scale_bar, same_panel) {
  corners <- list(north_arrow = north_arrow, scale_bar = scale_bar)
  if (!isTRUE(north_arrow) && !isTRUE(scale_bar)) return(corners)
  footprint <- prediction_map_footprint(map)
  box <- sf::st_bbox(footprint)
  width <- box[["xmax"]] - box[["xmin"]]
  height <- box[["ymax"]] - box[["ymin"]]
  side <- map_shorter_side(box)
  if (isTRUE(north_arrow)) {
    taken <- if (same_panel && is.character(scale_bar)) scale_bar
    corners$north_arrow <- emptiest_map_corner(footprint, 0.115 * side,
                                               0.15 * side, "tr", taken,
                                               room = 2)
  }
  if (isTRUE(scale_bar)) {
    taken <- if (same_panel && !isFALSE(north_arrow)) corners$north_arrow
    corners$scale_bar <- emptiest_map_corner(footprint,
                                             0.35 * max(width, side),
                                             0.09 * side, "bl", taken)
  }
  corners
}

#' The area a map draws, as one geometry in the coordinates of its first
#' layer, which are those of the panel, with points given a small area
#'
#' The coordinate reference system is dropped, so that areas and
#' intersections are planar in the coordinates the panel shows, also in
#' longitude and latitude, without s2 or lwgeom.
#' @noRd
prediction_map_footprint <- function(map) {
  layers <- Filter(function(layer) inherits(layer$data, "sf"), map$layers)
  crs <- sf::st_crs(layers[[1L]]$data)
  geometry <- do.call(c, lapply(layers, function(layer) {
    sf::st_transform(sf::st_geometry(layer$data), crs)
  }))
  geometry <- sf::st_set_crs(geometry, NA)
  is_point <- sf::st_geometry_type(geometry) %in% c("POINT", "MULTIPOINT")
  if (any(is_point)) {
    radius <- 0.01 * map_shorter_side(sf::st_bbox(geometry))
    geometry[is_point] <- sf::st_buffer(geometry[is_point], radius)
  }
  sf::st_union(sf::st_make_valid(geometry))
}

#' The shorter side of a map's box, or its longer side when the map is a
#' line, as for points in a row, or 1 for a single point
#' @noRd
map_shorter_side <- function(box) {
  sides <- c(box[["xmax"]] - box[["xmin"]], box[["ymax"]] - box[["ymin"]])
  if (min(sides) > 0) return(min(sides))
  if (max(sides) > 0) max(sides) else 1
}

#' The corner of a map whose box of the given size it covers least. Ties go to
#' the corner whose box `room` times as large it covers least, then to the
#' preferred corner.
#' @noRd
emptiest_map_corner <- function(footprint, width, height, preferred,
                                taken = NULL, room = 1) {
  box <- sf::st_bbox(footprint)
  candidates <- setdiff(unique(c(preferred, "tr", "tl", "br", "bl")), taken)
  covered <- function(corner, width, height) {
    x <- if (endsWith(corner, "r")) box[["xmax"]] - c(width, 0) else
      box[["xmin"]] + c(0, width)
    y <- if (startsWith(corner, "t")) box[["ymax"]] - c(height, 0) else
      box[["ymin"]] + c(0, height)
    area <- sf::st_as_sfc(sf::st_bbox(c(xmin = x[[1L]], ymin = y[[1L]],
                                        xmax = x[[2L]], ymax = y[[2L]]),
                                      crs = sf::st_crs(footprint)))
    inside <- sf::st_intersection(area, footprint)
    round(sum(as.numeric(sf::st_area(inside))) /
            as.numeric(sf::st_area(area)), 2)
  }
  boxes <- vapply(candidates, covered, numeric(1), width, height)
  around <- vapply(candidates, covered, numeric(1), room * width,
                   room * height)
  candidates[[order(boxes, around)[[1L]]]]
}

##' @rdname plot_prediction
##' @method plot RiskMap_prediction
##' @export
plot.RiskMap_prediction <- function(x, ...) plot_prediction(x, ...)

##' Print a RiskMap prediction
##'
##' Lists the predicted quantities, summaries and spatial scales stored in the
##' object, and how to map them.
##'
##' @param x A `RiskMap_prediction` object.
##' @param ... Not used, and an error if given, so that a misspelt argument
##'   is not ignored.
##' @return `x`, invisibly.
##' @method print RiskMap_prediction
##' @export
print.RiskMap_prediction <- function(x, ...) {
  check_dots_unused(...)
  out_print(format_prediction(x))
  invisible(x)
}

#' The lines that print a prediction
#' @noRd
format_prediction <- function(x) {
  where <- paste0(out_count(nrow(x$predictions), "location"),
                  if (!is.null(x$boundaries)) {
                    paste(" and", out_count(nrow(x$boundaries), "area"))
                  })
  model <- if (!is.null(x$family)) {
    paste0(model_title(fit_traits(x)), describe_link(x$link), " of ",
           prediction_quantity_label(x, "response"), ", at ")
  } else {
    "At "
  }
  draws <- if (!is.null(x$joint)) {
    paste0(", with ", if (isTRUE(x$joint)) "joint" else "marginal", " draws")
  }
  # The components have no exceedance probabilities and no CV.
  components <- if (!length(x$summaries) ||
                    any(!x$summaries %in% c("cv", "exceedance"))) {
    c("link", "spatial")
  }
  quantities <- unique(c("response", x$transform, components))
  settings <- c(
    Quantities = paste(quantities, collapse = ", "),
    Summaries = if (length(x$summaries)) paste(x$summaries, collapse = ", "),
    "Exceedance thresholds" = if (length(x$thresholds)) {
      paste(x$thresholds, collapse = ", ")
    },
    "Area aggregations" = if (length(x$aggregate)) {
      paste(x$aggregate, collapse = ", ")
    }
  )
  summary <- default_prediction_summary(x)
  map <- paste0("`plot(x, summaries = \"", summary, "\"",
                if (identical(summary, "exceedance") &&
                    length(x$thresholds) > 1L) {
                  paste0(", thresholds = ", x$thresholds[1L])
                },
                ")` maps it",
                if (!is.null(x$boundaries)) {
                  ", and `spatial_scale = \"both\"` adds the areas"
                }, ".")
  c(out_rule("Prediction"),
    out_text(paste0(model, where, draws, ".")),
    "",
    out_pairs(names(settings), settings),
    "",
    out_bullets(c(i = map)))
}

#' First summary requested in predict(), used as the default map
#' @noRd
default_prediction_summary <- function(x) {
  if (length(x$summaries)) return(x$summaries[[1L]])
  "mean"
}

#' Add the layer for one spatial scale to a prediction map
#'
#' `show_legend = TRUE` draws legend keys for every level the fill scale
#' keeps, including levels absent from the data, which ggplot2 otherwise
#' leaves blank.
#' @noRd
add_prediction_layer <- function(map, x, panel, facet_label, facet_levels,
                                 show_legend = NA) {
  facet_label <- factor(facet_label, levels = facet_levels)
  data <- panel$data
  if (isTRUE(panel$polygon)) {
    data$.spatial_scale <- facet_label
    return(map + geom_sf(
      data = data, aes(fill = .data$.prediction_value),
      colour = "black", linewidth = 0.16, inherit.aes = FALSE,
      show.legend = show_legend
    ))
  }
  metadata <- attr(data, "grid_metadata", exact = TRUE)
  if (!is.null(metadata) && identical(metadata$cell_shape, "square")) {
    map <- map + geom_sf(
      data = prediction_cells(data, metadata, facet_label),
      aes(fill = .data$.prediction_value), colour = NA, inherit.aes = FALSE,
      show.legend = show_legend
    )
    if (!is.null(metadata$boundary)) {
      # The study boundary marks where the clipped cells end.
      study_area <- st_sf(.spatial_scale = facet_label,
                          geometry = st_geometry(metadata$boundary))
      map <- map + geom_sf(data = study_area, fill = NA, colour = "grey20",
                           linewidth = 0.3, inherit.aes = FALSE)
    }
  } else {
    data$.spatial_scale <- facet_label
    # A border of colour NA would count as a missing value, and ggplot2
    # would drop every point, so the border is transparent instead.
    map <- map + geom_sf(
      data = data, aes(fill = .data$.prediction_value),
      shape = 21, colour = "transparent", size = 1.8, inherit.aes = FALSE,
      show.legend = show_legend
    )
  }
  if (!is.null(x$boundaries)) {
    outlines <- st_sf(.spatial_scale = facet_label,
                      geometry = st_geometry(x$boundaries))
    map <- map + geom_sf(data = outlines, fill = NA, colour = "black",
                         linewidth = 0.16, inherit.aes = FALSE)
  }
  map
}

#' Square grid cells as polygons, clipped to the grid's study boundary
#' @noRd
prediction_cells <- function(data, metadata, facet_label) {
  grid_crs <- st_crs(metadata$grid_crs)
  centres <- st_transform(st_geometry(data), grid_crs)
  cells <- st_buffer(centres, dist = metadata$cellsize / 2,
                     endCapStyle = "SQUARE")
  cells <- st_sf(.prediction_value = data$.prediction_value,
                 .spatial_scale = facet_label, geometry = cells)
  if (!is.null(metadata$boundary)) {
    boundary <- st_transform(metadata$boundary, grid_crs)
    cells <- suppressWarnings(st_intersection(cells, boundary))
    # Cells that only touch the boundary leave lines or points; keep areas.
    cells <- suppressWarnings(st_collection_extract(cells, "POLYGON"))
    cells <- cells[!st_is_empty(cells), ]
  }
  cells
}

#' Fill scale for a prediction map
#' @noRd
prediction_fill_scale <- function(colours, limits, values, breaks, role,
                                  probability, ...) {
  range_values <- limits %||% range(values, na.rm = TRUE)
  labels <- if (probability) {
    accuracy <- if (diff(range_values) >= 0.05) 1 else 0.1
    scales::label_percent(accuracy = accuracy)
  } else {
    function(value) {
      sub("^-", "\u2212", format(value, trim = TRUE, drop0trailing = TRUE))
    }
  }
  guide_theme <- theme(
    legend.key.width = unit(105, "pt"),
    legend.key.height = unit(7, "pt"),
    legend.ticks = element_blank(),
    legend.frame = element_rect(colour = "grey45", linewidth = 0.35),
    legend.title = element_text(hjust = 0.5, size = 9),
    legend.text = element_text(size = 7.5)
  )

  if (!is.null(breaks)) {
    n_classes <- length(breaks) - 1L
    class_colours <- colours[round(seq(1, length(colours),
                                       length.out = n_classes))]
    midpoints <- (utils::head(breaks, -1L) + utils::tail(breaks, -1L)) / 2
    positions <- (midpoints - breaks[[1L]]) / diff(range(breaks))
    return(scale_fill_stepsn(
      colours = c(class_colours[[1L]], class_colours,
                  class_colours[[n_classes]]),
      values = c(0, positions, 1),
      limits = range(breaks), breaks = breaks, labels = labels,
      oob = scales::oob_squish, na.value = "grey90",
      guide = guide_coloursteps(title.position = "top",
                                direction = "horizontal",
                                theme = guide_theme),
      ...
    ))
  }

  scale_breaks <- if (role == "evidence") seq(0, 1, by = 0.25) else {
    candidates <- pretty(range_values, n = 4)
    candidates[candidates >= range_values[[1L]] &
                 candidates <= range_values[[2L]]]
  }
  scale_fill_gradientn(
    colours = colours, limits = limits, breaks = scale_breaks,
    labels = labels, oob = scales::oob_squish, na.value = "grey90",
    guide = guide_colourbar(title.position = "top", direction = "horizontal",
                            theme = guide_theme),
    ...
  )
}

#' Select and align the values requested from a prediction object
#' @noRd
prediction_plot_data <- function(x, quantity, summary, aggregate,
                                 threshold) {
  if (!is.character(quantity) || length(quantity) != 1L || is.na(quantity) ||
      !nzchar(quantity)) {
    abort_input("{.arg quantity} must be a single non-empty string.", arg = "quantity")
  }
  if (!is.character(summary) || length(summary) != 1L || is.na(summary) ||
      !nzchar(summary)) {
    abort_input("{.arg summaries} must be a single non-empty string.", arg = "summaries")
  }

  if (!is.null(aggregate)) {
    candidates <- x$boundary_summary[
      x$boundary_summary$aggregate == aggregate &
        x$boundary_summary$quantity == quantity &
        x$boundary_summary$summary == summary, , drop = FALSE
    ]
    if (!nrow(candidates)) {
      abort_input("{.arg x} has no summary {.val {summary}} of {.val {quantity}} aggregated by {.val {aggregate}}.", arg = "quantity")
    }
    if (identical(summary, "exceedance")) {
      threshold <- select_prediction_threshold(
        threshold, unique(candidates$threshold)
      )
      candidates <- candidates[candidates$threshold == threshold, ,
                               drop = FALSE]
    } else if (!is.null(threshold)) {
      abort_input("{.arg thresholds} is used only when {.arg summaries} includes {.val exceedance}.", arg = "thresholds")
    }
    values <- rep(NA_real_, nrow(x$boundaries))
    values[candidates$boundary_id] <- candidates$value
    data <- x$boundaries
    data$.prediction_value <- values
    return(list(data = data, polygon = TRUE, threshold = threshold))
  }

  column <- if (quantity %in% c("fixed", "offset")) {
    quantity
  } else if (identical(summary, "exceedance")) {
    available <- grep(
      paste0("^", quantity, "_exceedance_"), names(x$predictions), value = TRUE
    )
    if (!length(available)) {
      abort_input("{.arg x} has no exceedance probabilities of {.val {quantity}}.", arg = "quantity")
    }
    available_thresholds <- as.numeric(sub(
      paste0("^", quantity, "_exceedance_"), "", available
    ))
    threshold <- select_prediction_threshold(threshold, available_thresholds)
    available[[match(threshold, available_thresholds)]]
  } else {
    if (!is.null(threshold)) {
      abort_input("{.arg thresholds} is used only when {.arg summaries} includes {.val exceedance}.", arg = "thresholds")
    }
    paste(quantity, summary, sep = "_")
  }
  if (!column %in% names(x$predictions)) {
    abort_input("{.arg x} has no prediction column {.val {column}}.", arg = "quantity")
  }
  data <- x$predictions
  data$.prediction_value <- data[[column]]
  list(data = data, polygon = FALSE, threshold = threshold)
}

#' Choose an unambiguous aggregation or threshold
#' @noRd
select_prediction_plot_value <- function(value, available, argument) {
  available <- available[!is.na(available)]
  if (is.null(value)) {
    if (length(available) != 1L) {
      abort_input("{.arg {argument}} must be given, as one of {.or {.val {available}}}.", arg = argument)
    }
    return(available[[1L]])
  }
  if (length(value) != 1L || is.na(value) || !value %in% available) {
    abort_input("{.arg {argument}} must be one of {.or {.val {available}}}.", arg = argument)
  }
  value
}

#' Choose a threshold among those of the prediction
#'
#' The nearest one, when it differs from `value` by rounding only, as
#' `seq(0.1, 0.5, 0.1)[3]` from 0.3, or as a threshold from its label in the
#' names of the columns, which has seven digits.
#' @noRd
select_prediction_threshold <- function(value, available) {
  if (is.numeric(value) && length(value) == 1L && is.finite(value)) {
    nearest <- available[which.min(abs(available - value))]
    if (length(nearest) &&
        abs(nearest - value) <= 1e-6 * max(abs(nearest), abs(value))) {
      return(nearest)
    }
  }
  select_prediction_plot_value(value, available, "thresholds")
}

#' What a map shows, which determines its default colours
#' @noRd
prediction_plot_role <- function(quantity, summary) {
  if (identical(summary, "exceedance")) return("evidence")
  if (identical(summary, "cv")) return("relative")
  if (summary %in% c("sd", "interval_width")) return("uncertainty")
  if (quantity %in% c("spatial", "link", "nugget", "random_effects",
                      "fixed", "offset")) {
    return("signed")
  }
  "level"
}

#' Default colours for each kind of map
#' @noRd
prediction_role_palette <- function(role) {
  neutral <- "#EFEBE4"
  switch(
    role,
    level = .riskmap_mist_ember,
    evidence = grDevices::colorRampPalette(
      c("#2166AC", "#8FB3D6", neutral, "#DE9585", "#B2182B")
    )(256L),
    uncertainty = rev(grDevices::hcl.colors(256L, "Purples 3"))[24:256],
    # The coefficient of variation is relative to the mean, and its own hue
    # keeps it from being read as the absolute uncertainty beside it.
    relative = rev(grDevices::hcl.colors(256L, "Greens 3"))[24:256],
    # Teal and orange stay apart in red-green colour blindness, with the same
    # lightness on both sides of zero.
    signed = grDevices::colorRampPalette(
      c("#00857F", "#7DBFB9", neutral, "#E0A886", "#C05A1E")
    )(256L)
  )
}

#' Resolve user-supplied prediction-map colours
#' @noRd
prediction_plot_palette <- function(palette) {
  if (is.null(palette)) return(.riskmap_mist_ember)
  if (!is.character(palette) || !length(palette) || anyNA(palette)) {
    abort_input("{.arg palette} must be the name of an HCL palette or a vector of colours.", arg = "palette")
  }
  if (length(palette) > 1L) {
    tryCatch(grDevices::col2rgb(palette), error = function(error) {
      abort_input("{.arg palette} has an invalid colour.", arg = "palette", parent = error)
    })
    return(palette)
  }
  reverse <- startsWith(palette, "-")
  name <- if (reverse) substring(palette, 2L) else palette
  colours <- tryCatch(
    grDevices::hcl.colors(256L, palette = name),
    error = function(error) {
      abort_input(c("{.arg palette} must name an HCL palette, and {.val {name}} doesn't.", "i" = "See {.fn grDevices::hcl.pals} for the names."), arg = "palette")
    }
  )
  if (reverse) rev(colours) else colours
}

#' Scientific name of a predicted quantity
#' @noRd
prediction_quantity_label <- function(x, quantity) {
  if (identical(quantity, "response")) {
    family_quantity <- fit_traits(x)$response_quantity
    if (!is.null(family_quantity)) return(family_quantity)
    response_name <- x$response_name
    if (length(response_name) == 1L && !is.na(response_name)) {
      return(response_name)
    }
    return("response")
  }
  switch(quantity,
         spatial = "spatial effect",
         fixed = "fixed effects",
         offset = "offset",
         link = "linear predictor",
         nugget = "nugget effect",
         random_effects = "random effects",
         gsub("_", " ", quantity, fixed = TRUE))
}

#' Whether a summary is a probability, labelled as a percentage
#' @noRd
prediction_is_probability <- function(x, quantity, summary) {
  identical(summary, "exceedance") ||
    (identical(quantity, "response") && isTRUE(fit_traits(x)$probability) &&
       !identical(summary, "cv"))
}

#' Legend title naming the mapped quantity; the map has no other title
#' @noRd
prediction_legend_title <- function(x, quantity, summary, threshold,
                                    aggregate = NULL) {
  label <- prediction_quantity_label(x, quantity)
  level <- paste0(format(100 * (x$level %||% 0.95)), "%")
  title <- switch(
    summary,
    estimate = label,
    mean = paste("Mean", label),
    median = paste("Median", label),
    lower = paste("Lower", level, "limit of", label),
    upper = paste("Upper", level, "limit of", label),
    sd = paste("SD of", label),
    cv = paste("CV of", label),
    interval_width = paste("Width of", level, "interval for", label),
    exceedance = paste0(
      "Probability ", label, " > ",
      if (prediction_is_probability(x, quantity, "mean")) {
        paste0(format(100 * threshold, drop0trailing = TRUE), "%")
      } else {
        format(threshold)
      }
    ),
    paste(summary, label)
  )
  if (!is.null(aggregate) && !identical(aggregate, "mean")) {
    title <- paste0(title, " (area ", aggregate, ")")
  }
  paste0(toupper(substring(title, 1L, 1L)), substring(title, 2L))
}

#' Validate a plot switch
#' @noRd
check_plot_flag <- function(value, argument) {
  check_logical(value, arg = argument)
}

#' Validate a north arrow or scale bar, `FALSE`, `TRUE` or a corner
#' @noRd
check_map_corner <- function(value, argument) {
  corners <- c("tr", "tl", "br", "bl")
  if (isTRUE(value) || isFALSE(value)) return(value)
  if (is.character(value) && length(value) == 1L && value %in% corners) {
    return(value)
  }
  abort_input("{.arg {argument}} must be {.code TRUE}, {.code FALSE} or a corner, {.or {.val {corners}}}.", arg = argument)
}

#' Validate colour limits
#' @noRd
check_plot_limits <- function(limits) {
  if (is.null(limits)) return(NULL)
  if (!is.numeric(limits) || length(limits) != 2L || anyNA(limits) ||
      any(!is.finite(limits)) || limits[[1L]] >= limits[[2L]]) {
    abort_input("{.arg limits} must be two increasing finite numbers.", arg = "limits")
  }
  limits
}

#' Validate class boundaries for a binned map
#' @noRd
check_plot_breaks <- function(breaks) {
  if (is.null(breaks)) return(NULL)
  if (!is.numeric(breaks) || length(breaks) < 3L || anyNA(breaks) ||
      any(!is.finite(breaks)) || is.unsorted(breaks, strictly = TRUE)) {
    abort_input("{.arg breaks} must be at least three increasing finite numbers.", arg = "breaks")
  }
  breaks
}
