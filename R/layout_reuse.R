# Positioned layouts use the same grouping column for geometry and visibility.
# Never let an empty selection reach a layout engine or an edge join.
.ggnv_visible_groups <- function(groups, option, by) {
  keep <- as.character(groups) != "Others"
  if (!any(keep)) {
    stop("No nodes remain with `", option, " = TRUE`: all nodes in `",
         by, "` are 'Others'.", call. = FALSE)
  }
  keep
}

.ggnv_drop_groups <- function(graph, by) {
  groups <- .ggnv_position_column(graph, by, "group_by")
  keep <- .ggnv_visible_groups(groups, "drop_others", by)
  graph %>% tidygraph::activate(nodes) %>% tidygraph::filter(!!keep)
}

# geom_mark_circle only trains on the points. Bound the entire enclosing
# circle even for long, narrow columns. Its centre lies in the convex hull
# of its contact points, so radius^2 + centre_offset^2 <= outer^2.
# Half a chord gives a lower bound on the radius and tightens the bound.
.ggnv_outline_frame <- function(d) {
  cx <- mean(range(d$x))
  cy <- mean(range(d$y))
  r2 <- (d$x - cx)^2 + (d$y - cy)^2
  i <- which.max(r2)
  outer <- sqrt(r2[i])
  lower <- sqrt(max((d$x - d$x[i])^2 + (d$y - d$y[i])^2)) / 2
  radius <- max(lower, outer / sqrt(2))
  span <- radius + sqrt(max(0, outer^2 - radius^2))
  list(x = cx + c(-span, span), y = cy + c(-span, span))
}

# Use the same origin for fixed separation and a later density snapshot.
.ggnv_scale_radius <- function(d, layout, scale_radius) {
  xr <- range(d$x, na.rm = TRUE)
  yr <- range(d$y, na.rm = TRUE)
  if (layout %in% c("core_periphery", "circular_modules_centered")) {
    # A bounding-box translation would move the hub and alter radial rank.
    cx <- cy <- 0
    span <- max(2 * abs(c(xr, yr)), 1e-8)
  } else {
    cx <- mean(xr)
    cy <- mean(yr)
    span <- max(diff(xr), diff(yr), 1e-8)
  }
  d$x <- (d$x - cx) / span * scale_radius
  d$y <- (d$y - cy) / span * scale_radius
  d
}

.ggnv_module_centroids <- function(d) {
  d %>%
    dplyr::filter(as.character(.data$Modularity) != "Others") %>%
    dplyr::group_by(.data$Modularity) %>%
    dplyr::summarise(x = mean(.data$x, na.rm = TRUE), y = mean(.data$y, na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::mutate(ID = as.character(.data$Modularity)) %>%
    dplyr::select("ID", "x", "y")
}

# Snapshot one drawing without modifying the network or rerunning its layout.
.ggnv_resolve_density_layout <- function(ld, overlap_span_mm = NULL) {
  settings <- attr(ld, "ggnv_settings", exact = TRUE)
  if (!isTRUE(settings$auto_overlap)) {
    if (!is.null(overlap_span_mm)) {
      stop("`overlap_span_mm` requires a saved layout with automatic separation.", call. = FALSE)
    }
    return(ld)
  }
  d <- ld$graph_ly_final
  if (!is.null(overlap_span_mm)) {
    .ggnv_layout_number(overlap_span_mm, "overlap_span_mm", positive = TRUE)
    if (!is.null(settings$before_display)) d <- settings$before_display
    by <- settings$group_by
    reserve <- if (settings$module_strength > 0 &&
                   settings$layout %in% c("forceatlas2", .ggnv_force_layouts)) {
      .ggnv_layout_groups(d, by)
    }
    columns <- if (identical(settings$layout, "multipartite_linear")) d[[by]]
    d <- .ggnv_separate_nodes(d, settings$node_size, settings$node_size_range,
                              settings$node_stroke, settings$overlap_padding,
                              overlap_span_mm, reserve, columns)
    if (!is.null(settings$scale_radius)) {
      d <- .ggnv_scale_radius(d, settings$layout, settings$scale_radius)
    }
    if (!is.null(settings$before_display)) {
      visible <- ld$graph_ly_final
      rows <- match(visible$name, d$name)
      visible$x <- d$x[rows]
      visible$y <- d$y[rows]
      d <- visible
    }
  } else {
    last <- settings$capture
    if (is.null(last$xy) || !identical(last$names, d$name) || nrow(last$xy) != nrow(d)) {
      warning("Using coordinates before automatic separation. Draw the network first ",
              "or set a numeric `overlap_span_mm` for matched positions.", call. = FALSE)
      return(ld)
    }
    d$x <- last$xy[, 1L]
    d$y <- last$xy[, 2L]
  }
  ld$graph_ly_final <- d
  ld$ggplot_data <- get_location(d, ld$graph_obj)
  if ("Modularity" %in% names(d)) ld$module_centroids <- .ggnv_module_centroids(d)
  settings$auto_overlap <- FALSE
  settings$overlap_span_mm <- overlap_span_mm
  settings$capture <- NULL
  settings$before_display <- NULL
  attr(ld, "ggnv_settings") <- settings
  ld
}
