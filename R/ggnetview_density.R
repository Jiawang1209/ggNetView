#' Draw a weighted density map at network node positions
#'
#' @description
#' Reuse coordinates from [ggNetView()] or compute a layout once from a
#' graph. Each node contributes a two-dimensional Gaussian centred at its
#' position. The sum is divided by its largest value on the grid. Colours
#' therefore show relative density within this particular map. The result
#' depends on the layout, weights and bandwidth.
#'
#' @details
#' For a network and a density map with matching positions, pass the result
#' of `ggNetView(..., return_layout = TRUE)` directly to this function.
#' Network results and their `layout_data` retain grouping and node label
#' settings when available. Override those settings by name, or set
#' `node_label = NULL` to remove the labels. A new label selection uses
#' overlap checking by default unless the network explicitly set it.
#'
#' Automatic overlap prevention moves points at draw time. Draw the
#' network before making the map to use its final positions, or specify
#' a numeric `overlap_span_mm` for reproducible separation.
#'
#' By default only density and any selected text are shown. Specify
#' node aesthetics (e.g. `node_size` or `node_fill`) to overlay nodes.
#' Use `show_edges = TRUE` or supply an edge aesthetic to draw edges.
#' Explicit `show_edges = FALSE` takes precedence. Palettes apply to
#' mapped colours. Module titles and outlines use the same switches as
#' [ggNetView()].
#'
#' @param graph_obj A result from [ggNetView()] with `return_layout = TRUE`,
#'   its `layout_data` component, or a `tbl_graph` from a package builder.
#' @param layout Layout name for a graph. Leave `NULL` for saved coordinates
#'   or when passing `layout_reference` through `...`. With a reference the
#'   bandwidth default and grid extent use the full reference coordinates.
#'   Only target nodes contribute to density. Each map has its own peak.
#' @param weight Optional name of a finite, non-negative numeric node column
#'   such as `"Degree"`, `"Strength"` or a frequency column. At least one
#'   weight must be positive. The default `NULL` gives every node equal weight.
#'   Zero-weight nodes keep their coordinates and can still be labelled.
#' @param bandwidth Positive standard deviation of each Gaussian in layout
#'   units. By default, one twentieth of the longer coordinate span, or one
#'   when all positions coincide. Larger values smooth the map more.
#' @param grid_size Number of grid points along each axis, an integer from
#'   2 to 1024. Both axes extend three bandwidths beyond the node range.
#' @param colors Two or more colours from low to high density. The default
#'   blue-to-red palette gives extra contrast at low densities.
#' @param show_legend Whether to show the relative density colour bar.
#' @param node_label `NULL` for no labels, `"ALL"` for all nodes, or
#'   `"topN"` for the N highest-degree nodes per group, as in [ggNetView()].
#' @param node_label_size Fixed text size in mm or a numeric node column
#'   such as `"Degree"`. Larger mapped labels have priority when hiding overlaps.
#' @param node_label_size_range Two text sizes in mm for a mapped label size.
#' @param node_label_color Text colour.
#' @param node_label_family Font family for node labels.
#' @param node_label_check_overlap Hide overlapping text at draw time without
#'   moving any node. Set to `FALSE` to draw every selected label.
#' @param group_by Node column defining groups for `"topN"`. Also forwarded
#'   to [ggNetView()] when computing a new layout.
#' @param return_layout If `TRUE`, also return the layout and density grid.
#' @param ... [ggNetView()] drawing arguments for optional overlays. A
#'   graph also accepts layout arguments such as `seed`, `layout_module`,
#'   `node_jitter` and `hide_others`. Saved coordinates skip layout.
#' @param color Deprecated alias for `node_color_values` and
#'   `edge_color_values`. Use `colors` for the density palette.
#'
#' @returns A ggplot object. With `return_layout = TRUE`, a list containing
#'   `plot`, the `layout_data` used for this map (including a snapshot of
#'   the final positions if available), and `density_data`, a data frame
#'   of grid coordinates `x`, `y` and relative `density` between zero and one.
#' @export
#' @md
#' @examples
#' ig <- igraph::make_graph("Zachary")
#' igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
#' g <- build_graph_from_igraph(ig, top_modules = 3)
#' net <- ggNetView(g, layout = "core_periphery", return_layout = TRUE)
#' ggnetview_density(net, weight = "Degree", node_label = "top3",
#'                   node_label_size = "Degree")
#' ggnetview_density(net, node_size = 2, edge_alpha = 0.2, network_outline = TRUE)
#' ggnetview_density(g, layout = "pack", layout_module = "order")
ggnetview_density <- function(graph_obj,
                              layout = NULL,
                              weight = NULL,
                              bandwidth = NULL,
                              grid_size = 256L,
                              colors = NULL,
                              show_legend = TRUE,
                              node_label = NULL,
                              node_label_size = 5,
                              node_label_size_range = c(2.5, 6),
                              node_label_color = "grey10",
                              node_label_family = "",
                              node_label_check_overlap = TRUE,
                              group_by = "Modularity",
                              return_layout = FALSE,
                              ...,
                              color = deprecated()) {
  .ggnv_layout_flag(show_legend, "show_legend")
  .ggnv_layout_flag(return_layout, "return_layout")
  if (!is.numeric(grid_size) || length(grid_size) != 1L || !is.finite(grid_size) ||
      grid_size < 2 || grid_size > 1024 || grid_size != floor(grid_size)) {
    stop("`grid_size` must be an integer between 2 and 1024.", call. = FALSE)
  }
  stops <- NULL
  if (is.null(colors)) {
    colors <- c("#1020D2", "#3064F1", "#6CE0FF", "#69F688",
                "#E9FF48", "#FFE44B", "#FF9644", "#ED3929")
    stops <- c(0, .018, .052, .108, .178, .245, .54, 1)
  }
  if (!is.character(colors) || length(colors) < 2L || anyNA(colors) ||
      !tryCatch({ grDevices::col2rgb(colors); TRUE }, error = function(e) FALSE)) {
    stop("`colors` must contain at least two valid colours.", call. = FALSE)
  }

  # Match aliases before dispatch, including the exact name `color`, which
  # R would otherwise partially match to the density palette `colors`.
  settings <- list(group_by = group_by, node_label = node_label,
                   node_label_size = node_label_size,
                   node_label_size_range = node_label_size_range,
                   node_label_family = node_label_family,
                   node_label_check_overlap = node_label_check_overlap)
  supplied <- intersect(names(settings), names(match.call(expand.dots = FALSE)))
  dots <- list(...)
  if (!missing(color)) dots["color"] <- list(color)
  args <- .ggnv_rename_args(c(settings[supplied], dots), fn = "ggnetview_density",
                            env = environment(), user_env = parent.frame())
  supplied <- intersect(names(settings), names(args))
  settings[supplied] <- args[supplied]
  dots <- args[setdiff(names(args), supplied)]
  net <- .ggnv_density_layout(graph_obj, layout, settings, supplied, dots)
  ld <- net$layout_data
  settings <- net$settings
  .ggnv_layout_flag(settings$node_label_check_overlap, "node_label_check_overlap")
  d <- net$nodes
  if (is.data.frame(d) && !nrow(d)) {
    stop("Density requires at least one retained node.", call. = FALSE)
  }
  if (!is.data.frame(d) || !all(c("name", "x", "y") %in% names(d)) ||
      anyNA(d$name) || anyDuplicated(d$name) ||
      !is.null(dim(d$x)) || !is.null(dim(d$y)) ||
      !is.numeric(d$x) || !is.numeric(d$y) || any(!is.finite(d$x)) || any(!is.finite(d$y))) {
    stop("Expected non-empty `graph_ly_final` with unique node names and finite x and y coordinates.",
         call. = FALSE)
  }
  if (is.null(weight)) {
    w <- rep(1, nrow(d))
  } else {
    if (!is.character(weight) || length(weight) != 1L || is.na(weight) ||
        !is.numeric(d[[weight]]) || !is.null(dim(d[[weight]]))) {
      stop("`weight` must name a numeric node column.", call. = FALSE)
    }
    w <- d[[weight]]
    if (any(!is.finite(w)) || any(w < 0) || !any(w > 0)) {
      stop("`weight` values must be finite and non-negative with at least one positive value.",
           call. = FALSE)
    }
  }
  extent <- attr(ld, "ggnv_reference", exact = TRUE)$extent
  if (is.null(extent)) extent <- d
  if (is.null(bandwidth)) {
    span <- max(diff(range(extent$x)), diff(range(extent$y)))
    bandwidth <- if (span > 0) span / 20 else 1
  }
  .ggnv_layout_number(bandwidth, "bandwidth", positive = TRUE)
  grid <- .ggnv_density_grid(d, w, bandwidth, grid_size, extent)

  p <- net$plot
  # Keep the space reserved for outside module labels without clipping
  # the tails of the density surface to the network's original limits.
  limits <- p$coordinates$limits
  if (!is.null(limits$x) && !is.null(limits$y)) {
    p <- p + ggplot2::expand_limits(x = limits$x, y = limits$y)
  }
  if (!is.null(p$scales$get_scales("fill"))) p <- p + ggnewscale::new_scale_fill()
  # NA lets ggplot add this layer only to the density guide. TRUE would
  # also stamp a raster key over every node and edge legend.
  p <- p +
    ggplot2::geom_raster(data = grid, ggplot2::aes(x, y, fill = .data$density),
                         interpolate = TRUE, inherit.aes = FALSE,
                         show.legend = if (show_legend) NA else FALSE) +
    ggplot2::scale_fill_gradientn(colours = colors, values = stops, limits = c(0, 1),
                                  name = "Relative density") +
    theme_ggnetview()
  # Train a separate fill scale for the heatmap but paint it behind the
  # network, including behind the translucent outlines.
  n <- length(p$layers)
  p$layers <- p$layers[c(n, seq_len(n - 1L))]
  p$coordinates <- ggplot2::coord_fixed(expand = FALSE, clip = "off")

  if (!is.null(settings$node_label) && !is.character(settings$node_label_size)) {
    .ggnv_layout_number(settings$node_label_size, "node_label_size")
  }
  p <- p + .ggnv_node_label_layer(
    d, settings$node_label, settings$group_by, settings$node_label_size,
    settings$node_label_size_range, settings$node_label_family,
    settings$node_label_check_overlap, colour = node_label_color)
  if (return_layout) return(list(plot = p, layout_data = ld, density_data = grid))
  p
}

.ggnv_density_layout <- function(graph_obj, layout, settings, supplied, dots) {
  direct <- inherits(graph_obj, "tbl_graph")
  node_args <- c("node_fill", "node_color", "node_shape", "node_size", "node_size_range",
                 "node_alpha", "node_stroke", "node_fill_values", "node_color_values")
  # By default nodes map fill and size, but neither nodes nor edges
  # map colour. A legacy `color` palette alone should not draw both.
  show_nodes <- any(names(dots) %in% setdiff(node_args, "node_color_values"))
  edge_args <- grep("^edge_", names(formals(ggNetView)), value = TRUE)
  if (!"show_edges" %in% names(dots)) {
    modifiers <- c("edge_color_values", "edge_width_range", "edge_curvature")
    dots$show_edges <- any(names(dots) %in% setdiff(edge_args, modifiers))
  }
  title <- dots[["module_label"]]
  overlay <- show_nodes || isTRUE(dots$show_edges) || isTRUE(dots[["network_outline"]]) ||
    isTRUE(dots[["module_outline"]]) || isTRUE(title) || is.character(title)
  style <- c(node_args, "show_edges", edge_args,
             grep("^(module_label|module_outline|network_outline)", names(formals(ggNetView)),
                  value = TRUE))

  if (direct) {
    if (is.null(layout) && is.null(dots[["layout_reference"]])) {
      stop("Supply `layout` or `layout_reference` for a graph.", call. = FALSE)
    }
    graph_obj <- do.call(ggNetView, c(list(graph_obj = graph_obj, layout = layout,
                                           return_layout = TRUE),
                                      settings[c("group_by", "node_label_family")], dots))
  } else {
    invalid <- setdiff(names(dots), c(style, "overlap_span_mm"))
    if (!is.null(layout) || length(invalid)) {
      stop("Omit layout arguments when reusing saved coordinates: ",
           paste(c(if (!is.null(layout)) "layout", invalid), collapse = ", "), ".", call. = FALSE)
    }
  }
  if (!is.list(graph_obj) ||
      !any(c("layout_data", "graph_ly_final") %in% names(graph_obj))) {
    stop("`graph_obj` must be a tbl_graph, a ggNetView result with `return_layout = TRUE`, ",
         "or its layout_data.", call. = FALSE)
  }
  ld <- if ("graph_ly_final" %in% names(graph_obj)) graph_obj else graph_obj[["layout_data"]]
  if (!is.list(ld) || !is.data.frame(ld[["graph_ly_final"]])) {
    stop("Expected a saved layout with a `graph_ly_final` node table.", call. = FALSE)
  }
  saved <- attr(ld, "ggnv_settings", exact = TRUE)
  if (!direct) {
    inherit <- setdiff(intersect(names(settings), names(saved)), supplied)
    # Selecting different labels uses density's usual overlap check unless
    # the network explicitly specified a preference.
    if ("node_label" %in% supplied && !identical(settings$node_label, saved$node_label) &&
        !isTRUE(saved$node_label_check_overlap_explicit)) {
      inherit <- setdiff(inherit, "node_label_check_overlap")
    }
    settings[inherit] <- saved[inherit]
  }
  ld <- .ggnv_resolve_density_layout(ld, overlap_span_mm = if (!direct) dots$overlap_span_mm)

  # A dendrogram uses ggraph's own points, paths and leaf labels. Route
  # both input paths through the saved-coordinate renderer so the density
  # overlays only include the requested layers, even for a raw tree.
  nodes <- ld[["graph_ly_final"]]
  tree <- isTRUE(saved$tree) || (is.null(saved) && inherits(ld[["graph_obj"]], "tbl_graph") &&
    all(c("leaf", ".ggraph.orig_index", "type", "node_size") %in% names(nodes)))
  drawing <- ld
  if (tree) {
    drawing <- .ggnv_density_tree(ld)
    nodes <- drawing$graph_ly_final
  }
  p <- ggplot2::ggplot()
  if (overlay) {
    if (direct && !tree && !isTRUE(saved$auto_overlap)) {
      p <- graph_obj$plot
    } else {
      graph <- drawing[["graph_obj"]]
      if (!inherits(graph, "tbl_graph")) {
        stop("Network overlays require the complete `layout_data` from ggNetView().",
             call. = FALSE)
      }
      # Reuse ggNetView's scales, masks, and edge mappings without running
      # the layout algorithm or a second round of draw-time separation.
      attr(graph, "ggnv_saved_layout") <- drawing
      original <- if (is.null(saved$layout)) "pack" else saved$layout
      p <- do.call(ggNetView, c(list(graph_obj = graph, layout = original),
                                settings[c("group_by", "node_label_family")],
                                dots[intersect(names(dots), style)]))
    }
    if (!show_nodes) {
      p$layers <- Filter(function(layer) !inherits(layer$geom, "GeomPoint"), p$layers)
      # Unused manual node scales would otherwise warn when ggplot trains
      # a plot with only edges, headings or outlines.
      mapped <- unlist(lapply(p$layers, function(layer) names(layer$mapping)))
      p$scales$scales <- Filter(function(scale) any(scale$aesthetics %in% mapped),
                                p$scales$scales)
    }
    p <- p + ggplot2::labs(title = NULL)
  }
  list(layout_data = ld, settings = settings, plot = p, nodes = nodes)
}

# Add display defaults on a private copy. Trees can specify an arbitrary
# node_size, which must not be substituted for degree in top-N or weights.
.ggnv_density_tree <- function(ld) {
  graph <- ld$graph_obj
  d <- ld$graph_ly_final
  if (!"Degree" %in% names(d)) {
    d$Degree <- as.numeric(igraph::degree(graph, v = d$.ggraph.orig_index))
  }
  if (!"Modularity" %in% names(d)) d$Modularity <- factor(d$type)
  if (!"modularity3" %in% names(d)) d$modularity3 <- as.character(d$Modularity)
  rows <- order(d$.ggraph.orig_index)
  graph <- tidygraph::activate(graph, nodes) %>%
    tidygraph::mutate(Modularity = !!d$Modularity[rows], modularity3 = !!d$modularity3[rows])
  ld$graph_obj <- graph
  ld$graph_ly_final <- d
  ld$ggplot_data <- get_location(d, graph)
  ld
}

# Gaussian separability reduces the work to a weighted matrix product.
# Blocking bounds the working set independently of the node count.
.ggnv_density_grid <- function(d, w, bandwidth, grid_size, extent = d) {
  axis <- function(x) {
    ends <- range(x) + c(-3, 3) * bandwidth
    if (any(!is.finite(ends)) || !is.finite(diff(ends)) || diff(ends) <= 0) {
      stop("Coordinate range and `bandwidth` must give a finite grid.", call. = FALSE)
    }
    points <- seq(ends[1], ends[2], length.out = grid_size)
    if (anyDuplicated(points)) {
      stop("Grid points coincide. Increase `bandwidth` or rescale the coordinates.", call. = FALSE)
    }
    points
  }
  gx <- axis(extent$x)
  gy <- axis(extent$y)
  z <- matrix(0, grid_size, grid_size)
  # Scale first to avoid overflow. All constant factors cancel at the peak.
  w <- w / max(w)
  live <- which(w > 0)
  for (first in seq.int(1L, length(live), by = 512L)) {
    i <- live[first:min(first + 511L, length(live))]
    kx <- stats::dnorm(outer(gx, d$x[i], "-") / bandwidth)
    ky <- stats::dnorm(outer(gy, d$y[i], "-") / bandwidth)
    z <- z + tcrossprod(sweep(kx, 2L, w[i], "*"), ky)
  }
  peak <- max(z)
  if (peak == 0) {
    stop("No density resolved on the grid. Increase `bandwidth` or `grid_size`.",
         call. = FALSE)
  }
  data.frame(x = rep(gx, grid_size), y = rep(gy, each = grid_size),
             density = as.vector(z) / peak)
}
