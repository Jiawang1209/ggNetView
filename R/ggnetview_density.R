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
#' Automatic overlap prevention moves points at draw time. To include that
#' adjustment in the stored coordinates, set a numeric `overlap_span_mm`
#' when creating the network. A bare `layout_data` object only contains
#' stored coordinates.
#'
#' @param graph_obj A result from [ggNetView()] with `return_layout = TRUE`,
#'   its `layout_data` component, or a `tbl_graph` from a package builder.
#' @param layout Layout name for a graph. Leave `NULL` for saved coordinates.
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
#' @param ... Other [ggNetView()] arguments when supplying a graph, for
#'   example `seed`, `layout_module`, `node_jitter` or `hide_others`.
#'
#' @returns A ggplot object. With `return_layout = TRUE`, a list containing
#'   `plot`, unchanged `layout_data`, and `density_data`, a data frame of
#'   grid coordinates `x`, `y` and relative `density` between zero and one.
#' @export
#' @md
#' @examples
#' ig <- igraph::make_graph("Zachary")
#' igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
#' g <- build_graph_from_igraph(ig, top_modules = 3)
#' net <- ggNetView(g, layout = "core_periphery", return_layout = TRUE)
#' ggnetview_density(net, weight = "Degree", node_label = "top3",
#'                   node_label_size = "Degree")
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
                              ...) {
  .ggnv_layout_flag(show_legend, "show_legend")
  .ggnv_layout_flag(return_layout, "return_layout")
  .ggnv_layout_flag(node_label_check_overlap, "node_label_check_overlap")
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

  ld <- .ggnv_density_layout(graph_obj, layout, group_by, ...)
  d <- if (is.list(ld)) ld[["graph_ly_final"]]
  if (!is.data.frame(d) || !nrow(d) || !all(c("name", "x", "y") %in% names(d)) ||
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
  if (is.null(bandwidth)) {
    span <- max(diff(range(d$x)), diff(range(d$y)))
    bandwidth <- if (span > 0) span / 20 else 1
  }
  .ggnv_layout_number(bandwidth, "bandwidth", positive = TRUE)
  grid <- .ggnv_density_grid(d, w, bandwidth, grid_size)

  p <- ggplot2::ggplot() +
    ggplot2::geom_raster(data = grid, ggplot2::aes(x, y, fill = .data$density),
                         interpolate = TRUE, show.legend = show_legend) +
    ggplot2::scale_fill_gradientn(colours = colors, values = stops, limits = c(0, 1),
                                  name = "Relative density") +
    ggplot2::coord_fixed(expand = FALSE) +
    theme_ggnetview()

  if (!is.null(node_label) && !is.character(node_label_size)) {
    .ggnv_layout_number(node_label_size, "node_label_size")
  }
  p <- p + .ggnv_node_label_layer(d, node_label, group_by, node_label_size,
                                   node_label_size_range, node_label_family,
                                   node_label_check_overlap, colour = node_label_color)
  if (return_layout) return(list(plot = p, layout_data = ld, density_data = grid))
  p
}

.ggnv_density_layout <- function(graph_obj, layout, group_by, ...) {
  if (inherits(graph_obj, "tbl_graph")) {
    if (is.null(layout)) stop("Supply `layout` for a graph.", call. = FALSE)
    graph_obj <- ggNetView(graph_obj, layout = layout, group_by = group_by,
                           return_layout = TRUE, ...)
  } else if (!is.null(layout) || ...length()) {
    stop("Omit `layout` and `...` when reusing saved coordinates.", call. = FALSE)
  }
  if (!is.list(graph_obj) ||
      !any(c("layout_data", "graph_ly_final") %in% names(graph_obj))) {
    stop("`graph_obj` must be a tbl_graph, a ggNetView result with `return_layout = TRUE`, ",
         "or its layout_data.", call. = FALSE)
  }
  if ("graph_ly_final" %in% names(graph_obj)) return(graph_obj)
  p <- graph_obj[["plot"]]
  if (inherits(p, "ggplot") &&
      any(vapply(p$layers, function(l) !is.null(l$ggnv_spec), logical(1)))) {
    warning("Using saved coordinates before automatic separation. Set a numeric ",
            "`overlap_span_mm` in ggNetView() for fixed, matched positions.", call. = FALSE)
  }
  graph_obj[["layout_data"]]
}

# Gaussian separability reduces the work to a weighted matrix product.
# Blocking bounds the working set independently of the node count.
.ggnv_density_grid <- function(d, w, bandwidth, grid_size) {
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
  gx <- axis(d$x)
  gy <- axis(d$y)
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
