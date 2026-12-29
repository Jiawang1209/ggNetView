# Reference coordinates are keyed by name. The reference graph itself is
# never subset or used to supply annotations, edges or degrees to the target.
.ggnv_layout_reference <- function(value, layout, group_by, node_jitter, prevent_overlap,
                                   module_strength, shrink, iterations, overlap_span_mm,
                                   scale_radius = NULL) {
  if (is.null(value)) return(NULL)
  if (!is.null(layout)) {
    stop("Omit `layout` when using `layout_reference`.", call. = FALSE)
  }
  if (isTRUE(group_by == "pie")) {
    stop("Pie plots do not support `layout_reference`.", call. = FALSE)
  }
  if (isTRUE(node_jitter) || isTRUE(prevent_overlap) || !is.null(scale_radius) ||
      !is.null(iterations) || !is.null(overlap_span_mm) ||
      !isTRUE(module_strength == 0) || !isTRUE(shrink == 1)) {
    stop("Apply position adjustments when creating `layout_reference`. ",
         "The target graph uses fixed coordinates.", call. = FALSE)
  }

  ld <- if (is.data.frame(value)) {
    list(graph_ly_final = value)
  } else if (is.list(value)) {
    if ("graph_ly_final" %in% names(value)) value else value[["layout_data"]]
  }
  if (!is.list(ld) || !is.data.frame(ld[["graph_ly_final"]])) {
    stop("`layout_reference` must be a ggNetView result with `return_layout = TRUE`, ",
         "its layout_data or a data frame with name, x and y.", call. = FALSE)
  }
  settings <- attr(ld, "ggnv_settings", exact = TRUE)
  d <- .ggnv_resolve_density_layout(ld)$graph_ly_final
  if (anyDuplicated(names(d)) || !all(c("name", "x", "y") %in% names(d)) ||
      !is.numeric(d$x) || !is.numeric(d$y) || !is.null(dim(d$x)) || !is.null(dim(d$y)) ||
      any(!is.finite(d$x)) || any(!is.finite(d$y))) {
    stop("`layout_reference` needs name, x and y with finite numeric coordinates.",
         call. = FALSE)
  }
  .ggnv_reference_ids(d$name, "layout_reference")

  # Preserve the full frame even when a previous comparison panel (already
  # missing some nodes) is used as the next reference.
  ref <- attr(ld, "ggnv_reference", exact = TRUE)
  if (is.null(ref)) {
    extent <- list(x = range(d$x), y = range(d$y))
    panel <- NULL
    if (!is.data.frame(value) && is.null(value[["density_data"]]) &&
        inherits(value[["plot"]], "ggplot")) {
      # A label or an outline can extend the trained panel beyond the nodes.
      panels <- ggplot2::ggplot_build(value[["plot"]])$layout$panel_params
      if (length(panels) == 1L && length(panels[[1L]]$x.range) == 2L &&
          length(panels[[1L]]$y.range) == 2L) {
        panel <- list(x = panels[[1L]]$x.range, y = panels[[1L]]$y.range)
      }
    }
    ref <- list(extent = extent, panel = panel)
  }
  ref$points <- d
  # Use the same fallback as density overlays for a bare coordinate table.
  ref$layout <- if (is.null(settings$layout)) "pack" else settings$layout
  ref$size_field <- settings$node_size
  ref$size_range <- settings$node_size_range
  ref
}

.ggnv_reference_ids <- function(ids, source) {
  if (!length(ids) || !is.atomic(ids) || !is.null(dim(ids)) || anyNA(ids) ||
      any(!nzchar(trimws(as.character(ids)))) || anyDuplicated(as.character(ids))) {
    stop("`", source, "` requires unique, non-empty node IDs in `name`.", call. = FALSE)
  }
}

.ggnv_place_reference <- function(graph, ref) {
  graph <- tidygraph::activate(graph, nodes)
  d <- tidygraph::as_tibble(graph)
  if (nrow(d) || !"name" %in% names(d)) .ggnv_reference_ids(d[["name"]], "graph_obj")
  rows <- match(as.character(d$name), as.character(ref$points$name))
  if (anyNA(rows)) {
    absent <- as.character(d$name[is.na(rows)])
    stop("`layout_reference` lacks coordinates for ", length(absent), " target node(s): ",
         paste(utils::head(absent, 5L), collapse = ", "),
         ". Use a reference covering the union of node names.", call. = FALSE)
  }
  if (!"Modularity" %in% names(d)) {
    stop("Use a target network with a `Modularity` column from a ggNetView builder.",
         call. = FALSE)
  }
  d$x <- ref$points$x[rows]
  d$y <- ref$points$y[rows]
  d$Modularity <- if (is.factor(d$Modularity)) droplevels(d$Modularity) else factor(d$Modularity)
  list(graph_obj = graph, graph_ly_final = d, ggplot_data = get_location(d, graph))
}

# Reference size limits keep a degree of five the same size in every panel.
# Clamp out-of-range values explicitly so ggplot never removes those nodes.
.ggnv_reference_size <- function(ref, column, values) {
  limits <- if (identical(column, ref$size_field)) ref$size_limits
  if (is.null(limits)) {
    x <- ref$points[[column]]
    if (!is.numeric(x) || !is.null(dim(x)) || !any(is.finite(x))) return(NULL)
    limits <- range(x, finite = TRUE)
  }
  if (any(values < limits[1] | values > limits[2], na.rm = TRUE)) {
    warning("Some `", column, "` values are outside the reference size limits. ",
            "Their plotted sizes are capped at the nearest limit.", call. = FALSE)
  }
  limits
}
