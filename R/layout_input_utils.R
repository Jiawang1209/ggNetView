# Ring builders need a positive increment to make progress. Shared signature
# placeholders on layouts that do not construct rings remain unconstrained.
.ggnv_validate_node_add <- function(node_add) {
  if (!is.numeric(node_add) || length(node_add) != 1L ||
      !is.finite(node_add) || node_add < 1 || node_add != floor(node_add)) {
    stop("`node_add` must be a single positive integer for this layout.", call. = FALSE)
  }
  invisible(NULL)
}

# These layouts place vertices themselves. Reassigning their slots would
# detach the column, centre or radial rank from the vertex that requested it.
.ggnv_position_selectors <- c(node_order = "multipartite_linear",
                              center_module = "circular_modules_centered",
                              core_by = "core_periphery")
.ggnv_position_layouts <- unname(.ggnv_position_selectors)

.ggnv_position_column <- function(graph_obj, column, arg) {
  if (!is.character(column) || length(column) != 1L || is.na(column) ||
      !column %in% igraph::vertex_attr_names(graph_obj)) {
    stop("`", arg, "` must name a node column.", call. = FALSE)
  }
  x <- igraph::vertex_attr(graph_obj, column)
  if (!is.atomic(x) || !is.null(dim(x)) || anyNA(x)) {
    stop("`", arg, "` must name a vector with no missing values.", call. = FALSE)
  }
  x
}

.ggnv_position_groups <- function(graph_obj, group_by) {
  x <- .ggnv_position_column(graph_obj, group_by, "group_by")
  labels <- as.character(x)
  if (!length(labels) || any(!nzchar(trimws(labels)))) {
    stop("`group_by` requires non-empty group names and at least one vertex.", call. = FALSE)
  }
  lev <- if (is.factor(x)) .ggnv_class_order(x) else unique(labels)
  lev <- c(setdiff(lev, "Others"), intersect("Others", lev))
  split(seq_along(labels), factor(labels, levels = lev))
}

.ggnv_rotate_positions <- function(xy, orientation, angle) {
  orientation <- match.arg(orientation, c("up", "down", "left", "right"))
  theta <- switch(orientation, up = 0, right = -pi / 2, down = pi, left = pi / 2) +
    .normalize_angle(angle)
  xy <- as.matrix(xy)
  if (theta != 0) {
    xy <- xy %*% matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), 2L)
  }
  data.frame(x = xy[, 1L], y = xy[, 2L], row.names = NULL)
}
