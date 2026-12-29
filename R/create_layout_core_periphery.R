#' Arrange high-scoring vertices near the centre and lower scores outside
#'
#' Equal scores receive the same radius. The projection of an equal-area
#' hemisphere onto a disc puts more positions near the rim. Using ranks
#' avoids stacking nearly all vertices on one circle for skewed scores.
#'
#' @inheritParams ggNetView
#' @returns Positions in graph vertex order.
#' @noRd
create_layout_core_periphery <- function(
    graph_obj, node_add = 7, r = 1, scale = TRUE, anchor_dist = 6,
    orientation = "up", angle = 0, group_by = "Modularity",
    core_by = "Degree", center = TRUE) {
  .ggnv_validate_node_add(node_add)
  .ggnv_layout_number(r, "r", positive = TRUE)
  .ggnv_layout_flag(center, "center")
  groups <- .ggnv_position_groups(graph_obj, group_by)
  score <- .ggnv_position_column(graph_obj, core_by, "core_by")
  if (!is.numeric(score) || any(!is.finite(score))) {
    stop("`core_by` must name a finite numeric node column.", call. = FALSE)
  }
  n <- length(score)
  if (n == 1L) return(data.frame(x = 0, y = 0))
  p <- (rank(-score, ties.method = "average") - as.integer(center)) / (n - as.integer(center))
  bands <- ceiling(sqrt(2 * n / node_add))
  distance <- bands * sqrt(p * (2 - p))

  # Distribute angles within radial bands, keeping members of each group
  # adjacent. Offset alternate bands by half a slot to avoid radial spokes.
  band <- ceiling(distance)
  theta <- numeric(n)
  group <- integer(n)
  group[unlist(groups, use.names = FALSE)] <- rep(seq_along(groups), lengths(groups))
  for (rows in split(seq_len(n), band)) {
    rows <- rows[order(group[rows], rows)]
    offset <- (band[rows[1L]] %% 2) / 2
    theta[rows] <- 2 * pi * (seq_along(rows) - 1 + offset) / length(rows)
  }
  xy <- (r * distance) * cbind(sin(theta), cos(theta))
  .ggnv_rotate_positions(xy, orientation, angle)
}
