# The returned row order is the graph vertex order. The global forces include
# all original edges, including bridges between different modules.
create_layout_forceatlas2 <- function(graph_obj, node_add = NULL, r = NULL,
                                     scale = TRUE, anchor_dist = 10,
                                     orientation = c("up", "down", "left", "right"),
                                     angle = 0, iterations = 1000L, gravity = 1,
                                     scaling_ratio = 2, linlog = FALSE,
                                     strong_gravity = FALSE, module_strength = 0,
                                     group_by = "Modularity") {
  orientation <- match.arg(orientation)
  theta <- switch(orientation, up = 0, right = -pi/2, down = pi, left = pi/2) +
    .normalize_angle(angle)
  n <- igraph::vcount(graph_obj)
  if (!n) return(data.frame(x = numeric(), y = numeric()))
  if (n == 1L) return(data.frame(x = 0, y = 0))
  edges <- igraph::as_edgelist(graph_obj, names = FALSE)
  storage.mode(edges) <- "integer"
  weights <- igraph::edge_attr(graph_obj, "weight")
  if (is.null(weights)) weights <- rep(1, nrow(edges))
  if (!is.numeric(weights) || any(!is.finite(weights))) {
    stop("ForceAtlas2 requires finite numeric edge weights.", call. = FALSE)
  }
  groups <- integer(n)
  if (module_strength > 0) {
    groups <- .ggnv_layout_groups(igraph::vertex_attr(graph_obj), group_by)
  }
  xy <- ggnv_forceatlas2_cpp(
    matrix(stats::runif(2L * n, -100, 100), n, 2L), edges, abs(weights), groups,
    iterations, scaling_ratio, gravity, module_strength, linlog, strong_gravity
  )
  if (isTRUE(scale)) {
    .ggnv_layout_number(anchor_dist, "anchor_dist", positive = TRUE)
    span <- max(diff(range(xy[, 1])), diff(range(xy[, 2])))
    if (span > 0) xy <- xy * (2 * anchor_dist / span)
  }
  if (theta != 0) {
    xy <- xy %*% matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), 2L)
  }
  data.frame(x = xy[, 1], y = xy[, 2])
}
