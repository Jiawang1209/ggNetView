#' ForceAtlas2 network layout
#'
#' Use `layout = "forceatlas2"` in [ggNetView()] or [ggNetView_multi_link()]
#' to position nodes using the edges of the network. The separate
#' `layout = "gephi"` option places nodes on concentric rings.
#'
#' @section How positions are computed:
#' Each edge attracts both endpoints with the absolute value of its weight.
#' Unweighted edges have weight one. Edges joining different modules remain
#' active. Each node has mass equal to one plus its degree. Repulsion acts
#' between every pair of nodes, so the work per iteration grows quadratically
#' with the number of nodes. The solver adapts its step size to the forces.
#'
#' Coordinates stay attached to the vertices that generated them.
#' `layout_module`, `center`, `idx`, `k_nn` and `push_others_delta` do not
#' reassign these positions. Use the same `seed` when comparing settings.
#'
#' @section Choosing a layout:
#' Use `"forceatlas2"` to explore how edges connect groups, `"pack"` to
#' fill a disk or `"gephi"` to display concentric rings. All three accept
#' `module_strength`, `shrink`, `node_jitter` and `prevent_overlap`.
#' Only ForceAtlas2 accepts non-default `gravity`, `strong_gravity`,
#' `scaling_ratio` and `linlog`. See [ggNetView()] for the other layouts
#' that allow an explicit `iterations` limit.
#'
#' @section Choosing settings:
#' * Start with `module_strength = 0` to inspect the network without a
#'   pull towards known groups. Try `0.5` to bring members of each
#'   `group_by` category together. This extra attraction is a ggNetView
#'   extension. Apparent separation then reflects the supplied groups.
#' * `iterations` defaults to 1000 for this layout. Raising
#'   `scaling_ratio` (default 2) increases repulsion. `linlog = TRUE`
#'   weakens attraction over long edges by using logarithmic attraction.
#' * `gravity = 1` pulls nodes towards the origin. With
#'   `strong_gravity = TRUE`, the pull increases with distance. Try a
#'   smaller coefficient such as `gravity = 0.025` in this mode.
#' * After the simulation, `shrink` adjusts group spread and `node_jitter`
#'   adds random offsets. With `prevent_overlap = TRUE` the final separation
#'   adapts to the panel on each redraw without repeating the simulation.
#'   `overlap_padding` requests extra space between points in millimetres.
#'
#' @seealso [ggNetView()] for node sizes, units and shared layout controls,
#'   [ggNetView_multi_link()] for positioning multiple networks.
#' @references Jacomy M, Venturini T, Heymann S, Bastian M (2014).
#'   ForceAtlas2, a Continuous Graph Layout Algorithm for Handy Network
#'   Visualization Designed for the Gephi Software. \doi{10.1371/journal.pone.0098679}.
#' @examples
#' ig <- igraph::make_graph("Zachary")
#' igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
#' g <- build_graph_from_igraph(ig)
#'
#' # Compare the same network and starting positions with and without a group pull.
#' ggNetView(g, layout = "forceatlas2", seed = 1115, iterations = 300,
#'           gravity = 1, scaling_ratio = 2, linlog = FALSE,
#'           node_size_range = c(1, 5), prevent_overlap = TRUE)
#' ggNetView(g, layout = "forceatlas2", seed = 1115, iterations = 300,
#'           module_strength = 0.5, node_size_range = c(1, 5),
#'           prevent_overlap = TRUE)
#' @name forceatlas2
#' @aliases ForceAtlas2 create_layout_forceatlas2
#' @md
NULL

#' Compute ForceAtlas2 coordinates in vertex order
#'
#' @param graph_obj An igraph or tbl_graph with optional numeric edge weights.
#' @param node_add,r Unused arguments accepted by the layout dispatcher.
#' @param scale If TRUE, rescale the longer axis before rotation.
#' @param anchor_dist Positive half-span in layout units when scaling.
#' @param orientation Base orientation, one of up, down, left or right.
#' @param angle Additional rotation handled by \code{.normalize_angle()}.
#' @param iterations Positive integer iteration limit, default 1000.
#' @param gravity Non-negative coefficient for the pull towards the origin.
#' @param scaling_ratio Positive coefficient for pairwise repulsion.
#' @param linlog If TRUE, use logarithmic edge attraction.
#' @param strong_gravity If TRUE, increase gravity in proportion to distance.
#' @param module_strength Non-negative pull towards moving group centres.
#' @param group_by Vertex attribute defining the groups when attraction is on.
#' @returns A data frame of x and y coordinates, one row per input vertex.
#' @noRd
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
