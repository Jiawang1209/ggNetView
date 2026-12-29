#' Leave-one-node-out structural robustness
#'
#' Delete each selected vertex separately from the original network. A positive
#' delta denotes a decrease (before minus after) in that metric. A negative
#' `delta_components` therefore indicates an increase in fragmentation.
#' The largest component fraction always uses the original number of vertices.
#'
#' @param graph_obj A nonempty tbl_graph.
#' @param target Node names to evaluate. By default all nodes are evaluated.
#' @param keep_isolates Keep vertices left without edges, as in
#'   [get_network_perturbation()].
#' @returns A list with `graph`, the original tbl_graph with eight node
#'   attributes added or updated, `node_info` containing the evaluated rows,
#'   and `topology`, a long table of before, after and loss values.
#'   Untested vertices have missing deltas. The attributes are
#'   `delta_lcc`, `delta_components`, `delta_connectivity` (natural
#'   connectivity), `delta_efficiency`, `delta_degree`, `delta_density`,
#'   `delta_transitivity` and `delta_modularity`.
#' @details Each deletion involves shortest paths and a dense eigenvalue
#'   decomposition. Use `target` to restrict work on large graphs.
#' @md
#' @export
#' @examples
#' g <- igraph::make_star(6, mode = "undirected")
#' igraph::V(g)$name <- letters[1:6]
#' result <- get_node_robustness(tidygraph::as_tbl_graph(g))
#' result$node_info
get_node_robustness <- function(graph_obj, target = NULL, keep_isolates = TRUE) {
  ig <- .ggnv_attack_input(graph_obj)
  if (!is.logical(keep_isolates) || length(keep_isolates) != 1L || is.na(keep_isolates)) {
    stop("`keep_isolates` must be TRUE or FALSE.")
  }
  ids <- igraph::V(ig)$name
  if (is.null(target)) target <- ids
  idx <- match(unique(as.character(target)), ids)
  if (!length(idx) || anyNA(idx)) stop("Supply existing node names in `target`.")
  n <- length(ids)
  before <- .ggnv_attack_metrics(ig, n)
  after <- vapply(idx, function(i) {
    .ggnv_attack_metrics(.ggnv_survivors(ig, i, keep_isolates), n)
  }, before)
  loss <- before - after
  fields <- c(LCC_fraction = "delta_lcc", N_components = "delta_components",
              Natural_connectivity = "delta_connectivity", Efficiency = "delta_efficiency",
              Mean_degree = "delta_degree", Density = "delta_density",
              Transitivity_global = "delta_transitivity", Modularity = "delta_modularity")
  for (metric in names(fields)) {
    z <- rep(NA_real_, n)
    z[idx] <- loss[metric, ]
    ig <- igraph::set_vertex_attr(ig, fields[[metric]], value = z)
  }
  graph <- tidygraph::as_tbl_graph(ig)
  tab <- data.frame(name = rep(ids[idx], each = length(before)), metric = names(before),
                    before = rep(before, length(idx)), after = as.vector(after),
                    loss = as.vector(loss), row.names = NULL)
  list(graph = graph, node_info = get_graph_nodes(graph)[idx, , drop = FALSE],
       topology = tab)
}
