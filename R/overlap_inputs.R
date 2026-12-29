# Identity is based on full node IDs, never vertex order or a pasted
# combination of user labels. Keep isolates even when no edges survive.
.ggnv_comparison_graphs <- function(graph_obj_list) {
  groups <- names(graph_obj_list)
  if (!is.list(graph_obj_list) || inherits(graph_obj_list, "igraph") ||
      length(graph_obj_list) < 2L || is.null(groups) || anyNA(groups) ||
      any(!nzchar(trimws(groups))) || anyDuplicated(groups)) {
    stop("`graph_obj_list` must contain at least two graphs with unique, nonempty group names.",
         call. = FALSE)
  }
  out <- lapply(groups, function(group) {
    graph <- graph_obj_list[[group]]
    if (!inherits(graph, "igraph")) {
      stop("Group '", group, "' must be a tbl_graph or igraph.", call. = FALSE)
    }
    if (!igraph::is_simple(graph)) {
      stop("Group '", group, "' must be a simple graph without loops or multiple edges.",
           call. = FALSE)
    }
    ids <- igraph::vertex_attr(graph, "name")
    if (is.list(ids) || !is.null(dim(ids)) || length(ids) != igraph::vcount(graph) ||
        anyNA(ids) || any(!nzchar(trimws(as.character(ids)))) ||
        anyDuplicated(as.character(ids))) {
      stop("Group '", group, "' requires unique, nonempty node `name` values.", call. = FALSE)
    }
    if (!is.character(ids)) {
      graph <- igraph::set_vertex_attr(graph, "name", value = as.character(ids))
    }
    if (inherits(graph, "tbl_graph")) graph <- tidygraph::as.igraph(graph)
    tidygraph::as_tbl_graph(graph)
  })
  if (length(unique(vapply(out, igraph::is_directed, logical(1)))) != 1L) {
    stop("All graphs must be directed or all must be undirected.", call. = FALSE)
  }
  stats::setNames(out, groups)
}

.ggnv_comparison_pairs <- function(groups, reference = NULL) {
  if (is.null(reference)) {
    pairs <- utils::combn(groups, 2L)
    return(data.frame(group_a = pairs[1L, ], group_b = pairs[2L, ]))
  }
  if (!is.character(reference) || length(reference) != 1L ||
      is.na(reference) || !reference %in% groups) {
    stop("`reference` must name one network in `graph_obj_list`.", call. = FALSE)
  }
  data.frame(group_a = unname(reference), group_b = groups[groups != reference])
}
