#' Compare network membership and extract shared and exclusive subnetworks
#'
#' Align nodes by name and edges by endpoint IDs. The core is the strict
#' intersection across all supplied graphs. An exclusive edge appears in
#' exactly one graph, even if both endpoints occur in several networks.
#'
#' @param graph_obj_list Named list of at least two simple `tbl_graph` or
#'   `igraph` objects with unique, nonempty node `name` attributes. All must
#'   have the same directedness. Empty graphs and isolates are allowed.
#' @param reference Optional group name. Use it as `group_a` against each
#'   other group. By default compare all pairs in list order. This selection
#'   does not restrict the networks used to compute frequencies or the core.
#'
#' @details
#' A change in sign keeps the edge in the intersection. Directed arcs are
#' distinct. Signs use `corr_direction` (Positive or Negative), then a numeric
#' `correlation`. A numeric `weight` is interpreted as signed only for graphs
#' lacking both attributes. Zero and missing correlations have unknown sign.
#' Unweighted graphs without sign information still contribute to overlap.
#' Membership differences describe the supplied graphs. To test correlations
#' with sample data, use [get_differential_network()].
#'
#' @returns A list containing:
#' * `node_info` and `edge_info`: one row for each node or edge in the union.
#'   `n_networks` counts occurrences, `frequency` is the fraction of networks,
#'   `core` marks the intersection, and `unique_to` identifies exclusive items.
#'   `sign_changed` is true for both signs present, false for two or more
#'   observations of the same known sign, and missing for insufficient signs.
#' * `node_presence`, `edge_presence` and `edge_sign`: matrices aligned to the
#'   corresponding table rows, with one column per group. Signs are -1 or 1,
#'   and missing for absent edges and unknown signs.
#' * `core_graph` and `unique_graph`: a shared `tbl_graph` and a named list
#'   of exclusive subnetworks. Shared nodes include isolates. Each exclusive
#'   subnetwork includes the group's exclusive nodes plus the endpoints of
#'   its exclusive edges. Annotations, modules and edge attributes come from
#'   the source graph (the reference or first group for the core). Degree
#'   and absolute strength are recalculated on outgoing edges for directed
#'   graphs. Modules are not re-estimated. Unannotated graphs use the
#'   package's `Others` label for plotting.
#' * `similarity`: pairwise counts, Jaccard similarities (intersection over
#'   union, missing if the union is empty), `signed_shared` and `sign_flips`.
#' * `settings`: group order, reference and directedness.
#'
#' @seealso [get_network_rewiring()], [ggNetView_multi_link()].
#' @md
#' @export
#' @examples
#' a <- build_graph_from_df(data.frame(from = c("A", "B"), to = c("B", "C"),
#'                                     weight = c(0.8, -0.7)))
#' b <- build_graph_from_df(data.frame(from = c("B", "B"), to = c("A", "D"),
#'                                     weight = c(-0.9, 0.6)))
#' x <- get_network_overlap(list(CK = a, N = b), reference = "CK")
#' x$similarity
#' x$edge_info
get_network_overlap <- function(graph_obj_list, reference = NULL) {
  index <- .ggnv_overlap_index(graph_obj_list, reference)
  nodes <- .ggnv_occurrence(index$node_presence)
  edges <- .ggnv_occurrence(index$edge_presence)
  ids <- index$ids
  node_info <- data.frame(name = ids, nodes)
  edge_info <- data.frame(from = ids[index$from], to = ids[index$to], edges)
  edge_info$n_positive <- rowSums(index$edge_sign == 1L, na.rm = TRUE)
  edge_info$n_negative <- rowSums(index$edge_sign == -1L, na.rm = TRUE)
  known <- edge_info$n_positive + edge_info$n_negative
  edge_info$sign_changed <- ifelse(known < 2, NA,
                                    edge_info$n_positive > 0 & edge_info$n_negative > 0)

  # Work in the source graph's own edge order to retain its annotations.
  source <- if (is.null(reference)) 1L else match(reference, names(index$graphs))
  core <- .ggnv_overlap_subset(index, source, nodes$core, edges$core)
  exclusive <- lapply(seq_along(index$graphs), function(i) {
    take <- edges$n_networks == 1L & index$edge_presence[, i]
    keep <- nodes$n_networks == 1L & index$node_presence[, i]
    keep[c(index$from[take], index$to[take])] <- TRUE
    .ggnv_overlap_subset(index, i, keep, take)
  })
  names(exclusive) <- names(index$graphs)

  similarity <- lapply(seq_len(nrow(index$pairs)), function(i) {
    a <- index$pairs$group_a[i]
    b <- index$pairs$group_b[i]
    na <- index$node_presence[, a]
    nb <- index$node_presence[, b]
    ea <- index$edge_presence[, a]
    eb <- index$edge_presence[, b]
    flips <- index$edge_sign[, a] != index$edge_sign[, b]
    data.frame(group_a = a, group_b = b,
               nodes_a = sum(na), nodes_b = sum(nb), shared_nodes = sum(na & nb),
               edges_a = sum(ea), edges_b = sum(eb), shared_edges = sum(ea & eb),
               node_jaccard = .ggnv_overlap_ratio(sum(na & nb), sum(na | nb)),
               edge_jaccard = .ggnv_overlap_ratio(sum(ea & eb), sum(ea | eb)),
               signed_shared = sum(!is.na(flips)), sign_flips = sum(flips, na.rm = TRUE))
  })
  list(core_graph = core, unique_graph = exclusive, node_info = node_info,
       edge_info = edge_info, node_presence = index$node_presence,
       edge_presence = index$edge_presence, edge_sign = index$edge_sign,
       similarity = do.call(rbind, similarity), settings = index$settings)
}

.ggnv_overlap_ratio <- function(x, total) {
  total[total == 0] <- NA_real_
  x / total
}

.ggnv_occurrence <- function(presence) {
  count <- as.integer(rowSums(presence))
  owner <- rep(NA_character_, nrow(presence))
  only <- count == 1L
  owner[only] <- colnames(presence)[max.col(presence[only, , drop = FALSE], ties.method = "first")]
  data.frame(n_networks = count, frequency = count / ncol(presence),
             core = count == ncol(presence), unique_to = owner)
}

.ggnv_overlap_sign <- function(graph) {
  direction <- igraph::edge_attr(graph, "corr_direction")
  value <- igraph::edge_attr(graph, "correlation")
  if (is.null(value) && is.null(direction)) value <- igraph::edge_attr(graph, "weight")
  result <- rep(NA_integer_, igraph::ecount(graph))
  if (is.numeric(value)) {
    ok <- is.finite(value) & value != 0
    result[ok] <- as.integer(sign(value[ok]))
  }
  if (!is.null(direction)) {
    direction <- tolower(as.character(direction))
    result[direction %in% "positive"] <- 1L
    result[direction %in% "negative"] <- -1L
  }
  if (is.numeric(value)) result[!is.finite(value) | value == 0] <- NA_integer_
  result
}

# Store one row per observed pair, not a dense node-by-node adjacency matrix.
# Integer codes avoid delimiter collisions between user-supplied endpoint IDs.
.ggnv_overlap_index <- function(graph_obj_list, reference) {
  graphs <- .ggnv_comparison_graphs(graph_obj_list)
  groups <- names(graphs)
  pairs <- .ggnv_comparison_pairs(groups, reference)
  directed <- igraph::is_directed(graphs[[1L]])
  vertices <- lapply(graphs, igraph::vertex_attr, name = "name")
  ids <- sort(unique(unlist(vertices, use.names = FALSE)), method = "radix")
  node_rows <- lapply(vertices, match, table = ids)
  endpoints <- lapply(seq_along(graphs), function(i) {
    m <- igraph::as_edgelist(graphs[[i]], names = FALSE)
    u <- node_rows[[i]][m[, 1L]]
    v <- node_rows[[i]][m[, 2L]]
    if (directed) cbind(u, v) else cbind(pmin(u, v), pmax(u, v))
  })
  union <- unique(do.call(rbind, endpoints))
  union <- union[order(union[, 1L], union[, 2L]), , drop = FALSE]
  key <- function(m) paste(m[, 1L], m[, 2L], sep = ":", recycle0 = TRUE)
  edge_rows <- lapply(lapply(endpoints, key), match, table = key(union))
  node_presence <- matrix(FALSE, length(ids), length(groups), dimnames = list(ids, groups))
  edge_presence <- matrix(FALSE, nrow(union), length(groups), dimnames = list(NULL, groups))
  edge_sign <- matrix(NA_integer_, nrow(union), length(groups), dimnames = list(NULL, groups))
  for (i in seq_along(graphs)) {
    node_presence[node_rows[[i]], i] <- TRUE
    edge_presence[edge_rows[[i]], i] <- TRUE
    edge_sign[edge_rows[[i]], i] <- .ggnv_overlap_sign(graphs[[i]])
  }
  list(graphs = graphs, pairs = pairs, ids = ids,
       from = union[, 1L], to = union[, 2L],
       node_rows = node_rows, edge_rows = edge_rows,
       node_presence = node_presence, edge_presence = edge_presence,
       edge_sign = edge_sign, settings = list(groups = groups, reference = reference,
                                               directed = directed))
}

.ggnv_overlap_subset <- function(index, i, keep_nodes, keep_edges) {
  g <- tidygraph::as.igraph(index$graphs[[i]])
  g <- igraph::delete_edges(g, which(!keep_edges[index$edge_rows[[i]]]))
  g <- igraph::delete_vertices(g, which(!keep_nodes[index$node_rows[[i]]]))
  degree <- igraph::degree(g, mode = "out")
  weight <- igraph::edge_attr(g, "weight")
  strength <- if (is.null(weight)) degree else if (is.numeric(weight)) {
    igraph::strength(g, mode = "out", weights = abs(weight))
  } else rep(NA_real_, igraph::vcount(g))
  g <- igraph::set_vertex_attr(g, "Degree", value = degree)
  g <- igraph::set_vertex_attr(g, "Strength", value = strength)
  if ("Segree" %in% igraph::vertex_attr_names(g)) {
    g <- igraph::set_vertex_attr(g, "Segree", value = degree)
  }
  # Raw igraph inputs may lack the module aliases used by ggNetView().
  fields <- c("Modularity", "modularity3", "modularity2", "modularity")
  available <- intersect(fields, igraph::vertex_attr_names(g))
  if (length(available) < length(fields)) {
    labels <- if (length(available)) {
      as.character(igraph::vertex_attr(g, available[1L]))
    } else rep("Others", igraph::vcount(g))
    for (field in setdiff(fields, available)) {
      value <- if (field == "modularity3") labels else factor(labels)
      g <- igraph::set_vertex_attr(g, field, value = value)
    }
  }
  tidygraph::as_tbl_graph(g)
}
