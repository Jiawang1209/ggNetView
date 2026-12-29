# Module and role labels are observed within one graph. Only node IDs link graphs.
.ggnv_tracking_pairs <- function(groups, reference, comparisons) {
  if (comparisons == "all") return(.ggnv_comparison_pairs(groups, reference))
  if (!is.null(reference)) {
    stop("Choose either `reference` or adjacent comparisons.", call. = FALSE)
  }
  data.frame(group_a = groups[-length(groups)], group_b = groups[-1L])
}

.ggnv_tracking_labels <- function(graph, column, arg) {
  if (!igraph::vcount(graph)) return(character())
  labels <- as.character(.ggnv_position_column(graph, column, arg))
  if (any(!nzchar(trimws(labels)))) {
    stop("`", arg, "` must contain nonempty labels.", call. = FALSE)
  }
  labels
}

.ggnv_node_roles <- function(graph, group, module_col, zi_threshold, pi_threshold, role_col) {
  n <- igraph::vcount(graph)
  d <- data.frame(group = rep(group, n),
                  name = as.character(igraph::vertex_attr(graph, "name")),
                  module = rep(NA_character_, n), zi = rep(NA_real_, n),
                  pi = rep(NA_real_, n), role = rep(NA_character_, n))
  if (!n) return(d)
  if (!is.null(role_col)) {
    d$role <- .ggnv_tracking_labels(graph, role_col, "role_col")
    return(d)
  }

  # Use the package's Zi-Pi calculation on the entire graph before matching
  # node IDs. A cached Degree column may be stale in a filtered subgraph.
  d$module <- .ggnv_tracking_labels(graph, module_col, "module_col")
  nodes <- data.frame(name = d$name, module = d$module, degree = igraph::degree(graph),
                      row.names = NULL)
  scores <- ggnetview_zipi(nodes, get_graph_adjacency(graph), "module", "degree",
                           zi_threshold = zi_threshold, pi_threshold = pi_threshold)$data
  d$zi <- scores$within_module_connectivities
  d$pi <- scores$among_module_connectivities
  d$role <- as.character(scores$type)
  d
}

#' Track node roles across networks
#'
#' Match node names across graphs and compare their Zi-Pi roles or a custom
#' classification. Roles are computed separately on the full input graphs.
#' An absent node is distinct from an isolate.
#'
#' @param graph_obj_list A named list of at least two simple graphs with
#'   unique vertex names, as returned by the network builders.
#' @param reference Optional group name. Compare this graph with every other
#'   graph, keeping the reference as group A.
#' @param module_col Node column of nonmissing module labels used for Zi-Pi.
#' @param zi_threshold,pi_threshold Numeric cutoffs passed to [ggnetview_zipi()].
#' @param role_col Optional node column containing custom role labels.
#'   When supplied, no module assignment or Zi-Pi calculation is required.
#' @param comparisons With no reference, use all unordered pairs in input
#'   order (`"all"`) or only successive pairs (`"adjacent"`).
#'
#' @details
#' [ggnetview_zipi()] uses nonzero finite entries in [get_graph_adjacency()].
#' For a directed network, Zi and Pi use outgoing adjacency. Pi is zero for
#' nodes with no outgoing neighbours. Modules of size one or constant internal
#' degree have Zi zero. Threshold ties enter the high category.
#' Custom classifications have missing `zi`, `pi` and `module` fields.
#'
#' @returns A list with `node_info` (per-graph scores), `transitions` (one row
#'   per pair and node in its union), `counts` (observed role pairs with
#'   counts and fractions of the union), and `settings`. A missing role denotes
#'   absence from that graph. Status is `retained`, `changed`, `gained` or
#'   `lost` from group A to B. Counts describe graph membership and do not test
#'   for differential associations.
#' @seealso [ggnetview_role_transition()], [get_module_preservation()]
#' @md
#' @export
#' @examples
#' ig <- igraph::make_graph("Zachary")
#' igraph::V(ig)$name <- paste0("v", seq_len(igraph::vcount(ig)))
#' g <- build_graph_from_igraph(ig)
#' sub <- igraph::delete_vertices(g, 1)
#' roles <- get_node_role_transition(list(full = g, subset = sub))
#' roles$counts
get_node_role_transition <- function(graph_obj_list, reference = NULL,
                                     module_col = "Modularity",
                                     zi_threshold = 2.5, pi_threshold = 0.62,
                                     role_col = NULL,
                                     comparisons = c("all", "adjacent")) {
  comparisons <- match.arg(comparisons)
  graphs <- .ggnv_comparison_graphs(graph_obj_list)
  pairs <- .ggnv_tracking_pairs(names(graphs), reference, comparisons)
  if (!is.numeric(zi_threshold) || length(zi_threshold) != 1L || !is.finite(zi_threshold)) {
    stop("`zi_threshold` must be a finite number.", call. = FALSE)
  }
  if (!is.numeric(pi_threshold) || length(pi_threshold) != 1L ||
      !is.finite(pi_threshold) || pi_threshold < 0 || pi_threshold > 1) {
    stop("`pi_threshold` must be a number between 0 and 1.", call. = FALSE)
  }
  info <- lapply(names(graphs), function(group) {
    .ggnv_node_roles(graphs[[group]], group, module_col, zi_threshold, pi_threshold, role_col)
  })
  names(info) <- names(graphs)

  transitions <- lapply(seq_len(nrow(pairs)), function(i) {
    a <- info[[pairs$group_a[i]]]
    b <- info[[pairs$group_b[i]]]
    ids <- union(a$name, b$name)
    from <- match(ids, a$name)
    to <- match(ids, b$name)
    old <- a$role[from]
    new <- b$role[to]
    status <- rep("retained", length(ids))
    status[which(old != new)] <- "changed"
    status[is.na(from)] <- "gained"
    status[is.na(to)] <- "lost"
    data.frame(group_a = rep(pairs$group_a[i], length(ids)),
               group_b = rep(pairs$group_b[i], length(ids)),
               name = ids, role_a = old, role_b = new, status = status,
               zi_a = a$zi[from], pi_a = a$pi[from], zi_b = b$zi[to], pi_b = b$pi[to])
  })
  counts <- lapply(transitions, function(d) {
    out <- dplyr::count(d, .data$group_a, .data$group_b,
                        .data$role_a, .data$role_b, .data$status)
    out$fraction <- out$n / nrow(d)
    out
  })
  list(node_info = dplyr::bind_rows(unname(info)),
       transitions = dplyr::bind_rows(transitions), counts = dplyr::bind_rows(counts),
       settings = list(pairs = pairs, reference = reference, comparisons = comparisons,
                       module_col = module_col, zi_threshold = zi_threshold,
                       pi_threshold = pi_threshold, role_col = role_col))
}
