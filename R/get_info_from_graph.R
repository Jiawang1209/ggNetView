#' Extract node and edge information from graph object
#'
#' @param graph_obj An graph object from build_graph_from_mat or build_graph_from_df.
#' The network object to be visualized.
#'
#' @returns A list containing \code{node_info} and \code{edge_info}.
#'   Matrix networks include \code{matrix_source} on nodes and
#'   \code{p_value} and \code{p_adjusted} on edges when present.
#'   For matrix builders called with \code{keep_stats = TRUE}, the edge
#'   table also includes \code{n_obs}. The additional \code{settings}
#'   component records the original method, transformation, adjustment,
#'   filters, sample size, eligible pairs (\code{candidate_pairs}), pairs
#'   with finite raw p-values (\code{tested_pairs}), and IDs removed as
#'   isolates after input preprocessing. These describe the original
#'   construction even if the graph was subsequently subset.
#'   For a differential graph from \code{\link{get_differential_network}},
#'   the edge table includes both correlations, their difference,
#'   uncertainty and test results for retained edges.
#' @export
#'
#' @examples
#' data(adjacency_matrix_example)
#' set.seed(1)
#' idx <- sample(ncol(adjacency_matrix_example), 80)
#' obj <- build_graph_from_adj_mat(adjacency_matrix_example[idx, idx])
#' info <- get_info_from_graph(obj)
#' names(info)
#' head(info$node_info)
#' head(info$edge_info)
get_info_from_graph <- function(graph_obj){
  # node info
  node_info <-  graph_obj %>%
    tidygraph::activate(nodes) %>%
    tidygraph::as_tibble() %>%
    dplyr::select(-dplyr::any_of(c("modularity", "modularity2", "modularity3")))

  node_info2 <- graph_obj %>%
    tidygraph::activate(nodes) %>%
    tidygraph::as_tibble() %>%
    dplyr::mutate(id = seq_len(dplyr::n())) %>%
    dplyr::select(name, id)


  # edge info
  edge_cols <- c("name_from", "name_to", "weight", "correlation", "corr_direction",
                 "p_value", "p_adjusted")
  settings <- igraph::graph_attr(graph_obj, "ggnv_edge_settings")
  if (!is.null(settings)) edge_cols <- c(edge_cols, "n_obs")
  if (isTRUE(igraph::graph_attr(graph_obj, "ggnv_differential"))) {
    edge_cols <- c(edge_cols, "r1", "r2", "delta", "change", "significant",
                   "valid_permutations", "valid_bootstrap", "ci_low", "ci_high")
  }
  edge_info <- graph_obj %>%
    tidygraph::activate(edges) %>%
    tidygraph::as_tibble() %>%
    dplyr::left_join(node_info2,
                     by = c("from" = "id")) %>%
    dplyr::rename(name_from = name) %>%
    dplyr::left_join(node_info2,
                     by = c("to" = "id")) %>%
    dplyr::rename(name_to = name) %>%
    dplyr::select(dplyr::any_of(edge_cols)) %>%
    dplyr::rename(from = name_from,
                  to = name_to)

  info <- list(node_info = node_info, edge_info = edge_info)
  if (!is.null(settings)) info$settings <- settings
  info
}
