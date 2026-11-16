#' Reorder the Modularity from graph object
#'
#' @param graph_obj An graph object from build_graph_from_mat or build_graph_from_df.
#' The network object to be visualized.
#' @param order a character vectors
#'
#' @returns  An graph object with reorder
#' @export
#'
#' @examples
#' data(ppi_example)
#' obj <- build_graph_from_df(
#'   df              = ppi_example$ppi,
#'   node_annotation = ppi_example$annotation
#' )
#' current <- levels(get_graph_nodes(obj)$Modularity)
#' obj2 <- order_graph(obj, order = rev(current))
#' levels(get_graph_nodes(obj2)$Modularity)
order_graph <- function(graph_obj, order){
  graph_obj <- tidygraph::activate(graph_obj, nodes)
  node_df <- tidygraph::as_tibble(graph_obj)
  graph_obj <- graph_obj %>%
    tidygraph::mutate(Modularity = factor(Modularity, levels = order, ordered = TRUE),
                      modularity2 = Modularity,
                      modularity3 = as.character(Modularity))
  if ("modularity" %in% names(node_df)) {
    graph_obj <- tidygraph::mutate(graph_obj, modularity = Modularity)
  }
  igraph::set_graph_attr(graph_obj, ".modularity_user_ordered", TRUE)
}
