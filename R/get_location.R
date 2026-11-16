#' @noRd
get_location <- function(graph_ly_final, graph_obj_sort){

  ggplot_node_df <- graph_ly_final %>%
    dplyr::select(name, x, y, dplyr::everything())
  if (!"id" %in% names(ggplot_node_df)) {
    ggplot_node_df$id <- seq_len(nrow(ggplot_node_df))
  }

  # Edge endpoints index the graph's vertex order, which need not equal the
  # coordinate table's module/degree order. Resolve identity before joining.
  graph_nodes <- tidygraph::as_tibble(tidygraph::activate(graph_obj_sort, nodes))
  coordinate_index <- match(graph_nodes$name, ggplot_node_df$name)
  if (anyNA(coordinate_index) || anyDuplicated(graph_nodes$name) ||
      anyDuplicated(ggplot_node_df$name)) {
    stop("Layout coordinates must identify each graph node exactly once.", call. = FALSE)
  }
  ggplot_edge_df <- tidygraph::as_tibble(tidygraph::activate(graph_obj_sort, edges))
  reserved <- c("from_id", "from_x", "from_y", "to_id", "to_x", "to_y")
  used <- union(names(ggplot_edge_df), reserved)
  for (column in intersect(reserved, names(ggplot_edge_df))) {
    replacement <- paste0(column, "_edge")
    suffix <- 2L
    while (replacement %in% used) {
      replacement <- paste0(column, "_edge_", suffix)
      suffix <- suffix + 1L
    }
    names(ggplot_edge_df)[match(column, names(ggplot_edge_df))] <- replacement
    used <- c(used, replacement)
  }
  original_columns <- names(ggplot_edge_df)
  ggplot_edge_df$from_id <- graph_nodes$name[ggplot_edge_df$from]
  ggplot_edge_df$to_id <- graph_nodes$name[ggplot_edge_df$to]
  ggplot_edge_df <- .ggnv_refresh_edge_positions(ggplot_edge_df, ggplot_node_df)
  ggplot_edge_df <- ggplot_edge_df[, c(original_columns, reserved), drop = FALSE]

  return(list(ggplot_node_df = ggplot_node_df,
              ggplot_edge_df = ggplot_edge_df))
}


# Reposition edges by their already resolved IDs without joining generic
# name/x/y columns that may also be user-supplied edge metadata.
.ggnv_refresh_edge_positions <- function(edge_data, node_data) {
  from <- match(edge_data$from_id, node_data$name)
  to <- match(edge_data$to_id, node_data$name)
  edge_data$from_x <- node_data$x[from]
  edge_data$from_y <- node_data$y[from]
  edge_data$to_x <- node_data$x[to]
  edge_data$to_y <- node_data$y[to]
  edge_data
}
