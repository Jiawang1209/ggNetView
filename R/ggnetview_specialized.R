#' Render a circular dendrogram or pie network
#'
#' Supply missing display fields on a copy of the graph.
#'
#' @inheritParams ggNetView
#' @param adjust_tree Optional function of the circular layout and graph
#'   that returns updated node coordinates before ggraph builds the layers.
#'   \code{NULL} preserves the original tree. Pie plots skip this step.
#' @param auto_padding Gap in mm for draw-time separation, or \code{NULL}.
#' @noRd
.ggnv_special_plot <- function(graph_obj, layout, node_alpha,
                                edge_alpha, node_color_values,
                                node_fill_values, return_layout, adjust_tree = NULL,
                                auto_padding = NULL) {
  ig <- tidygraph::as.igraph(graph_obj)
  nd <- as.data.frame(tidygraph::as_tibble(tidygraph::activate(graph_obj, nodes)))
  n <- igraph::vcount(ig)
  if (n == 0L) stop("`graph_obj` has zero vertices.", call. = FALSE)
  ids <- if ("name" %in% names(nd)) as.character(nd$name) else
    if ("node" %in% names(nd)) as.character(nd$node) else as.character(seq_len(n))
  if (!"name" %in% names(nd)) ig <- igraph::set_vertex_attr(ig, "name", value = ids)
  palette <- c('#66c2a5', '#fc8d62', '#a6d854', '#e78ac3')
  capture <- NULL

  if (isTRUE(layout == "dendrogram")) {
    if (!"node" %in% names(nd)) ig <- igraph::set_vertex_attr(ig, "node", value = ids)
    if (!"node_size" %in% names(nd)) {
      sizes <- if ("Degree" %in% names(nd)) nd$Degree else igraph::degree(ig)
      ig <- igraph::set_vertex_attr(ig, "node_size", value = sizes)
    }
    if (!"type" %in% names(nd)) {
      types <- if ("Modularity" %in% names(nd)) as.character(nd$Modularity) else rep("Network", n)
      ig <- igraph::set_vertex_attr(ig, "type", value = types)
    }
    graph_obj <- tidygraph::as_tbl_graph(ig)
    ly <- ggraph::create_layout(graph_obj, layout = "dendrogram", circular = TRUE)
    if (!is.null(adjust_tree)) ly <- adjust_tree(ly, graph_obj)
    values <- node_color_values
    if (is.null(values)) {
      edge_sources <- unique(igraph::ends(ig, igraph::E(ig), names = FALSE)[, 1L])
      needed <- max(length(unique(igraph::V(ig)$type)), length(unique(igraph::V(ig)$node[edge_sources])))
      values <- rep(palette, length.out = max(length(palette), needed))
    }
    p <- ggraph::ggraph(ly) +
      ggraph::geom_node_point(ggplot2::aes(size = node_size, color = type), alpha = node_alpha) +
      ggraph::geom_edge_diagonal(ggplot2::aes(color = node1.node), alpha = edge_alpha) +
      ggraph::scale_edge_color_manual(values = values) +
      ggplot2::scale_color_manual(values = values) +
      ggplot2::scale_size(range = c(3, 15)) +
      ggraph::geom_node_text(
        ggplot2::aes(x = 1.0175 * x, y = 1.0175 * y, label = node,
                      angle = -((-ggraph::node_angle(x, y) + 90) %% 180) + 90,
                      filter = leaf, color = type),
        size = 2, hjust = 'outward') +
      ggraph::geom_node_text(
        ggplot2::aes(label = node, filter = !leaf, color = type),
        fontface = "bold", size = 3, family = "sans") +
      ggplot2::coord_fixed(clip = "off") + theme_ggnetview()
    if (!is.null(auto_padding)) {
      if (isTRUE(return_layout)) capture <- new.env(parent = emptyenv())
      p <- .ggnv_auto_overlap(p, auto_padding, layout, tree = TRUE, capture = capture)
    }
  } else {
    # Read components from the supplied annotation, before the layout adds
    # coordinates/indices. Column names are user data, not a reserved-name
    # blacklist; logical compositions are supported by scatterpie as 0/1.
    components <- names(nd)[vapply(nd, function(x) is.numeric(x) || is.logical(x), logical(1))]
    # Preserve the historical convention: composition columns follow the ID.
    id_column <- if ("name" %in% names(nd)) "name" else
      if ("node" %in% names(nd)) "node" else NULL
    if (!is.null(id_column)) {
      after_id <- which(seq_along(nd) > match(id_column, names(nd)))
      components <- intersect(components, names(nd)[after_id])
    }
    if (length(components) == 0L) {
      stop("Pie plots require numeric or logical composition columns in the node annotation.", call. = FALSE)
    }
    # Preserve the historical pie layout backend rather than introducing
    # package-specific coordinate constructors with different vertex orders.
    ly <- ggraph::create_layout(tidygraph::as_tbl_graph(ig), layout = layout)
    graph_obj <- tidygraph::as_tbl_graph(ig)
    values <- node_fill_values
    if (is.null(values)) values <- rep(palette, length.out = max(length(palette), length(components)))
    p <- ggraph::ggraph(ly, layout = "manual", x = ly[["x"]], y = ly[["y"]]) +
      ggraph::geom_edge_link(color = "#6baed6") +
      scatterpie::geom_scatterpie(data = ly, cols = components,
                                  colour = "#000000", pie_scale = 2) +
      ggplot2::scale_fill_manual(values = values) +
      ggplot2::coord_fixed() + theme_ggnetview()
  }
  if (!isTRUE(return_layout)) return(p)
  # Match the standard return_layout contract and original graph vertex order.
  ld <- as.data.frame(ly)
  if (".ggraph.orig_index" %in% names(ld)) ld <- ld[order(ld$.ggraph.orig_index), , drop = FALSE]
  centroids <- data.frame(ID = character(), x = numeric(), y = numeric())
  if ("Modularity" %in% names(ld)) {
    centroids <- ld %>%
      dplyr::filter(as.character(.data$Modularity) != "Others") %>%
      dplyr::group_by(.data$Modularity) %>%
      dplyr::summarise(x = mean(.data$x), y = mean(.data$y), .groups = "drop") %>%
      dplyr::mutate(ID = as.character(.data$Modularity)) %>%
      dplyr::select("ID", "x", "y")
  }
  result <- list(graph_ly_final = ld, graph_obj = graph_obj,
                 ggplot_data = get_location(ld, graph_obj), module_centroids = centroids)
  if (!is.null(capture)) {
    # Use the same point scale and stroke as .ggnv_finish_tree() for a
    # fixed-span replay. The snapshot itself stays in original vertex order.
    attr(result, "ggnv_settings") <- list(
      tree = TRUE, auto_overlap = TRUE, capture = capture, overlap_padding = auto_padding,
      node_size = "node_size", node_size_range = c(3, 15), node_stroke = .55, module_strength = 0
    )
  }
  list(plot = p, layout_data = result)
}
