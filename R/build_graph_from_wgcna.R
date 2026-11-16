#' Build a graph object from WGCNA result
#'
#' @param wgcna_tom Long-format TOM edge data frame with \code{from},
#'   \code{to}, and numeric \code{weight}, as returned by
#'   [trans_TOM_in_WGCNA()].
#'   Numeric-coercible text weights from legacy edge matrices are retained;
#'   factor weights use their displayed numeric values.
#'
#' @param module Required precomputed module data frame with unique
#'   \code{ID} and \code{Module} columns. The legacy \code{NULL} default
#'   produces an informative error; modules are not inferred. Listed genes
#'   without incident edges are retained.
#' @param directed Logical (default: \code{FALSE}).
#' Whether edges between nodes are directed.
#' @param seed nteger (default = 1115).
#' Random seed for reproducibility.
#' @param node_annotation Data Frame
#' The annotation file of nodes in network
#'
#' Conflicting generated node-column names are retained with an
#' \code{_annotation} suffix (uniquified when necessary).
#' @returns An graph object representing the correlation network.
#' Node/edge attributes from WGCNA TOM matrix (optionally) module labels.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # `wgcna_tom` is a long-format TOM edge list (from, to, weight)
#' # produced by `trans_TOM_in_WGCNA()`, and `module` is the WGCNA
#' # module-assignment data frame with columns (ID, Module).
#' obj <- build_graph_from_wgcna(
#'   wgcna_tom = wgcna_tom,
#'   module    = module
#' )
#' }
build_graph_from_wgcna <- function(wgcna_tom,
                                   module = NULL,
                                   node_annotation = NULL,
                                   directed = FALSE,
                                   seed = 1115){

  if (!is.data.frame(module) || !all(c("ID", "Module") %in% names(module))) {
    stop("`module` must be a data frame with ID and Module columns; supply precomputed module assignments.", call. = FALSE)
  }
  if (anyNA(module$ID) || anyDuplicated(module$ID)) {
    stop("`module$ID` must contain unique, non-missing feature IDs.", call. = FALSE)
  }
  if (is.matrix(wgcna_tom)) wgcna_tom <- as.data.frame(wgcna_tom)
  if (!is.data.frame(wgcna_tom) || ncol(wgcna_tom) < 3L ||
      !"weight" %in% names(wgcna_tom)) {
    stop("`wgcna_tom` must be a long-format edge data frame with from, to and numeric weight; use trans_TOM_in_WGCNA() for a TOM matrix.", call. = FALSE)
  }
  # as.matrix(edge_df) commonly turns numeric weights into strings along with
  # the gene IDs. Preserve those historically accepted values and attributes;
  # factors must use their labels rather than integer level codes.
  if (is.factor(wgcna_tom$weight)) wgcna_tom$weight <- as.character(wgcna_tom$weight)
  if (!is.numeric(wgcna_tom$weight) &&
      (!is.character(wgcna_tom$weight) || anyNA(suppressWarnings(as.numeric(wgcna_tom$weight))))) {
    stop("`wgcna_tom$weight` must contain numeric or numeric-coercible values.", call. = FALSE)
  }
  .ggnv_local_seed(seed)

  # Build the igraph with `module` as the authoritative vertex list.
  #
  # Subtle but important: downstream sparsification (e.g. a `threshold`
  # or `top_k` pass inside `trans_TOM_in_WGCNA()`) can remove every edge
  # incident to some gene.  If we inferred the vertex set from the edge
  # list alone (as the previous implementation effectively did via
  # `as_tbl_graph(wgcna_tom)`), those edgeless genes would silently
  # disappear from the plot even though `module` explicitly lists them.
  #
  # Passing only the ID column of `module` as `vertices` pins the full
  # vertex set without also smuggling in `Module`/other columns as
  # vertex attributes -- that lets the standard `left_join(module, ...)`
  # below attach `Module` cleanly, without triggering name collisions
  # (`Module.x` / `Module.y`) that would break `factor(Module)`.
  g <- igraph::graph_from_data_frame(
    d        = wgcna_tom,
    vertices = if (is.null(module)) NULL else module[, "ID", drop = FALSE],
    directed = directed
  )

  if (is.null(node_annotation)) {
    graph_obj <- tidygraph::as_tbl_graph(g) %>%
      tidygraph::left_join(module, by = c("name" = "ID")) %>%
      tidygraph::mutate(modularity = factor(Module),
                        modularity2 = factor(modularity),
                        modularity3 = as.character(modularity2),
                        Modularity = modularity2,
                        Degree = tidygraph::centrality_degree(mode = "out"),
                        Strength = tidygraph::centrality_degree(weights = weight)
      ) %>%
      tidygraph::arrange(Modularity, desc(Degree))
  }else{

    graph_obj <- tidygraph::as_tbl_graph(g) %>%
      tidygraph::left_join(module, by = c("name" = "ID")) %>%
      tidygraph::mutate(modularity = factor(Module),
                        modularity2 = factor(modularity),
                        modularity3 = as.character(modularity2),
                        Modularity = modularity2,
                        Degree = tidygraph::centrality_degree(mode = "out"),
                        Strength = tidygraph::centrality_degree(weights = weight)
      ) %>%
      tidygraph::arrange(Modularity, desc(Degree)) %>%
      .ggnv_join_node_annotation(node_annotation)
  }

  return(graph_obj)
}
