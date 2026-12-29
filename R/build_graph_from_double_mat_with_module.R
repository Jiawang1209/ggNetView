#' Build a two-matrix network with user-supplied modules
#'
#' @inheritParams build_graph_from_double_mat
#' @param node_annotation A data frame with feature IDs in the first column
#'   and a \code{Modularity} column giving the module for every node.
#'   Module sizes are ranked after filtering the network.
#'   For compatibility, the default unfiltered Pearson network with
#'   supplied modules retains pairs with undefined correlations as missing
#'   weights. Setting either threshold removes such pairs.
#' @inherit build_graph_from_double_mat details return
#' @export
#'
#' @examples
#' data(BASV_tab)
#' data(FASV_tab)
#' data(double_mat_node_df_with_modularity)
#' obj <- build_graph_from_double_mat_with_module(
#'   BASV_tab, FASV_tab, node_annotation = double_mat_node_df_with_modularity,
#'   cor.method = "spearman", r.threshold = 0.5, proc = "BH"
#' )
build_graph_from_double_mat_with_module <- function(mat1,
                                                    mat2,
                                                    node_annotation = NULL,
                                                    directed = FALSE,
                                                    top_modules = 15,
                                                    seed = 1115,
                                                    transfrom.method = "none",
                                                    r.threshold = NULL,
                                                    p.threshold = NULL,
                                                    method = "cor",
                                                    cor.method = "pearson",
                                                    proc = "holm",
                                                    SpiecEasi.method = "mb",
                                                    sparcc_R = 20,
                                                    edge_scope = "cross",
                                                    keep_stats = FALSE) {
  .ggnv_matrix_graph(
    list(mat1 = mat1, mat2 = mat2), multi = FALSE, module.method = NULL,
    node_annotation = node_annotation, directed = directed, top_modules = top_modules,
    seed = seed, transfrom.method = transfrom.method, r.threshold = r.threshold,
    p.threshold = p.threshold, method = method, cor.method = cor.method,
    proc = proc, SpiecEasi.method = SpiecEasi.method, sparcc_R = sparcc_R,
    edge_scope = edge_scope, keep_stats = keep_stats
  )
}
