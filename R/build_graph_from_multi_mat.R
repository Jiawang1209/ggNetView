#' Build a network from two or more feature matrices
#'
#' @inheritParams build_graph_from_double_mat
#' @param mat1,mat2 Numeric matrices with features in rows and samples in
#'   columns. Features must have distinct IDs across all inputs. Only
#'   samples shared by all inputs are used, in the order of \code{mat1}.
#' @param ... More feature matrices, named or positional. Name all
#'   non-matrix arguments after \code{...} explicitly. Named extra matrices
#'   supply the corresponding \code{matrix_source} labels.
#' @param directed If \code{TRUE}, return both directions for each retained
#'   pair. Both arcs share one statistical test.
#' @inherit build_graph_from_double_mat details return
#' @export
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' mat1 <- matrix(stats::rnorm(10 * 20), nrow = 10, ncol = 20)
#' mat2 <- matrix(stats::rnorm(10 * 20), nrow = 10, ncol = 20)
#' mat3 <- matrix(stats::rnorm(10 * 20), nrow = 10, ncol = 20)
#' rownames(mat1) <- paste0("A", seq_len(10))
#' rownames(mat2) <- paste0("B", seq_len(10))
#' rownames(mat3) <- paste0("C", seq_len(10))
#' colnames(mat1) <- colnames(mat2) <- colnames(mat3) <-
#'   paste0("sample", seq_len(20))
#' obj <- build_graph_from_multi_mat(
#'   mat1          = mat1,
#'   mat2          = mat2,
#'   mat3,
#'   module.method = "Fast_greedy"
#' )
#' obj
#' }
build_graph_from_multi_mat <- function(mat1,
                                       mat2,
                                       ...,
                                       module.method = c("Fast_greedy", "Walktrap", "Edge_betweenness", "Spinglass"),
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
    list(mat1 = mat1, mat2 = mat2, ...), multi = TRUE, module.method = match.arg(module.method),
    node_annotation = node_annotation, directed = directed, top_modules = top_modules,
    seed = seed, transfrom.method = transfrom.method, r.threshold = r.threshold,
    p.threshold = p.threshold, method = method, cor.method = cor.method,
    proc = proc, SpiecEasi.method = SpiecEasi.method, sparcc_R = sparcc_R,
    edge_scope = edge_scope, keep_stats = keep_stats
  )
}
