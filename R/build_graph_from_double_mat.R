#' Build a network from two feature matrices
#'
#' @param mat1,mat2 Numeric matrices or data frames with features in rows
#'   and samples in columns. The two matrices must have the same samples.
#'   Named samples are aligned by ID. If either input lacks sample names,
#'   columns are paired by position. Use unique feature IDs across both
#'   inputs and the same IDs in the first column of \code{node_annotation}.
#' @param module.method Community detection algorithm. Choices are
#'   \code{"Fast_greedy"}, \code{"Walktrap"}, \code{"Edge_betweenness"}
#'   and \code{"Spinglass"}. Fast greedy uses an undirected projection.
#'   Spin glass is applied to each connected component separately.
#' @param node_annotation Optional data frame with feature IDs in its first
#'   column and node annotations in the remaining columns.
#' @param directed If \code{TRUE}, cross-matrix edges run from \code{mat1}
#'   to \code{mat2}. Within a matrix both directions are returned.
#' @param top_modules Number of largest modules to retain. Smaller modules
#'   are labelled \code{"Others"}. Use \code{Inf} to keep all modules.
#' @param seed Random seed for reproducible transformations and inference.
#' @param transfrom.method One transformation for every matrix or one per
#'   input in order, e.g. \code{c("log2", "none")}. Named vectors are
#'   matched to the matrix sources. Choices are \code{"none"}, \code{"scale"},
#'   \code{"center"}, \code{"log2"}, \code{"log10"}, \code{"ln"},
#'   \code{"rrarefy"} and \code{"rrarefy_relative"}. The spelling follows
#'   \code{\link{build_graph_from_mat}}.
#' @param r.threshold Optional minimum absolute correlation (inclusive).
#'   \code{NULL} disables this filter.
#' @param p.threshold Optional upper bound on the adjusted p-value (strict).
#'   \code{NULL} disables this filter. Use \code{proc = "none"} to filter
#'   raw p-values.
#' @param method One of \code{"cor"} (the default, using \code{psych::corr.test}),
#'   \code{"WGCNA"}, \code{"Hmisc"}, \code{"SPARCC"} or \code{"SpiecEasi"}.
#' @param cor.method Correlation method for \code{"cor"} and \code{"WGCNA"}.
#'   Choose \code{"pearson"}, \code{"spearman"} or \code{"kendall"}.
#'   \code{"Hmisc"} supports Pearson and Spearman only.
#' @param proc Multiplicity adjustment from \code{\link[stats]{p.adjust}}
#'   (default \code{"holm"}). Other choices are \code{"hochberg"},
#'   \code{"hommel"}, \code{"bonferroni"}, \code{"BH"}, \code{"BY"},
#'   \code{"fdr"} and \code{"none"}.
#' @param SpiecEasi.method Use \code{"mb"} (symmetrised regression coefficients)
#'   or \code{"glasso"} (partial correlations) for SPIEC-EASI.
#' @param sparcc_R Number of resampling replicates for SparCC p-values.
#' @param keep_stats Set to \code{TRUE} to also keep the number of matched,
#'   non-missing samples per pair (\code{n_obs}) and record the build
#'   settings for \code{\link{get_info_from_graph}}. The two p-value
#'   columns remain available by default.
#' @param edge_scope Use \code{"cross"} for edges between different matrices
#'   only (default), or \code{"all"} to include within-matrix pairs too.
#'
#' @details
#' Legacy calls retain all finite cross-matrix Pearson correlations.
#' Each transformation is applied separately after aligning samples.
#' The p-values for all unique feature pairs in the selected scope are
#' adjusted together before either threshold is applied. A missing p-value
#' cannot pass an active significance filter.
#'
#' SparCC and SPIEC-EASI jointly fit the stacked matrices before selecting
#' the requested pairs. Use these methods only for nonnegative inputs that
#' can be interpreted as a single composition. SPIEC-EASI uses the nonzero
#' StARS-selected estimates. It ignores both thresholds and \code{proc}
#' and returns \code{NA} in both p-value columns.
#'
#' @return A \code{tbl_graph}. The node field \code{matrix_source} identifies
#'   the input matrix (\code{"mat1"}, \code{"mat2"}, etc.). A conflicting
#'   annotation is retained with an \code{_annotation} suffix. Edges carry
#'   \code{correlation}, its absolute \code{weight}, \code{corr_direction},
#'   the raw \code{p_value} and the adjusted \code{p_adjusted}. Isolated
#'   nodes are removed. If no edges remain the result is an empty graph.
#' @export
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' mat1 <- matrix(stats::rnorm(15 * 20), nrow = 15, ncol = 20)
#' mat2 <- matrix(stats::rnorm(10 * 20), nrow = 10, ncol = 20)
#' rownames(mat1) <- paste0("A", seq_len(15))
#' rownames(mat2) <- paste0("B", seq_len(10))
#' colnames(mat1) <- colnames(mat2) <- paste0("sample", seq_len(20))
#' obj <- build_graph_from_double_mat(
#'   mat1          = mat1,
#'   mat2          = mat2,
#'   module.method = "Fast_greedy"
#' )
#' obj
#' }
build_graph_from_double_mat <- function(mat1,
                                        mat2,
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
    list(mat1 = mat1, mat2 = mat2), multi = FALSE, module.method = match.arg(module.method),
    node_annotation = node_annotation, directed = directed, top_modules = top_modules,
    seed = seed, transfrom.method = transfrom.method, r.threshold = r.threshold,
    p.threshold = p.threshold, method = method, cor.method = cor.method,
    proc = proc, SpiecEasi.method = SpiecEasi.method, sparcc_R = sparcc_R,
    edge_scope = edge_scope, keep_stats = keep_stats
  )
}
