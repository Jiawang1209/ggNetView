#' Create network topology
#'
#' Generates a data frame containing network topology information from either a
#' pre-built graph object or directly from an adjacency matrix.
#'
#' @details Shortest-path summaries (distance, diameter, betweenness,
#'   closeness, efficiency and efficiency-derived vulnerability/information
#'   centrality) use unweighted paths for both target and random networks.
#'   Association strengths are not treated as path lengths. Spectral and
#'   community summaries retain their existing strength-weight conventions.
#'   For directed input, modularity alone uses an undirected projection with
#'   reciprocal strengths summed; other summaries retain their stated path
#'   conventions. Random comparison graphs retain the target's directedness.
#'   With \code{bootstrap = 0}, no robustness or random-network simulations
#'   are performed and their unavailable estimates are returned as missing.
#'   If correlation thresholds retain no associations, static graph topology
#'   remains available while correlation-derived estimates are missing.
#'
#' @param graph_obj An graph object from build_graph_from_mat or build_graph_from_df.
#'   The network object to be visualized.
#' @param graph_obj_list A list of graph objects. Optional alternative to
#'   \code{graph_obj}. Each element is analyzed separately.
#' @param mat Numeric Matrix (default = NULL)
#' The matrix to build graph_obj
#' @param graph_mat_list A list of matrices corresponding to
#'   \code{graph_obj_list}. Optional. Each element is paired with the graph
#'   object at the same position and used for topology analysis separately.
#' @param transfrom.method Character.
#'Data transformation methods applied before correlation analysis.
#' Options include:
#' "none" (raw data),
#' "scale" (z-score standardization),
#' "center" (mean centering only),
#' "log2" (log2 transfrom),
#' "log10" (log10 transfrom),
#' "ln" (natural transfrom ),
#' "rrarefy" (random rarefaction using \code{vegan::rrarefy}),
#' "rrarefy_relative" (rarefy then convert to relative abundance).
#' @param r.threshold Numeric.
#' Correlation coefficient threshold; edges are kept only if |r| >= r.threshold.
#' @param p.threshold Numeric.
#' Significance threshold for correlations; edges are kept only if p < p.threshold.
#' @param method Character.
#' Relationship analysis methods.
#' Options include: "WGCNA", "SpiecEasi", "SPARCC" and "cor".
#' @param cor.method Character.
#' Correlation analysis method.
#' Options include "pearson", "kendall", and "spearman".
#' @param proc Character.
#' Correlation p-value adjustment methods.
#' Options include:
#' "holm", "hochberg", "hommel", "bonferroni",
#' "BH", "BY", "fdr", and "none".
#' @param SpiecEasi.method Character. Inverse-covariance estimation method
#'   passed to SpiecEasi when \code{method = "SpiecEasi"}.
#'   One of \code{"mb"} (Meinshausen-Buehlmann, default) or \code{"glasso"}.
#' @param sparcc_R Integer.
#' Number of bootstrap/permutation replicates for SparCC p-values (when \code{method = "SPARCC"}).
#' Default 20.
#' @param bootstrap Numeric  (default = 100).
#' Number of bootstrap iterations for stability analysis
#' @param seed Integer (default = 1115).
#' Random seed for reproducibility. The correlation/network estimation
#' (e.g. SparCC, SpiecEasi, rarefaction) and robustness resampling steps use
#' random number generation; setting this makes results deterministic and
#' consistent with \code{get_network_topology_parallel()}.
#'
#' @returns A list containing topology output and robustness output for a single
#'   network. When \code{graph_obj_list} is provided, returns a named list of
#'   such results.
#' @export
#'
#' @examples
#' \donttest{
#' data(ppi_example)
#' obj <- build_graph_from_df(
#'   df              = ppi_example$ppi,
#'   node_annotation = ppi_example$annotation
#' )
#' topo <- get_network_topology(graph_obj = obj, bootstrap = 10)
#' head(topo$topology)
#' }
get_network_topology <- function(graph_obj = NULL,
                                 graph_obj_list = NULL,
                                 mat = NULL,
                                 graph_mat_list = NULL,
                                 transfrom.method = c("none", "scale", "center", "log2", "log10", "ln", "rrarefy", "rrarefy_relative"),
                                 r.threshold = 0.7,
                                 p.threshold = 0.05,
                                 method = c("WGCNA", "SpiecEasi", "SPARCC", "cor"),
                                 cor.method = c("pearson", "kendall", "spearman"),
                                 proc = c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"),
                                 SpiecEasi.method = c("mb", "glasso"),
                                 sparcc_R = 20,
                                 bootstrap = 100,
                                 seed = 1115){
  .ggnv_run_topology(
    graph_obj, graph_obj_list, mat, graph_mat_list, seed, bootstrap,
    settings = list(
      method = match.arg(method), transfrom.method = match.arg(transfrom.method),
      cor.method = match.arg(cor.method), proc = match.arg(proc),
      SpiecEasi.method = match.arg(SpiecEasi.method), sparcc_R = sparcc_R,
      r.threshold = r.threshold, p.threshold = p.threshold
    )
  )
}
