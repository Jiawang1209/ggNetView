#' Structural perturbation ("virtual attack") of a network
#'
#' Repeatedly removes nodes from a network -- at random, by targeted
#' attack on a centrality, or by knocking out a named module / node set --
#' recomputes a panel of connectivity-sensitive topology metrics after
#' each removal, and returns the resulting *perturbation curve* together
#' with a single-number robustness index (trapezoidal attack-curve area).
#' This is the structural ("type 1") virtual-perturbation analysis: it asks how the
#' network falls apart as nodes are progressively lost.
#'
#' The random strategy is the multi-metric generalisation of the
#' node-removal robustness already computed inside
#' [get_network_topology()]; the targeted / module / manual strategies
#' answer "which nodes (or whole modules) hold the network together?".
#'
#' @section Strategies:
#' \describe{
#'   \item{`"random"`}{Remove a random subset at each fraction, repeated
#'     `bootstrap` times; mean / sd / se are reported. Seeded for
#'     reproducibility.}
#'   \item{`"targeted"`}{Rank nodes by `centrality` and remove them in
#'     order (most-central first by default). The classic intentional
#'     attack -- usually far more damaging than random failure.}
#'   \item{`"module"`}{Knock out every node whose `module_col` label is
#'     in `target`; reported as a before/after comparison.}
#'   \item{`"group"`}{Remove each level of `group_by` separately from
#'     the intact graph. Use this for taxonomic ranks and functional guilds.}
#'   \item{`"manual"`}{Knock out the exact node `name`s given in
#'     `target`; reported as a before/after comparison.}
#' }
#'
#' @section Metrics tracked after each removal:
#' \describe{
#'   \item{`LCC_fraction`}{Size of the largest connected component as a
#'     fraction of the *original* node count (the main attack curve).}
#'   \item{`N_components`}{Number of connected components.}
#'   \item{`Natural_connectivity`}{`log(mean(exp(eigenvalues(A))))`; a
#'     spectral robustness measure that varies smoothly and does not
#'     jump discretely the way component counts do. For directed input,
#'     \code{A} is the unweighted undirected union projection: either arc
#'     creates one undirected edge, so the statistic is invariant to node order.}
#'   \item{`Efficiency`}{Mean of `1 / shortest-path-distance`, using
#'     unweighted paths consistently before and after removal.}
#'   \item{`Mean_degree`, `Density`, `Transitivity_global`,
#'     `Modularity`}{Standard summaries recomputed on the survivor
#'     subgraph. For directed input, modularity uses the same undirected
#'     projection as \code{get_network_topology()}, summing the strengths
#'     of reciprocal edges.}
#' }
#'
#' @param graph_obj A `tbl_graph` from any `build_graph_from_*()`
#'   constructor.
#' @param strategy Character. One of `"random"`, `"targeted"`,
#'   `"module"`, `"manual"`, `"group"`.
#' @param centrality Character. Used when `strategy = "targeted"`.
#'   One of `"degree"`, `"strength"`, `"betweenness"`, `"closeness"`,
#'   `"eigenvector"`, `"ivi"`. Betweenness and closeness use unweighted
#'   paths; eigenvector uses raw edge strengths. `"strength"` uses the
#'   `weight` edge attribute; `"ivi"` requires the `influential` package.
#' @param target Character vector. The module label(s) (when
#'   `strategy = "module"`) or node `name`s (when `strategy = "manual"`)
#'   to remove. For a group scan choose one or more levels, or
#'   `"all"` (also the default when target is NULL).
#' @param module_col Character (default `"Modularity"`). Node column
#'   holding module labels, used when `strategy = "module"`.
#' @param fractions Numeric vector in `(0, 1]`. Removal fractions for
#'   `"random"` / `"targeted"`. Default `seq(0.05, 1, by = 0.05)`.
#'   Node counts are rounded from `n * fraction`; the curve retains the
#'   requested fraction coordinates, including when zero nodes are removed.
#' @param decreasing Logical (default `TRUE`). For `"targeted"`, remove
#'   the most-central nodes first (`TRUE`) or least-central first
#'   (`FALSE`).
#' @param bootstrap Integer (default `100`). Number of random repetitions
#'   for `strategy = "random"` or a null model.
#' @param seed Integer (default `123`). Seed for the random strategy, so
#'   results are reproducible.
#' @param plot Logical (default `TRUE`). Attach a ready-made attack-curve
#'   ggplot of `LCC_fraction` (only for `"random"` / `"targeted"`).
#'
#' @param graph_obj_list A uniquely named list of tbl_graph objects instead
#'   of `graph_obj`. Group scans use the union of labels. An absent level
#'   has missing outcomes and status `"absent"`, never zero effect.
#' @param group_by Node column for `strategy = "group"`, such as `"Family"`.
#'   In contrast, `"module"` removes the union of all requested levels at once.
#' @param null_model Optional random reference for non-random removals.
#'   `"random"` matches count, `"degree"` matches counts at each exact
#'   original total degree, and `"abundance"` matches abundance strata.
#' @param abundance_col Numeric nonnegative node column for abundance matching.
#' @param match_bins Number of empirical quantile bins for abundance matching.
#'   Tied values stay together and repeated boundaries are collapsed.
#' @param adaptive For targeted attacks, rerank the remaining vertices after
#'   each deletion instead of ranking once. Ties retain vertex order.
#' @param return_graph Return survivor graphs and records of removals.
#' @param keep_isolates Keep isolates in survivor graphs and their metrics.
#'   If FALSE, after a nonempty removal also drop all isolates. Fractions
#'   count deliberately selected vertices only. Adaptive ranks use only
#'   deliberate deletions so that each strategy has the same deletion budget.
#' @param update_centrality Refresh Degree, Strength and legacy Segree
#'   (if present) on the returned graph. Other annotations are retained.
#' @param recompute_modules Replace the returned module attributes with a
#'   fast-greedy partition. Default FALSE retains the original annotations.
#'   The Modularity metric always uses a new fit when defined.
#' @param exclude Labels to omit from automatic group scans (case-insensitive).
#'   Explicit targets override this filter. Missing labels are never targeted.
#' @section Matched references:
#' Reference sets are drawn without replacement within each stratum, from
#' the entire vertex set, including the observed set. Equivalent strata
#' counts share the same draws within a graph. Loss is before minus after.
#' The two-sided Monte Carlo P value is twice the smaller inclusive tail
#' probability with a plus-one correction, capped at one. BH adjustment
#' pools tested rows in this call. These are within-graph reference tests,
#' not tests of treatment differences. A fixed knockout integrates over
#' only its observed interval. Compare losses rather than areas across
#' different removal fractions.
#' @returns A list with:
#'   \itemize{
#'     \item `curve`: long data frame (`strategy`, `fraction`, `metric`,
#'       `value`, and for random `value_sd` / `value_se`).
#'     \item `robustness_index`: data frame with `R_index`, the trapezoidal
#'       area under the `LCC_fraction` curve over the sampled fraction range,
#'       including the initial fraction zero. Partial grids and module/manual
#'       before/after comparisons are integrated only up to their last observed
#'       fraction, without extrapolation or normalization. This fraction-aware
#'       area differs from the discrete Schneider sum and the historical
#'       equal-weight mean of sampled values.
#'     \item `plot`: ggplot of the LCC attack curve, or `NULL`.
#'   }
#'
#' Group scans, lists, null models, adaptive attacks, isolate filtering and
#' graph returns also include `settings` and a long `topology` table.
#' `relative_loss` divides loss by the absolute baseline (NA at zero).
#' Matched results include `null_mean`, `null_sd`, `n_null`, `SES` (loss
#' minus null mean divided by null SD, missing at zero SD), `p_value`
#' and `FDR`. With `return_graph = TRUE`, `graph` is a tbl_graph for
#' one snapshot or a list named by target or fraction for multiple
#' snapshots, nested by network for list input. For random curves the
#' snapshot represents the first draw at that fraction, while the curve
#' summarizes all draws. `removed_nodes` and `removed_edges` retain IDs
#' and annotations. Node `reason` distinguishes selected from isolated.
#'
#' @references
#' Albert R, Jeong H, Barabasi AL (2000). "Error and attack tolerance of
#' complex networks." \emph{Nature} 406:378-382.
#' Schneider CM et al. (2011). "Mitigation of malicious attacks on
#' networks." \emph{PNAS} 108(10):3838-3841.
#'
#' @seealso [get_node_influence()] for abundance-influence propagation;
#'   [press_perturbation()] for the press-perturbation approximation;
#'   [get_network_topology()] for static network-level metrics.
#'
#' @md
#' @export
#'
#' @examples
#' toy <- igraph::make_ring(8)
#' igraph::V(toy)$name <- letters[1:8]
#' igraph::V(toy)$Family <- rep(c("A", "B"), 4)
#' g <- tidygraph::as_tbl_graph(toy)
#' scan <- get_network_perturbation(g, "group", group_by = "Family",
#'   target = "all", null_model = "degree", bootstrap = 19, return_graph = TRUE)
#' scan$graph$A
#' ggnetview_perturbation_heatmap(scan)
#' targeted <- get_network_perturbation(g, "targeted", adaptive = TRUE)
#' get_network_critical_point(targeted)
#' \donttest{
#' data(ppi_example)
#' obj <- build_graph_from_df(
#'   df              = ppi_example$ppi,
#'   node_annotation = ppi_example$annotation
#' )
#' res <- get_network_perturbation(obj, strategy = "targeted",
#'                                 centrality = "degree")
#' head(res$curve)
#' res$robustness_index
#' }
get_network_perturbation <- function(
  graph_obj = NULL,
  strategy   = c("random", "targeted", "module", "manual", "group"),
  centrality = c("degree", "strength", "betweenness", "closeness",
                 "eigenvector", "ivi"),
  target     = NULL,
  module_col = "Modularity",
  fractions  = seq(0.05, 1, by = 0.05),
  decreasing = TRUE,
  bootstrap  = 100,
  seed       = 123,
  plot       = TRUE,
  graph_obj_list = NULL,
  group_by = NULL,
  null_model = c("none", "random", "degree", "abundance"),
  abundance_col = NULL,
  match_bins = 5L,
  adaptive = FALSE,
  return_graph = FALSE,
  keep_isolates = TRUE,
  update_centrality = TRUE,
  recompute_modules = FALSE,
  exclude = c("Unassigned", "Unclassified", "Unknown", "Others")
) {
  strategy <- match.arg(strategy)
  centrality <- match.arg(centrality)
  null_model <- match.arg(null_model)
  multiple <- !is.null(graph_obj_list)
  if (multiple) {
    if (!is.null(graph_obj)) stop("Supply either `graph_obj` or `graph_obj_list`, not both.")
    ids <- names(graph_obj_list)
    if (!is.list(graph_obj_list) || !length(graph_obj_list) || is.null(ids) ||
        anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
      stop("`graph_obj_list` must be a nonempty, uniquely named list.", call. = FALSE)
    }
  } else graph_obj_list <- list(network = graph_obj)
  graphs <- lapply(graph_obj_list, .ggnv_attack_input)
  flags <- list(adaptive = adaptive, return_graph = return_graph, keep_isolates = keep_isolates,
                update_centrality = update_centrality, recompute_modules = recompute_modules,
                decreasing = decreasing)
  for (nm in names(flags)) {
    x <- flags[[nm]]
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
      stop(sprintf("`%s` must be TRUE or FALSE.", nm), call. = FALSE)
    }
  }
  if (adaptive && strategy != "targeted") stop("`adaptive` requires strategy = 'targeted'.")
  if (strategy == "random" && null_model != "none") {
    stop("Choose a non-random removal strategy to use `null_model`.", call. = FALSE)
  }
  if (strategy %in% c("random","targeted") &&
      (!is.numeric(fractions) || !length(fractions) ||
       any(!is.finite(fractions) | fractions <= 0 | fractions > 1))) {
    stop("`fractions` must be a non-empty numeric vector in (0, 1].", call. = FALSE)
  }
  if (return_graph && strategy %in% c("random","targeted") && anyDuplicated(as.character(fractions))) {
    stop("`fractions` must be distinct when returning graphs.", call. = FALSE)
  }
  count <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= 1 && x <= .Machine$integer.max && x == floor(x)
  if ((strategy == "random" || null_model != "none") && !count(bootstrap)) {
    stop("`bootstrap` must be a positive integer.", call. = FALSE)
  }
  if (null_model == "abundance" && !count(match_bins)) {
    stop("`match_bins` must be a positive integer.", call. = FALSE)
  }
  if (strategy %in% c("module", "manual") && !length(target)) {
    stop("`target` must be supplied for strategy = '", strategy, "'.", call. = FALSE)
  }
  if (!is.null(target)) {
    target <- unique(as.character(target))
    if (anyNA(target) || any(!nzchar(target))) stop("Missing or empty `target`.")
  }
  column <- if (strategy == "group") group_by else module_col
  if (strategy %in% c("group","module") &&
      (!is.character(column) || length(column) != 1L || is.na(column) || !nzchar(column))) {
    stop("Supply a node column in `group_by` (group) or `module_col` (module).")
  }
  groups <- if (strategy %in% c("group", "module")) {
    .ggnv_attack_groups(graphs, column, target, exclude, strategy == "group")
  }
  targets <- switch(strategy, group = groups$targets,
                    manual =, module = paste(target, collapse = ", "), strategy)
  extended <- multiple || strategy == "group" || adaptive || return_graph ||
    !keep_isolates || null_model != "none"
  opts <- c(list(strategy = strategy, centrality = centrality, fractions = fractions,
                 target = target, group_by = column, null_model = null_model,
                 abundance_col = abundance_col, match_bins = match_bins, seed = seed,
                 bootstrap = bootstrap, plot = plot, multiple = multiple,
                 extended = extended, exclude = exclude), flags)
  if (strategy == "random" || extended) .ggnv_local_seed(seed)
  results <- lapply(names(graphs), function(id) {
    .ggnv_attack_network(graphs[[id]], id, targets, groups$labels[[id]], opts)
  })
  names(results) <- names(graphs)
  .ggnv_attack_result(results, opts)
}
