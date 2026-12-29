#' Compare network topology across groups by permuting sample labels
#'
#' Fit a network in each group and compare all target statistics from
#' [get_network_topology()]. Permute whole sample labels, keeping group
#' sizes fixed. Each allocation repeats preprocessing, association estimation,
#' multiple testing, edge selection, removal of isolates and topology analysis.
#' For differences between individual associations use [get_differential_network()].
#'
#' @inheritParams get_differential_network
#' @inheritParams get_network_stability
#' @param mat Numeric matrix or data frame with uniquely named features in
#'   rows and samples in columns. Select a common feature set in advance.
#' @param groups At least two group labels. Each contrast is the second
#'   group's statistic minus the first group's. If omitted, use the order of
#'   appearance in `group_info`. With more than two groups explicitly supply
#'   either `groups` or `comparisons`.
#' @param transfrom.method Transformation as in [build_graph_from_mat()].
#'   Applied separately within each group for each allocation.
#' @param r.threshold Single absolute correlation cutoff for building all networks.
#' @param p.threshold Adjusted P value cutoff for selecting edges in each fit.
#' @param proc Adjustment for edge P values **within each fitted network**.
#' @param topology.proc Multiple-testing method for the permutation P values
#'   across topology metrics. The family includes all 24 target statistics,
#'   even if some are unavailable.
#' @param topology.p.threshold Adjusted topology P value cutoff for `significant`.
#' @param seed Integer seed. Each fit uses the same local seed for stochastic
#'   preprocessing and inner simulations, independently of label permutations.
#'
#' @details
#' Use independent samples whose group labels are exchangeable under the
#' null, or supply `block` for exchangeability only within blocks. Use
#' `paired = TRUE` with a subject ID column in complete repeated designs.
#' The test preserves group counts in each block. It requires a connected
#' design with overlap for every requested pair. Trends, technical replicates
#' and nested sampling can violate within-block exchangeability.
#' Each group needs at least three samples (five for Hmisc). Different
#' cutoffs or preprocessing choices can change the result.
#'
#' Each two-sided test compares the absolute observed difference with the
#' absolute differences after relabelling. If the permutation budget covers
#' all assignments, the exact tail includes the observed assignment. For
#' equal group sizes each complementary allocation contributes the same
#' absolute difference and is counted twice. Otherwise independent random
#' assignments are drawn with replacement and the P value is
#' `(exceedances + 1) / (valid_permutations + 1)`.
#'
#' A metric is compared only where both groups give finite values. Undefined
#' observed differences and metrics with no usable permutations have missing
#' P values. Inspect the valid counts, particularly for sparse networks.
#' Node and edge counts are zero for empty graphs. As in [get_network_topology()],
#' the two robustness metrics and their mean `Stability` depend on inner
#' node-removal simulations. Their budget is `topology.bootstrap`.
#' Random graph comparisons are omitted. Large networks can be expensive.
#'
#' With three or more groups, use the overall range across all finite
#' group estimates. If any selected group's estimate is undefined, the
#' corresponding statistic is unavailable for that assignment. The
#' `topology.proc` adjustment is applied separately to the overall tests
#' and to all requested pairwise tests combined. Each pairwise test
#' permutes the two groups in that contrast only.
#'
#' @returns For two groups, a list with a `topology` data frame in the original metric order.
#'   `Topology` names the metric. `group1` and `group2` hold its two observed
#'   values. `difference`, `p_value`, `p_adjusted`, `significant` and
#'   `valid_permutations` give the comparison. The remaining elements are
#'   `groups`, `sample_counts`, the matched `group_info` and analysis `settings`.
#'
#'   With three or more groups the list contains `overall` (one test per
#'   metric with the range in `statistic`), `estimates` (`value` by `Group`
#'   and `Topology`), `comparisons` (ordered group pairs), `pairwise`
#'   (corresponding two-group results for [ggnetview_differential()]),
#'   `groups`, `sample_counts`, `group_info` and `settings`. See
#'   [get_differential_network()] for the comparison options.
#' @seealso [ggnetview_differential()], [get_network_stability()]
#' @md
#' @export
#' @examples
#' data(otu_rare_relative)
#' data(otu_sample)
#' # Small budgets demonstrate the interface.
#' d <- get_differential_topology(
#'   otu_rare_relative[1:10, ], otu_sample, groups = c("WT", "KO"),
#'   r.threshold = 0.6, p.threshold = 0.05, proc = "none",
#'   cor.method = "spearman", permutations = 5, topology.bootstrap = 2
#' )
#' head(d$topology)
#' ggnetview_differential(d, topology = c("Node", "Edge"))
#'
#' multi <- get_differential_topology(
#'   otu_rare_relative[1:8, ], otu_sample, groups = c("WT", "KO", "OE"),
#'   comparisons = list(c("WT", "KO"), c("WT", "OE")),
#'   cor.method = "spearman", permutations = 3, topology.bootstrap = 0
#' )
#' head(multi$overall)
#' multi$comparisons
get_differential_topology <- function(mat, group_info, groups = NULL,
                                      transfrom.method = "none",
                                      r.threshold = 0.7, p.threshold = 0.05,
                                      method = "WGCNA", cor.method = "pearson",
                                      proc = "holm", module.method = "Fast_greedy",
                                      permutations = 999, topology.bootstrap = 100,
                                      topology.proc = "BH", topology.p.threshold = 0.05,
                                      seed = 1115, comparisons = NULL,
                                      block = NULL, paired = FALSE) {
  .ggnv_check_topology_bootstrap(topology.bootstrap)
  topology.proc <- match.arg(topology.proc, stats::p.adjust.methods)
  if (!is.numeric(topology.p.threshold) || length(topology.p.threshold) != 1L ||
      !is.finite(topology.p.threshold) || topology.p.threshold < 0 || topology.p.threshold > 1) {
    stop("`topology.p.threshold` must be a number in [0, 1].", call. = FALSE)
  }
  .ggnv_check_permutations(permutations)
  grouped <- .ggnv_group_samples(mat, group_info, groups, comparisons, block, paired)
  design <- .ggnv_stability_input(grouped$mat, transfrom.method, r.threshold,
                                  p.threshold, method, cor.method, proc, module.method, seed)
  if (length(r.threshold) != 1L) {
    stop("Use one `r.threshold` for all groups.", call. = FALSE)
  }
  if (any(grouped$counts < design$min_samples)) {
    stop("Each group needs at least ", design$min_samples, " samples.", call. = FALSE)
  }
  .ggnv_local_seed(seed)
  estimate <- function(idx) {
    .ggnv_local_seed(seed)
    pairs <- .ggnv_stability_pairs(design$mat[, idx, drop = FALSE], design, keep_data = TRUE)
    fit <- .ggnv_stability_fit(design, pairs, r.threshold)
    .ggnv_fit_topology(design, pairs, fit, topology.bootstrap)
  }
  settings <- c(design$settings, list(permutation_type = NULL,
                                      permutations = as.integer(permutations),
                                      topology.bootstrap = topology.bootstrap,
                                      topology.proc = topology.proc,
                                      topology.p.threshold = topology.p.threshold))
  if (!is.null(block)) settings <- c(settings, list(block = block, paired = paired))
  if (length(grouped$groups) > 2L) {
    return(.ggnv_multi_differential(grouped, estimate, settings))
  }
  .ggnv_topology_contrast(grouped, estimate, settings)
}

.ggnv_topology_tolerance <- function(values, observed, method) {
  # Allow for rounding in path averages and eigenvector calculations.
  # Cohesion scales with abundance, so a fixed absolute tolerance would
  # turn all differences into ties when abundances are in very small units.
  tolerance <- 1e-12 * pmax(1, observed)
  if (!method %in% c("center", "scale")) {
    cohesion <- names(observed) %in% c("Cohension_Positive", "Cohension_Negative")
    scale <- Reduce(pmax, lapply(values, abs))
    tolerance[cohesion] <- 1e-12 * pmax(scale[cohesion], observed[cohesion])
  }
  tolerance
}

.ggnv_topology_contrast <- function(grouped, estimate, settings) {
  first <- estimate(grouped$first)
  second <- estimate(grouped$second)
  difference <- second - first
  observed <- abs(difference)
  tolerance <- .ggnv_topology_tolerance(list(first, second), observed, settings$transfrom.method)
  test <- .ggnv_permutation_test(grouped, estimate, observed, settings$permutations,
                                 settings$topology.proc, tolerance = tolerance, topology = TRUE)
  tab <- data.frame(Topology = names(first), group1 = unname(first), group2 = unname(second),
                    difference = unname(difference), p_value = test$p, p_adjusted = test$adjusted,
                    significant = test$adjusted < settings$topology.p.threshold,
                    valid_permutations = test$valid,
                    row.names = NULL)
  settings$permutation_type <- test$type
  settings$permutations <- test$draws
  structure(list(topology = tab, groups = grouped$groups, sample_counts = grouped$counts,
                 group_info = grouped$group_info,
                 settings = settings), class = c("ggnetview_differential_topology", "list"))
}
