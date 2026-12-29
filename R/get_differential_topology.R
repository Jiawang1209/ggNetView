#' Compare network topology between two independent groups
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
#' @param groups Two group labels. The difference is the second group's
#'   statistic minus the first group's. If omitted, use the order of appearance
#'   in `group_info` when there are exactly two groups.
#' @param transfrom.method Transformation as in [build_graph_from_mat()].
#'   Applied separately within each group for each allocation.
#' @param r.threshold Single absolute correlation cutoff for building both networks.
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
#' null. This test does not handle paired, repeated or blocked designs.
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
#' @returns A list with a `topology` data frame in the original metric order.
#'   `Topology` names the metric. `group1` and `group2` hold its two observed
#'   values. `difference`, `p_value`, `p_adjusted`, `significant` and
#'   `valid_permutations` give the comparison. The remaining elements are
#'   `groups`, `sample_counts`, the matched `group_info` and analysis `settings`.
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
get_differential_topology <- function(mat, group_info, groups = NULL,
                                      transfrom.method = "none",
                                      r.threshold = 0.7, p.threshold = 0.05,
                                      method = "WGCNA", cor.method = "pearson",
                                      proc = "holm", module.method = "Fast_greedy",
                                      permutations = 999, topology.bootstrap = 100,
                                      topology.proc = "BH", topology.p.threshold = 0.05,
                                      seed = 1115) {
  .ggnv_check_topology_bootstrap(topology.bootstrap)
  topology.proc <- match.arg(topology.proc, stats::p.adjust.methods)
  if (!is.numeric(topology.p.threshold) || length(topology.p.threshold) != 1L ||
      !is.finite(topology.p.threshold) || topology.p.threshold < 0 || topology.p.threshold > 1) {
    stop("`topology.p.threshold` must be a number in [0, 1].", call. = FALSE)
  }
  if (!is.numeric(permutations) || length(permutations) != 1L || !is.finite(permutations) ||
      permutations < 1 || permutations != floor(permutations) || permutations > .Machine$integer.max) {
    stop("`permutations` must be a positive integer.", call. = FALSE)
  }
  grouped <- .ggnv_group_samples(mat, group_info, groups)
  design <- .ggnv_stability_input(grouped$mat, transfrom.method, r.threshold,
                                  p.threshold, method, cor.method, proc, module.method, seed)
  if (length(r.threshold) != 1L) {
    stop("Use one `r.threshold` for both groups.", call. = FALSE)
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
  labels <- grouped$labels
  groups <- grouped$groups
  first <- estimate(which(labels == groups[1L]))
  second <- estimate(which(labels == groups[2L]))
  difference <- second - first
  observed <- abs(difference)
  # Allow for rounding in path averages and eigenvector calculations.
  # Cohesion scales with abundance, so a fixed absolute tolerance would
  # turn all differences into ties when abundances are in very small units.
  tolerance <- 1e-12 * pmax(1, observed)
  if (!design$settings$transfrom.method %in% c("center", "scale")) {
    cohesion <- names(first) %in% c("Cohension_Positive", "Cohension_Negative")
    tolerance[cohesion] <- 1e-12 * pmax(abs(first[cohesion]), abs(second[cohesion]),
                                        observed[cohesion])
  }

  # Keep the sampling stream unchanged when the contrast is reversed.
  original <- which(labels == labels[1L])
  n <- length(labels)
  k <- length(original)
  total <- choose(n, k)
  exact <- total <= permutations
  draws <- if (exact) as.integer(total) else as.integer(permutations)
  # For equal-sized exact tests the first half of lexicographically ordered
  # subsets contains sample 1. The other half is their complement.
  mult <- if (exact && k == n - k) 2L else 1L
  valid <- exceed <- integer(length(difference))
  idx <- seq_len(k)
  last <- idx + (n - k)
  for (b in seq_len(draws %/% mult)) {
    if (!exact) {
      idx <- sort(sample.int(n, k))
    } else if (b > 1L) {
      idx <- .ggnv_next_assignment(idx, last)
    }
    delta <- if (identical(idx, original)) observed else abs(estimate(idx) - estimate(-idx))
    ok <- is.finite(observed) & is.finite(delta)
    valid <- valid + mult * ok
    exceed <- exceed + mult * (ok & delta >= observed - tolerance)
  }
  offset <- as.integer(!exact)
  p <- rep(NA_real_, length(valid))
  ok <- valid > 0
  p[ok] <- (exceed[ok] + offset) / (valid[ok] + offset)
  adjusted <- stats::p.adjust(p, method = topology.proc, n = length(p))
  tab <- data.frame(Topology = names(first), group1 = unname(first), group2 = unname(second),
                    difference = unname(difference), p_value = p, p_adjusted = adjusted,
                    significant = adjusted < topology.p.threshold, valid_permutations = valid,
                    row.names = NULL)
  settings <- c(design$settings, list(permutation_type = if (exact) "exact" else "monte_carlo",
                                      permutations = draws, topology.bootstrap = topology.bootstrap,
                                      topology.proc = topology.proc,
                                      topology.p.threshold = topology.p.threshold))
  structure(list(topology = tab, groups = groups, sample_counts = grouped$counts,
                 group_info = data.frame(Sample = colnames(design$mat), Group = labels),
                 settings = settings), class = c("ggnetview_differential_topology", "list"))
}
