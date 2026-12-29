#' Compare correlations between two independent groups
#'
#' Calculate both group correlations for every unordered pair of features.
#' Test the absolute difference by permuting whole sample labels, keeping
#' group sizes fixed. Choose the features before inspecting the group
#' differences. The input must be sample measurements, not filtered graphs.
#'
#' @param mat Numeric matrix or data frame with unique feature IDs in rows
#'   and sample IDs in columns. Selected observations must be finite.
#' @param group_info Data frame with unique `Sample` IDs and a `Group` column
#'   as in [ggNetView_multi()]. Only samples listed in the two selected
#'   groups are used. They are matched to `mat` by ID.
#' @param groups Two group labels in contrast order. The reported `delta`
#'   is the second correlation minus the first. By default use the order
#'   of appearance in `group_info` when exactly two groups are present.
#' @param transfrom.method Transformation as in [build_graph_from_mat()].
#'   Applied once to the selected samples before resampling.
#' @param cor.method Correlation method passed to [stats::cor()]. Ranks for
#'   Spearman correlations are recomputed within each group at every draw.
#' @param proc Adjustment method for [stats::p.adjust()]. The family size
#'   includes all unordered pairs, even those with undefined statistics.
#' @param p.threshold Retain edges with `p_adjusted < p.threshold` in `graph`.
#' @param permutations Positive number of random assignments. If this
#'   covers all possible assignments, enumerate each once, including the
#'   observed assignment. Otherwise sample independently with replacement
#'   and add one to both numerator and denominator of each permutation P value.
#' @param bootstrap Number of within-group bootstrap replicates for optional
#'   pointwise percentile intervals on `delta`. Zero disables intervals.
#'   Storage grows with the number of pairs times `bootstrap`. Requests
#'   above 1 GiB for this matrix are rejected before any permutations run.
#'   For large tables select a smaller set of features in advance, or set
#'   `bootstrap = 0` to obtain the permutation tests alone.
#' @param conf.level Confidence level for the bootstrap intervals.
#' @param seed Integer seed for reproducible draws.
#'
#' @details
#' Use at least three independent samples per group. The permutation null
#' requires exchangeability of the sample labels for each pair. Equal
#' correlations alone do not ensure exchangeability if distributions
#' differ. Paired, blocked and repeated measurements require a different
#' design. No group-specific correlation or significance filters are applied.
#'
#' A constant feature in either group makes a correlation undefined.
#' Such observed pairs have `NA` for the difference and P values. For each
#' estimable pair the permutation test conditions on assignments where
#' both correlations are defined. Bootstrap intervals similarly use finite
#' draws only, with at least two required. Inspect the valid draw counts,
#' especially for sparse features and small samples. These intervals can be
#' unreliable with few observations and do not account for multiple testing.
#'
#' @returns A list with `edge_info` (all pairs, correlations `r1` and `r2`,
#'   `delta`, `p_value`, `p_adjusted`, `significant`, valid resampling counts
#'   and interval endpoints `ci_low`, `ci_high`), `graph` (a `tbl_graph` with
#'   all input features and only significant edges, `weight = abs(delta)`
#'   and `change` recording the direction of the difference), `groups`,
#'   `sample_counts`, matched `group_info` and analysis `settings`. An
#'   empty edge set is a valid result.
#' @references Phipson B, Smyth GK (2010). Permutation P-values should
#'   never be zero. \doi{10.2202/1544-6115.1585}.
#' @seealso [get_differential_topology()], [ggnetview_differential()], [ggNetView()].
#' @md
#' @export
#' @examples
#' data(otu_rare_relative)
#' data(otu_sample)
#' d <- get_differential_network(
#'   mat = otu_rare_relative[1:8, ], group_info = otu_sample,
#'   groups = c("WT", "KO"), cor.method = "spearman", permutations = 99
#' )
#' head(d$edge_info)
#' ggnetview_differential(d)
get_differential_network <- function(
    mat, group_info, groups = NULL,
    transfrom.method = c("none", "scale", "center", "log2", "log10", "ln",
                         "rrarefy", "rrarefy_relative"),
    cor.method = c("pearson", "kendall", "spearman"),
    proc = "BH", p.threshold = 0.05, permutations = 999,
    bootstrap = 0, conf.level = 0.95, seed = 1115) {
  transfrom.method <- match.arg(transfrom.method)
  cor.method <- match.arg(cor.method)
  proc <- match.arg(proc, stats::p.adjust.methods)
  whole <- function(n) {
    is.numeric(n) && length(n) == 1L && is.finite(n) && n == floor(n) &&
      n >= 0 && n <= .Machine$integer.max
  }
  .ggnv_check_permutations(permutations)
  if (!whole(bootstrap) || bootstrap == 1) {
    stop("`bootstrap` must be zero or an integer of at least two.", call. = FALSE)
  }
  if (!whole(seed)) stop("`seed` must be a nonnegative integer.", call. = FALSE)
  if (!is.numeric(p.threshold) || length(p.threshold) != 1L ||
      !is.finite(p.threshold) || p.threshold < 0 || p.threshold > 1) {
    stop("`p.threshold` must be between zero and one.", call. = FALSE)
  }
  if (!is.numeric(conf.level) || length(conf.level) != 1L ||
      !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1) {
    stop("`conf.level` must be strictly between zero and one.", call. = FALSE)
  }
  grouped <- .ggnv_group_samples(mat, group_info, groups)
  mat <- grouped$mat
  ids <- rownames(mat)
  if (8 * choose(nrow(mat), 2) * bootstrap > 2^30) {
    stop("Bootstrap storage exceeds 1 GiB. Reduce `bootstrap` or prespecify fewer features.",
         call. = FALSE)
  }
  if (transfrom.method %in% c("rrarefy", "rrarefy_relative") &&
      (any(mat < 0) || any(mat != floor(mat)) || any(colSums(mat) == 0))) {
    stop("Rarefaction requires integer counts and positive sample totals.", call. = FALSE)
  }
  .ggnv_local_seed(seed)
  mat <- apply_transform_method(mat, transfrom.method)
  if (transfrom.method == "scale") {
    # scale() returns NaN on pooled constant rows. Keep those rows untestable.
    mat[is.nan(mat)] <- 0
  }
  if (any(!is.finite(mat))) stop("Transformation produced non-finite data.", call. = FALSE)

  ij <- which(upper.tri(matrix(FALSE, nrow(mat), nrow(mat))), arr.ind = TRUE)
  correlations <- function(idx) {
    # Zero variances are expected for sparse samples. Keep every pair so
    # invalid assignments never shift indices or masquerade as zero effects.
    suppressWarnings(stats::cor(t(mat[, idx, drop = FALSE]), method = cor.method))[ij]
  }
  r1 <- correlations(grouped$first)
  r2 <- correlations(grouped$second)
  delta <- r2 - r1
  test <- .ggnv_permutation_test(grouped, correlations, abs(delta), permutations, proc)
  edges <- data.frame(
    from = ids[ij[, 1L]], to = ids[ij[, 2L]], r1 = r1, r2 = r2, delta = delta,
    valid_permutations = test$valid, p_value = test$p, p_adjusted = test$adjusted,
    significant = test$adjusted < p.threshold, valid_bootstrap = 0L,
    ci_low = NA_real_, ci_high = NA_real_
  )

  tested <- is.finite(delta)
  if (bootstrap > 0 && any(tested)) {
    a <- grouped$anchor
    b <- seq_len(ncol(mat))[-a]
    direction <- if (identical(a, grouped$first)) 1 else -1
    boot <- matrix(NA_real_, nrow = sum(tested), ncol = bootstrap)
    for (i in seq_len(bootstrap)) {
      x <- correlations(sample(a, replace = TRUE))
      y <- correlations(sample(b, replace = TRUE))
      boot[, i] <- direction * (y - x)[tested]
    }
    edges$valid_bootstrap[tested] <- rowSums(is.finite(boot))
    probs <- c((1 - conf.level) / 2, (1 + conf.level) / 2)
    ci <- apply(boot, 1L, function(x) {
      x <- x[is.finite(x)]
      if (length(x) < 2L) c(NA_real_, NA_real_) else stats::quantile(x, probs, names = FALSE)
    })
    edges$ci_low[tested] <- ci[1L, ]
    edges$ci_high[tested] <- ci[2L, ]
  }

  list(
    edge_info = edges,
    graph = .ggnv_differential_graph(ids, edges[which(edges$significant), , drop = FALSE]),
    groups = grouped$groups, sample_counts = grouped$counts, group_info = grouped$group_info,
    settings = list(transfrom.method = transfrom.method, cor.method = cor.method,
                    proc = proc, p.threshold = p.threshold, permutations = test$draws,
                    permutation_type = test$type,
                    bootstrap = bootstrap, conf.level = conf.level, seed = seed)
  )
}

.ggnv_differential_graph <- function(ids, edges) {
  edges$weight <- abs(edges$delta)
  edges$change <- c("Decrease", "Unchanged", "Increase")[sign(edges$delta) + 2L]
  g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = data.frame(name = ids))
  g <- .ggnv_matrix_modules(g, "Fast_greedy", min(15L, length(ids)))
  igraph::set_graph_attr(g, "ggnv_differential", TRUE)
}
