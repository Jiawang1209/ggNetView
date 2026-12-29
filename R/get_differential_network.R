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
  if (!whole(permutations) || permutations == 0) {
    stop("`permutations` must be a positive integer.", call. = FALSE)
  }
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
  labels <- grouped$labels
  selected <- colnames(mat)
  groups <- grouped$groups
  counts <- grouped$counts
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
  a <- which(labels == groups[1L])
  b <- which(labels == groups[2L])
  r1 <- correlations(a)
  r2 <- correlations(b)
  delta <- r2 - r1
  tested <- is.finite(delta)
  # Use the same resamples if a user reverses the contrast.
  if (a[1L] > b[1L]) {
    a <- which(labels == groups[2L])
    b <- which(labels == groups[1L])
  }
  n <- ncol(mat)
  possible <- choose(n, length(a))
  exact <- possible <= permutations
  draws <- if (exact) as.integer(possible) else permutations
  # Enumerate one assignment at a time so an exact test never needs a matrix
  # containing all combinations. The final assignment is (n - k + 1):n.
  idx <- seq_along(a)
  last <- idx + length(b)
  valid <- exceed <- numeric(length(delta))
  if (any(tested)) {
    for (i in seq_len(draws)) {
      if (!exact) {
        idx <- sort(sample.int(n, length(a)))
      } else if (i > 1L) {
        idx <- .ggnv_next_assignment(idx, last)
      }
      null <- abs(correlations(idx) - correlations(-idx))
      ok <- tested & is.finite(null)
      valid <- valid + ok
      exceed <- exceed + (ok & null >= abs(delta) - 1e-12)
    }
  }
  p <- rep(NA_real_, length(delta))
  offset <- as.numeric(!exact)
  p[tested] <- (exceed[tested] + offset) / (valid[tested] + offset)
  adjusted <- stats::p.adjust(p, method = proc, n = length(delta))
  edges <- data.frame(
    from = ids[ij[, 1L]], to = ids[ij[, 2L]], r1 = r1, r2 = r2, delta = delta,
    valid_permutations = valid, p_value = p, p_adjusted = adjusted,
    significant = adjusted < p.threshold, valid_bootstrap = 0L,
    ci_low = NA_real_, ci_high = NA_real_
  )

  if (bootstrap > 0 && any(tested)) {
    direction <- if (labels[a[1L]] == groups[1L]) 1 else -1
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
    groups = groups, sample_counts = counts,
    group_info = data.frame(Sample = selected, Group = labels),
    settings = list(transfrom.method = transfrom.method, cor.method = cor.method,
                    proc = proc, p.threshold = p.threshold, permutations = draws,
                    permutation_type = if (exact) "exact" else "monte_carlo",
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


# Shared alignment and contrast order for edge and topology comparisons.
.ggnv_group_samples <- function(mat, group_info, groups) {
  if (is.data.frame(mat)) mat <- as.matrix(mat)
  if (!is.matrix(mat) || !is.numeric(mat) || nrow(mat) < 2L ||
      is.null(rownames(mat)) || is.null(colnames(mat))) {
    stop("`mat` must be numeric with at least two named features and named samples.",
         call. = FALSE)
  }
  ids <- rownames(mat)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Feature IDs in `mat` must be unique, nonempty and nonmissing.", call. = FALSE)
  }
  .ggnv_check_sample_ids(colnames(mat), "Matrix")
  if (!is.data.frame(group_info) || !all(c("Sample", "Group") %in% names(group_info))) {
    stop("`group_info` must be a data frame with Sample and Group columns.", call. = FALSE)
  }
  samples <- as.character(group_info$Sample)
  labels <- as.character(group_info$Group)
  .ggnv_check_sample_ids(samples, "group_info")
  if (anyNA(labels) || any(!nzchar(labels))) {
    stop("Group labels must be nonempty and nonmissing.", call. = FALSE)
  }
  if (is.null(groups)) groups <- unique(labels)
  groups <- as.character(groups)
  if (length(groups) != 2L || anyNA(groups) || any(!nzchar(groups)) ||
      anyDuplicated(groups) || !all(groups %in% labels)) {
    stop("Specify exactly two distinct `groups` from group_info$Group.", call. = FALSE)
  }
  # A stable ID order makes the draws independent of metadata and column order.
  selected <- sort(samples[labels %in% groups], method = "radix")
  if (!all(selected %in% colnames(mat))) {
    stop("Selected Sample IDs are missing from `mat`.", call. = FALSE)
  }
  labels <- labels[match(selected, samples)]
  counts <- setNames(tabulate(match(labels, groups), 2L), groups)
  if (any(counts < 3L)) stop("Each group needs at least three samples.", call. = FALSE)
  mat <- mat[, selected, drop = FALSE]
  if (any(!is.finite(mat))) stop("Selected data must be finite.", call. = FALSE)
  list(mat = mat, labels = labels, groups = groups, counts = counts)
}

# Advance a k-subset of 1:n in lexicographic order, using O(k) space.
.ggnv_next_assignment <- function(idx, last) {
  j <- max(which(idx < last))
  idx[j:length(idx)] <- idx[j] + seq_len(length(idx) - j + 1L)
  idx
}
