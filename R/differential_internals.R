# Shared alignment and contrast order for edge and topology comparisons.
.ggnv_group_samples <- function(mat, group_info, groups, comparisons = NULL,
                                block = NULL, paired = FALSE) {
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
  if (is.null(groups)) {
    groups <- unique(labels)
    if (length(groups) > 2L && is.null(comparisons)) {
      stop("Specify `groups` or use `comparisons = \"all\"` to compare all groups.",
           call. = FALSE)
    }
  }
  groups <- as.character(groups)
  if (length(groups) < 2L || anyNA(groups) || any(!nzchar(groups)) ||
      anyDuplicated(groups) || !all(groups %in% labels)) {
    stop("Specify at least two distinct `groups` from group_info$Group.", call. = FALSE)
  }
  contrasts <- .ggnv_group_contrasts(groups, comparisons)
  # A stable ID order makes the draws independent of metadata and column order.
  selected <- sort(samples[labels %in% groups], method = "radix")
  if (!all(selected %in% colnames(mat))) {
    stop("Selected Sample IDs are missing from `mat`.", call. = FALSE)
  }
  idx <- match(selected, samples)
  labels <- labels[idx]
  counts <- setNames(tabulate(match(labels, groups), length(groups)), groups)
  if (any(counts < 3L)) stop("Each group needs at least three samples.", call. = FALSE)
  mat <- mat[, selected, drop = FALSE]
  if (any(!is.finite(mat))) stop("Selected data must be finite.", call. = FALSE)
  meta <- data.frame(Sample = selected, Group = labels)
  if (!is.logical(paired) || length(paired) != 1L || is.na(paired)) {
    stop("`paired` must be TRUE or FALSE.", call. = FALSE)
  }
  if (paired && is.null(block)) {
    stop("For `paired = TRUE`, specify the subject ID column with `block`.", call. = FALSE)
  }
  if (!is.null(block)) {
    if (!is.character(block) || length(block) != 1L || is.na(block) || !nzchar(block) ||
        block %in% c("Sample", "Group") || !block %in% names(group_info) ||
        !is.atomic(group_info[[block]]) || !is.null(dim(group_info[[block]]))) {
      stop("`block` must name a block ID column in `group_info`.", call. = FALSE)
    }
    id <- as.character(group_info[[block]][idx])
    if (anyNA(id) || any(!nzchar(trimws(id)))) {
      stop("Selected block IDs must be nonempty and nonmissing.", call. = FALSE)
    }
    meta[[block]] <- id
    .ggnv_validate_blocks(labels, id, groups, contrasts, paired)
  }
  # Preserve contrast order for effect signs. Use the group containing the
  # first sorted ID as the anchor for both permutations and bootstraps so
  # reversing the contrast leaves the random draws unchanged.
  first <- which(labels == groups[1L])
  second <- which(labels == groups[2L])
  list(mat = mat, groups = groups, counts = counts, group_info = meta,
       contrasts = contrasts, block = block, paired = paired,
       first = first, second = second,
       anchor = if (first[1L] == 1L) first else second)
}

# Advance a k-subset of 1:n in lexicographic order, using O(k) space.
.ggnv_next_assignment <- function(idx, last) {
  j <- max(which(idx < last))
  idx[j:length(idx)] <- idx[j] + seq_len(length(idx) - j + 1L)
  idx
}

.ggnv_check_permutations <- function(permutations) {
  if (!is.numeric(permutations) || length(permutations) != 1L || !is.finite(permutations) ||
      permutations < 1 || permutations != floor(permutations) || permutations > .Machine$integer.max) {
    stop("`permutations` must be a positive integer.", call. = FALSE)
  }
}

# Stream assignments in O(k) space. The caller supplies the statistic for a
# group of columns: edge correlations on pooled data or a complete network
# refit including its own preprocessing and locally seeded simulations.
.ggnv_permutation_test <- function(grouped, estimate, observed, permutations, proc,
                                   tolerance = 1e-12, topology = FALSE) {
  if (length(grouped$groups) > 2L || !is.null(grouped$block)) {
    return(.ggnv_label_test(grouped, estimate, observed, permutations, proc,
                            tolerance, topology))
  }
  n <- ncol(grouped$mat)
  k <- length(grouped$anchor)
  total <- choose(n, k)
  exact <- total <= permutations
  draws <- if (exact) as.integer(total) else permutations
  # For equal-sized exact topology tests, the first half of the subsets
  # contain column 1. Count each twice and skip its complementary refit.
  mult <- if (topology && exact && k == n - k) 2L else 1L
  valid <- exceed <- if (topology) integer(length(observed)) else numeric(length(observed))
  tested <- is.finite(observed)
  cutoff <- observed - tolerance
  if (any(tested)) {
    idx <- seq_len(k)
    last <- idx + (n - k)
    for (i in seq_len(draws %/% mult)) {
      if (!exact) {
        idx <- sort(sample.int(n, k))
      } else if (i > 1L) {
        idx <- .ggnv_next_assignment(idx, last)
      }
      delta <- if (topology && identical(idx, grouped$anchor)) {
        observed
      } else {
        abs(estimate(idx) - estimate(-idx))
      }
      ok <- tested & is.finite(delta)
      valid <- valid + mult * ok
      exceed <- exceed + mult * (ok & delta >= cutoff)
    }
  }
  .ggnv_permutation_result(valid, exceed, tested, exact, draws, proc, topology)
}

.ggnv_permutation_result <- function(valid, exceed, tested, exact, draws, proc, topology) {
  # With no usable draws, topology has no test. An estimable edge keeps
  # the Monte Carlo plus-one correction, yielding P = 1 in that case.
  offset <- as.integer(!exact)
  ok <- if (topology) valid > 0 else tested
  p <- rep(NA_real_, length(tested))
  p[ok] <- (exceed[ok] + offset) / (valid[ok] + offset)
  list(valid = valid, p = p, adjusted = stats::p.adjust(p, method = proc, n = length(p)),
       draws = draws, type = if (exact) "exact" else "monte_carlo")
}
