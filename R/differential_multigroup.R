# For each comparison the second group is the minuend. Validate by integer
# index so punctuation in a group label cannot conflate two different pairs.
.ggnv_group_contrasts <- function(groups, comparisons) {
  if (is.null(comparisons) || identical(comparisons, "all")) {
    idx <- utils::combn(seq_along(groups), 2L)
  } else if (length(groups) < 3L) {
    stop("Use `groups` alone to specify a two-group contrast.", call. = FALSE)
  } else if (identical(comparisons, "overall")) {
    idx <- matrix(integer(), 2L, 0L)
  } else {
    if (!is.list(comparisons) || is.data.frame(comparisons) || !length(comparisons)) {
      stop("`comparisons` must be 'all', 'overall' or a list of group pairs.", call. = FALSE)
    }
    idx <- vapply(comparisons, function(pair) {
      if (!is.character(pair) || length(pair) != 2L || anyDuplicated(pair) ||
          !all(pair %in% groups)) {
        stop("Each entry in `comparisons` must name two distinct selected groups.",
             call. = FALSE)
      }
      match(pair, groups)
    }, integer(2))
    if (anyDuplicated(data.frame(i = pmin(idx[1L, ], idx[2L, ]),
                                 j = pmax(idx[1L, ], idx[2L, ])))) {
      stop("Duplicated or reversed pairs in `comparisons`.", call. = FALSE)
    }
  }
  data.frame(group1 = groups[idx[1L, ]], group2 = groups[idx[2L, ]], row.names = NULL)
}

.ggnv_validate_blocks <- function(labels, id, groups, contrasts, paired) {
  cells <- table(id, factor(labels, levels = groups))
  if (paired && any(cells != 1L)) {
    stop("`paired = TRUE` requires exactly one sample per selected group in each block.",
         call. = FALSE)
  }
  # For an incomplete design, all treatments must be connected by shared
  # blocks. A planned pair must itself allow within-block label swaps.
  together <- crossprod(cells > 0) > 0
  reachable <- together[1L, ]
  repeat {
    more <- colSums(together[reachable, , drop = FALSE]) > 0
    if (all(more == reachable)) break
    reachable <- more
  }
  if (!all(reachable)) {
    stop("Selected groups are confounded with blocks. No connected exchangeable design.",
         call. = FALSE)
  }
  if (any(!together[as.matrix(contrasts)])) {
    stop("Each requested pair must share a block for within-block permutations.",
         call. = FALSE)
  }
}

# Lexicographic next permutation of a multiset, without enumerating duplicate
# assignments of repeated labels. NULL denotes carry to the next block.
.ggnv_next_labels <- function(x) {
  rises <- which(diff(x) > 0L)
  if (!length(rises)) return(NULL)
  i <- rises[length(rises)]
  j <- max(which(x > x[i]))
  x[c(i, j)] <- x[c(j, i)]
  suffix <- seq.int(i + 1L, length(x))
  x[suffix] <- rev(x[suffix])
  x
}

.ggnv_group_range <- function(values) {
  Reduce(pmax, values) - Reduce(pmin, values)
}

# Omnibus and blocked two-group tests use the same conditional sample space.
# The product of block multinomial counts decides between exact enumeration
# and Monte Carlo draws. Only the current allocation is held in memory.
.ggnv_label_test <- function(grouped, estimate, observed, permutations, proc,
                             tolerance, topology) {
  meta <- grouped$group_info
  # Code labels by first encounter in sorted sample order, independently of
  # the requested direction of the contrasts.
  labels <- match(meta$Group, unique(meta$Group))
  id <- if (is.null(grouped$block)) rep(1L, length(labels)) else meta[[grouped$block]]
  blocks <- split(seq_along(labels), match(id, unique(id)))
  restore <- order(unlist(blocks, use.names = FALSE))
  start <- lapply(blocks, function(i) sort(labels[i]))
  total <- prod(vapply(start, function(x) {
    n <- tabulate(x)
    prod(choose(cumsum(n), n))
  }, numeric(1)))
  exact <- round(total) <= permutations
  draws <- if (exact) as.integer(round(total)) else permutations
  tested <- is.finite(observed)
  cutoff <- observed - tolerance
  valid <- exceed <- if (topology) integer(length(observed)) else numeric(length(observed))
  current <- start
  if (any(tested)) {
    for (i in seq_len(draws)) {
      if (!exact) {
        current <- lapply(start, function(x) x[sample.int(length(x))])
      } else if (i > 1L) {
        for (j in seq_along(current)) {
          next_labels <- .ggnv_next_labels(current[[j]])
          if (!is.null(next_labels)) {
            current[[j]] <- next_labels
            break
          }
          current[[j]] <- start[[j]]
        }
      }
      permuted <- unlist(current, use.names = FALSE)[restore]
      delta <- if (identical(permuted, labels)) observed else {
        .ggnv_group_range(lapply(split(seq_along(labels), permuted), estimate))
      }
      ok <- tested & is.finite(delta)
      valid <- valid + ok
      exceed <- exceed + (ok & delta >= cutoff)
    }
  }
  .ggnv_permutation_result(valid, exceed, tested, exact, draws, proc, topology)
}

# A single group estimator is used by the global test and by every requested
# contrast. For edge tests the pooled transformation is therefore identical
# across all contrasts, even when it includes random rarefaction.
.ggnv_multi_differential <- function(grouped, estimate, settings, keys = NULL) {
  topology <- is.null(keys)
  proc <- if (topology) settings$topology.proc else settings$proc
  threshold <- if (topology) settings$topology.p.threshold else settings$p.threshold
  meta <- grouped$group_info
  values <- lapply(grouped$groups, function(g) estimate(which(meta$Group == g)))
  observed <- .ggnv_group_range(values)
  if (topology) keys <- data.frame(Topology = names(observed))
  tolerance <- if (topology) {
    .ggnv_topology_tolerance(values, observed, settings$transfrom.method)
  } else 1e-12
  test <- .ggnv_permutation_test(grouped, estimate, observed, settings$permutations,
                                 proc, tolerance, topology)
  overall <- data.frame(keys, statistic = unname(observed), p_value = test$p,
                        p_adjusted = test$adjusted, significant = test$adjusted < threshold,
                        valid_permutations = test$valid, row.names = NULL)
  estimates <- data.frame(Group = rep(grouped$groups, each = nrow(keys)),
                          keys[rep(seq_len(nrow(keys)), length(values)), , drop = FALSE],
                          value = unlist(values, use.names = FALSE), row.names = NULL)
  pairs <- grouped$contrasts
  results <- lapply(seq_len(nrow(pairs)), function(i) {
    # Reset independently so choosing a subset or reordering comparisons
    # leaves each raw test, bootstrap and displayed effect unchanged.
    .ggnv_local_seed(settings$seed)
    pair <- c(pairs$group1[i], pairs$group2[i])
    pos <- which(meta$Group %in% pair)
    sub <- .ggnv_group_samples(grouped$mat, meta, pair, block = grouped$block,
                               paired = grouped$paired)
    local_estimate <- function(idx) estimate(pos[idx])
    if (topology) {
      .ggnv_topology_contrast(sub, local_estimate, settings)
    } else {
      .ggnv_edge_contrast(sub, local_estimate, settings, keys, defer_graph = TRUE)
    }
  })
  # One adjustment across the entire prespecified pairwise family, including
  # undefined statistics. Omnibus hypotheses form a separate family.
  field <- if (topology) "topology" else "edge_info"
  if (length(results)) {
    raw <- unlist(lapply(results, function(x) x[[field]]$p_value), use.names = FALSE)
    adjusted <- stats::p.adjust(raw, method = proc, n = length(raw))
    for (i in seq_along(results)) {
      tab <- results[[i]][[field]]
      idx <- (i - 1L) * nrow(tab) + seq_len(nrow(tab))
      tab$p_adjusted <- adjusted[idx]
      tab$significant <- tab$p_adjusted < threshold
      results[[i]][[field]] <- tab
      results[[i]]$settings$adjustment_scope <- "all_pairwise"
      if (!topology) {
        results[[i]]$graph <- .ggnv_differential_graph(
          rownames(grouped$mat), tab[which(tab$significant), , drop = FALSE])
      }
    }
    names(results) <- make.unique(paste(pairs$group2, "-", pairs$group1))
  }
  settings$permutations <- test$draws
  settings$permutation_type <- test$type
  settings$statistic <- "range"
  settings$adjustment_scope <- "overall"
  list(overall = overall, estimates = estimates, comparisons = pairs, pairwise = results,
       groups = grouped$groups, sample_counts = grouped$counts, group_info = meta,
       settings = settings)
}
