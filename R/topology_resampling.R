# Reuse exactly the edges, signs and transformed observations of a fit.
# Building an unrelated network inside an outer draw would, for instance,
# rarefy counts twice or change the multiple-testing family.
.ggnv_check_topology_bootstrap <- function(x) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x != floor(x) ||
      x < 0 || x > .Machine$integer.max) {
    stop("`topology.bootstrap` must be a nonnegative integer.", call. = FALSE)
  }
}

.ggnv_fit_topology <- function(design, pairs, fit, bootstrap) {
  # Reset the inner simulation without consuming the caller's sampling stream.
  .ggnv_local_seed(design$settings$seed)
  # The public routine consumes random numbers for rarefaction before
  # simulating removals. Resume at that point without rarefying a second time.
  if (!is.null(pairs$removal_state)) {
    assign(".Random.seed", pairs$removal_state, envir = globalenv())
  }
  active <- which(fit$nodes$Degree > 0L)
  if (!length(active)) {
    return(.ggnv_topology_metrics(igraph::make_empty_graph(0, directed = FALSE),
                                  NULL, NULL, NULL, bootstrap, target_only = TRUE))
  }

  # Removal simulations use signed associations in *matrix* order.
  ids <- fit$nodes$name[active]
  x <- pairs$data[ids, , drop = FALSE]
  raw <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
  sel <- fit$selected
  ij <- cbind(match(design$i[sel], active), match(design$j[sel], active))
  raw[ij] <- raw[ij[, 2:1, drop = FALSE]] <- pairs$r[sel]

  # The regular builder orders vertices by displayed module, then by
  # descending degree. The order can break ties when computing modularity.
  labels <- as.character(fit$nodes$Modularity[active])
  ranked <- utils::head(names(sort(table(labels), decreasing = TRUE)), 15L)
  level <- match(labels, ranked, nomatch = length(ranked) + 1L)
  ord <- order(level, -fit$nodes$Degree[active])
  g <- igraph::graph_from_adjacency_matrix(abs(raw), mode = "undirected", weighted = TRUE)
  g <- igraph::permute(g, order(ord))
  .ggnv_topology_metrics(g, raw, x, colMeans(t(x)), bootstrap, target_only = TRUE)
}

.ggnv_topology_summary <- function(target, draws, conf.level) {
  probs <- c((1 - conf.level) / 2, (1 + conf.level) / 2)
  stats <- vapply(seq_along(target), function(i) {
    x <- draws[is.finite(draws[, i]), i]
    n <- length(x)
    bounds <- if (n >= 2L) stats::quantile(x, probs, names = FALSE) else c(NA_real_, NA_real_)
    c(if (n) mean(x) else NA_real_, stats::sd(x), bounds, n)
  }, numeric(5L))
  data.frame(Topology = names(target), Target_network = unname(target),
             mean = stats[1L, ], sd = stats[2L, ], lower = stats[3L, ],
             upper = stats[4L, ], n_valid = as.integer(stats[5L, ]))
}
