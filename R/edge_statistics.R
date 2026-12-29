# Keep the original p-value family even when only a few edges pass the
# filters. Save construction settings once on the graph, not on each edge.
.ggnv_check_keep_stats <- function(keep_stats) {
  if (!is.logical(keep_stats) || length(keep_stats) != 1L || is.na(keep_stats)) {
    stop("`keep_stats` must be TRUE or FALSE.", call. = FALSE)
  }
}

.ggnv_edge_settings <- function(g, method, cor.method, proc, transfrom.method,
                                r.threshold, p.threshold, edge_scope, seed,
                                module.method, SpiecEasi.method, sparcc_R,
                                sample_size, candidate_pairs, tested_pairs, ids) {
  spiec <- method == "SpiecEasi"
  settings <- list(
    method = method,
    cor.method = if (method %in% c("cor", "Hmisc", "WGCNA")) cor.method,
    transfrom.method = transfrom.method,
    proc = if (!spiec) proc,
    r.threshold = if (!spiec) r.threshold,
    p.threshold = if (!spiec) p.threshold,
    edge_scope = edge_scope, sample_size = sample_size,
    candidate_pairs = candidate_pairs, tested_pairs = tested_pairs,
    isolates = setdiff(ids, igraph::V(g)$name),
    module.method = module.method, seed = seed,
    SpiecEasi.method = if (spiec) SpiecEasi.method,
    sparcc_R = if (method == "SPARCC") sparcc_R
  )
  igraph::set_graph_attr(g, "ggnv_edge_settings", settings)
}

# Attach by matrix index *before* removing isolates or sorting modules.
# Use the same upper triangle as .ggnv_adjust_p_matrix(), regardless of
# which endpoint igraph puts first in an undirected edge.
.ggnv_single_stats <- function(g, raw, adjusted, sample_size) {
  ij <- igraph::as_edgelist(g, names = FALSE)
  idx <- cbind(pmin(ij[, 1L], ij[, 2L]), pmax(ij[, 1L], ij[, 2L]))
  missing <- rep(NA_real_, nrow(idx))
  igraph::E(g)$p_value <- if (is.null(raw)) missing else raw[idx]
  igraph::E(g)$p_adjusted <- if (is.null(adjusted)) missing else adjusted[idx]
  igraph::E(g)$n_obs <- rep.int(sample_size, nrow(idx))
  g
}
