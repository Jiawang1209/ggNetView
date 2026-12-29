# Both public APIs use the same per-network fit. Keep list names and seed
# offsets independent of how the random reference graphs are scheduled.
.ggnv_run_topology <- function(graph_obj, graph_obj_list, mat, graph_mat_list,
                               seed, bootstrap, settings, execution = NULL) {
  if (is.null(graph_obj_list) && is.null(graph_mat_list)) {
    return(.ggnv_topology_fit(graph_obj, mat, seed, bootstrap, settings, execution))
  }
  if (!is.null(graph_obj)) {
    stop("Please provide either `graph_obj` or `graph_obj_list`, not both.", call. = FALSE)
  }
  if (is.null(graph_obj_list)) {
    stop("`graph_obj_list` must be provided when using list input mode.", call. = FALSE)
  }
  if (!is.list(graph_obj_list)) {
    stop("`graph_obj_list` must be a list.", call. = FALSE)
  }
  if (!length(graph_obj_list)) {
    stop("`graph_obj_list` must contain at least one graph object.", call. = FALSE)
  }
  if (!is.null(graph_mat_list)) {
    if (!is.list(graph_mat_list)) {
      stop("`graph_mat_list` must be a list.", call. = FALSE)
    }
    if (length(graph_mat_list) != length(graph_obj_list)) {
      stop("`graph_obj_list` and `graph_mat_list` must have the same length.", call. = FALSE)
    }
  }
  ids <- names(graph_obj_list)
  if (is.null(ids)) ids <- names(graph_mat_list)
  if (is.null(ids)) ids <- paste0("network_", seq_along(graph_obj_list))

  out <- lapply(seq_along(graph_obj_list), function(i) {
    x <- if (!is.null(graph_mat_list)) graph_mat_list[[i]]
    .ggnv_topology_fit(graph_obj_list[[i]], x, seed + i - 1L, bootstrap, settings, execution)
  })
  names(out) <- ids
  out
}

.ggnv_topology_fit <- function(graph_obj, mat, seed, bootstrap, settings, execution) {
  if (is.null(graph_obj)) {
    stop("`graph_obj` must be provided unless `graph_obj_list` is used.", call. = FALSE)
  }
  # The serial API requires a numeric seed. The parallel API historically
  # also accepts NULL to continue the caller's random stream.
  if (is.null(execution) && (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed))) {
    stop("`seed` must be a single finite numeric.", call. = FALSE)
  }
  .ggnv_local_seed(seed)
  ig <- tidygraph::as.igraph(graph_obj)
  settings$sparcc_R <- as.integer(settings$sparcc_R)[1L]
  if (is.na(settings$sparcc_R) || settings$sparcc_R < 1L) {
    stop("`sparcc_R` must be a positive integer.", call. = FALSE)
  }

  raw <- abundance <- NULL
  if (!is.null(mat)) {
    mat <- apply_transform_method(mat, settings$transfrom.method)
    raw <- .ggnv_topology_adjacency(mat, settings, seed)
    keep <- colSums(abs(raw)) > 0
    raw <- raw[keep, keep, drop = FALSE]
    abundance <- colMeans(t(mat))[keep]
  }
  .ggnv_topology_metrics(ig, raw, mat, abundance, bootstrap, execution = execution)
}

# Topology uses signed associations in feature order for the removal
# simulations and keeps the supplied graph for all structural measurements.
.ggnv_topology_adjacency <- function(mat, settings, seed) {
  x <- t(mat)
  if (settings$method == "SpiecEasi") {
    # StARS selects nonzero estimates directly without correlation cutoffs.
    output <- if (settings$SpiecEasi.method == "mb") "beta" else "partial_correlation"
    raw <- spieceasi_matrix_rcpp(as.matrix(x), method = settings$SpiecEasi.method,
                                  output = output, lambda.min.ratio = 1e-2, nlambda = 20,
                                  pulsar.params = list(rep.num = 50))
    rownames(raw) <- colnames(raw) <- rownames(mat)
    raw[is.na(raw)] <- 0
    diag(raw) <- 0
    return(raw)
  }

  if (settings$method == "SPARCC") {
    r <- sparcc_matrix_rcpp(as.matrix(x))
    p <- sparcc_pvalue_rcpp(as.matrix(x), R = settings$sparcc_R, seed = seed)
    rownames(r) <- colnames(r) <- rownames(mat)
  } else if (settings$method == "WGCNA") {
    fit <- WGCNA::corAndPvalue(x, method = settings$cor.method)
    r <- fit$cor
    p <- fit$p
  } else {
    fit <- psych::corr.test(x, method = settings$cor.method, adjust = "none")
    r <- fit$r
    p <- fit$p
  }
  adjusted <- .ggnv_adjust_p_matrix(p, settings$proc)
  .ggnv_topology_correlations(r, adjusted, settings$r.threshold, settings$p.threshold)
}
