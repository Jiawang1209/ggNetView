# Shared implementation for the two double-matrix builders and multi-matrix
# builder. A NULL module.method selects the user-supplied module path.
.ggnv_matrix_graph <- function(mats, multi, module.method, node_annotation,
                               directed, top_modules, seed, transfrom.method,
                               r.threshold, p.threshold, method, cor.method,
                               proc, SpiecEasi.method, sparcc_R, edge_scope,
                               keep_stats = FALSE) {
  .ggnv_check_keep_stats(keep_stats)
  method <- match.arg(method, c("cor", "WGCNA", "SpiecEasi", "SPARCC", "Hmisc"))
  cor.method <- match.arg(cor.method, c("pearson", "kendall", "spearman"))
  proc <- match.arg(proc, stats::p.adjust.methods)
  edge_scope <- match.arg(edge_scope, c("cross", "all"))
  SpiecEasi.method <- match.arg(SpiecEasi.method, c("mb", "glasso"))
  if (!is.logical(directed) || length(directed) != 1L || is.na(directed)) {
    stop("`directed` must be TRUE or FALSE.", call. = FALSE)
  }
  positive_integer <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 &&
      x <= .Machine$integer.max && x == floor(x)
  }
  if (!(positive_integer(top_modules) ||
        (is.numeric(top_modules) && length(top_modules) == 1L && top_modules %in% c(0, Inf)))) {
    stop("`top_modules` must be a nonnegative integer or Inf.", call. = FALSE)
  }
  if (!positive_integer(sparcc_R)) stop("`sparcc_R` must be a positive integer.", call. = FALSE)
  thresholds <- list(r.threshold = r.threshold, p.threshold = p.threshold)
  for (nm in names(thresholds)) {
    x <- thresholds[[nm]]
    if (!is.null(x) && !(is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0 && x <= 1)) {
      stop("`", nm, "` must be NULL or a single number in [0, 1].", call. = FALSE)
    }
  }
  if (is.null(module.method) && !"Modularity" %in% colnames(node_annotation)) {
    stop("`build_graph_from_double_mat_with_module()` requires a `Modularity` column in ",
         "`node_annotation` (one module label per node). Provide it, or use ",
         "`build_graph_from_double_mat()` to detect modules automatically.", call. = FALSE)
  }

  .ggnv_local_seed(seed)
  mats <- .ggnv_matrix_inputs(mats, multi, transfrom.method, method)
  source_id <- rep(names(mats), vapply(mats, nrow, integer(1)))
  ids <- unlist(lapply(mats, rownames), use.names = FALSE)
  pairs <- .ggnv_matrix_pairs(mats, source_id, edge_scope, method, cor.method,
                               SpiecEasi.method, sparcc_R, seed, keep_stats)
  if (keep_stats) {
    candidate_pairs <- nrow(pairs)
    tested_pairs <- sum(is.finite(pairs$p))
  }

  # Adjust once over the requested family, before either filter or the
  # duplication of reciprocal arcs. Rectangular cross-block tests have no
  # diagonal to discard, even when the blocks have the same number of rows.
  # The supplied-module builder historically kept even undefined correlations
  # (e.g. a constant feature) in its unfiltered cross-block Pearson table.
  preserve_missing <- is.null(module.method) && method == "cor" && cor.method == "pearson" &&
    edge_scope == "cross" && all(transfrom.method == "none") &&
    is.null(r.threshold) && is.null(p.threshold)
  keep <- preserve_missing | is.finite(pairs$r)
  if (method == "SpiecEasi") {
    pairs$adjusted <- pairs$p
    keep <- keep & pairs$r != 0
  } else {
    pairs$adjusted <- stats::p.adjust(pairs$p, method = proc)
    if (!is.null(r.threshold)) keep <- keep & abs(pairs$r) >= r.threshold
    if (!is.null(p.threshold)) {
      keep <- keep & is.finite(pairs$adjusted) & pairs$adjusted < p.threshold
    }
  }
  pairs <- pairs[keep, , drop = FALSE]
  if (directed) {
    # Double-matrix calls historically use mat1 -> mat2, while multi-matrix
    # calls return both orientations. Within a block no direction is preferred.
    reverse <- multi | source_id[pairs$i] == source_id[pairs$j]
    back <- pairs[reverse, , drop = FALSE]
    back[c("i", "j")] <- back[c("j", "i")]
    pairs <- rbind(pairs, back)
    pairs <- pairs[order(pairs$i, pairs$j), , drop = FALSE]
  }

  edges <- data.frame(from = ids[pairs$i], to = ids[pairs$j],
                      weight = abs(pairs$r), correlation = pairs$r,
                      corr_direction = as.character(ifelse(pairs$r > 0, "Positive", "Negative")),
                      p_value = pairs$p, p_adjusted = pairs$adjusted)
  if (keep_stats) edges$n_obs <- pairs$n_obs
  # Keep annotations, including a possible user-owned matrix_source column.
  if ("matrix_source" %in% colnames(node_annotation)[-1L]) {
    node_annotation <- as.data.frame(node_annotation)
    key <- "matrix_source_annotation"
    colnames(node_annotation)[match("matrix_source", colnames(node_annotation))] <-
      utils::tail(make.unique(c(colnames(node_annotation), key), sep = "_"), 1L)
  }
  g <- igraph::graph_from_data_frame(edges, vertices = node_annotation, directed = directed)
  # Retain the historical edge ordering. On empty graphs simplify() drops
  # the type of character edge attributes, which breaks tidygraph conversion.
  if (nrow(edges)) g <- igraph::simplify(g, edge.attr.comb = "first")
  g <- igraph::delete_vertices(g, which(igraph::degree(g) == 0))
  g <- .ggnv_matrix_modules(g, module.method, top_modules)
  igraph::V(g)$matrix_source <- source_id[match(igraph::V(g)$name, ids)]
  if (keep_stats) {
    # simplify() may promote integer attributes to doubles.
    igraph::E(g)$n_obs <- as.integer(igraph::E(g)$n_obs)
    g <- .ggnv_edge_settings(
      g, method, cor.method, proc, transfrom.method, r.threshold,
      p.threshold, edge_scope, seed, module.method, SpiecEasi.method, sparcc_R,
      ncol(mats[[1L]]), candidate_pairs, tested_pairs, ids
    )
  }
  g
}

.ggnv_matrix_inputs <- function(mats, multi, transforms, method) {
  unnamed <- !nzchar(names(mats))
  names(mats)[unnamed] <- paste0("mat", which(unnamed))
  names(mats) <- make.unique(names(mats), sep = "_")
  choices <- c("none", "scale", "center", "log2", "log10", "ln", "rrarefy", "rrarefy_relative")
  if (!is.character(transforms) || !length(transforms) || any(!transforms %in% choices)) {
    stop("Invalid `transfrom.method`. Choose from ", paste(choices, collapse = ", "), ".", call. = FALSE)
  }
  if (length(transforms) == 1L) {
    transforms <- rep(transforms, length(mats))
  } else if (length(transforms) != length(mats)) {
    stop("`transfrom.method` must supply one method or one per matrix.", call. = FALSE)
  } else if (!is.null(names(transforms))) {
    if (!setequal(names(transforms), names(mats))) {
      stop("Named `transfrom.method` must match the matrix sources: ",
           paste(names(mats), collapse = ", "), ".", call. = FALSE)
    }
    transforms <- transforms[names(mats)]
  }

  for (i in seq_along(mats)) {
    x <- mats[[i]]
    if (is.data.frame(x)) x <- as.matrix(x)
    if (is.matrix(x) && is.logical(x)) storage.mode(x) <- "integer"
    if (!is.matrix(x) || !is.numeric(x) || !nrow(x) || !ncol(x)) {
      stop("`", names(mats)[i], "` must be a non-empty numeric matrix.", call. = FALSE)
    }
    if (anyNA(colnames(x)) || anyDuplicated(colnames(x))) {
      stop("Duplicate or missing sample IDs are not supported.", call. = FALSE)
    }
    if (anyNA(rownames(x)) || any(!nzchar(rownames(x)))) {
      stop("Feature IDs must not be missing or empty.", call. = FALSE)
    }
    if (any(is.infinite(x))) stop("Matrix entries must not be infinite.", call. = FALSE)
    if (is.null(rownames(x))) rownames(x) <- paste0("V", seq_len(nrow(x)))
    mats[[i]] <- x
  }
  if (multi) {
    # With unnamed samples, the original data-frame conversion used 1, 2, ...
    for (i in seq_along(mats)) {
      if (is.null(colnames(mats[[i]]))) {
        colnames(mats[[i]]) <- as.character(seq_len(ncol(mats[[i]])))
      }
    }
    # A blank label did not contribute a matched observation in the legacy
    # data-frame join. Exclude it rather than matching two unknown samples.
    common <- setdiff(Reduce(intersect, lapply(mats, colnames)), "")
    if (!length(common)) stop("No shared samples across matrices.", call. = FALSE)
    mats <- lapply(mats, function(x) x[, match(common, colnames(x)), drop = FALSE])
    if (anyDuplicated(unlist(lapply(mats, rownames), use.names = FALSE))) {
      stop("Duplicated feature names across matrices are not supported.", call. = FALSE)
    }
  } else {
    mats[[2L]] <- .ggnv_align_double_samples(mats[[1L]], mats[[2L]])
    .ggnv_check_double_features(rownames(mats[[1L]]), rownames(mats[[2L]]))
  }

  for (i in seq_along(mats)) {
    x <- mats[[i]]
    if (method %in% c("SpiecEasi", "SPARCC")) {
      if (any(!is.finite(x)) || any(x < 0)) {
        stop("Counts must be finite and nonnegative.", call. = FALSE)
      }
      x <- x[rowSums(x != 0) > 0, , drop = FALSE]
    }
    if (transforms[i] %in% c("rrarefy", "rrarefy_relative") &&
        (any(!is.finite(x)) || any(x < 0) || any(x != floor(x)) || any(colSums(x) == 0))) {
      stop("Rarefaction requires nonnegative integer counts and positive sample totals.", call. = FALSE)
    }
    mats[[i]] <- apply_transform_method(x, transforms[i])
  }
  mats
}

# Return one row per eligible pair. For two blocks the correlation backends
# that support rectangular input need only compute the requested rectangle.
.ggnv_matrix_pairs <- function(mats, source_id, scope, method, cor.method,
                               SpiecEasi.method, sparcc_R, seed, keep_stats = FALSE) {
  rectangular <- length(mats) == 2L && scope == "cross" && method %in% c("cor", "WGCNA")
  if (rectangular) {
    x <- t(mats[[1L]])
    y <- t(mats[[2L]])
  } else {
    x <- t(do.call(rbind, unname(mats)))
    y <- NULL
  }

  if (method == "cor") {
    result <- psych::corr.test(x, y, method = cor.method, adjust = "none", ci = FALSE)
    r <- result$r
    p <- result$p
  } else if (method == "WGCNA") {
    result <- WGCNA::corAndPvalue(x, y, method = cor.method)
    r <- result$cor
    p <- result$p
  } else if (method == "Hmisc") {
    if (!requireNamespace("Hmisc", quietly = TRUE)) {
      stop("`method = 'Hmisc'` requires the 'Hmisc' package.", call. = FALSE)
    }
    if (cor.method == "kendall") {
      stop("Hmisc::rcorr() only supports 'pearson' or 'spearman', not 'kendall'.", call. = FALSE)
    }
    result <- Hmisc::rcorr(x, type = cor.method)
    r <- result$r
    p <- result$P
  } else if (method == "SPARCC") {
    r <- sparcc_matrix_rcpp(x)
    p <- sparcc_pvalue_rcpp(x, R = sparcc_R, seed = seed)
  } else {
    output <- if (SpiecEasi.method == "mb") "beta" else "partial_correlation"
    r <- spieceasi_matrix_rcpp(x, method = SpiecEasi.method, output = output,
                               lambda.min.ratio = 1e-2, nlambda = 20,
                               pulsar.params = list(rep.num = 50))
    # A sparse inverse-covariance fit has no pairwise p-values.
    p <- NULL
  }

  # Use the backend's counts (a scalar for complete psych inputs).
  # Compositional backends require complete aligned samples.
  if (keep_stats) {
    n <- switch(method, WGCNA = result$nObs, cor = result$n, Hmisc = result$n, nrow(x))
  }
  if (rectangular) {
    pairs <- data.frame(i = rep(seq_len(ncol(x)), each = ncol(y)),
                        j = ncol(x) + rep(seq_len(ncol(y)), times = ncol(x)),
                        r = as.vector(t(r)), p = as.vector(t(p)))
    if (keep_stats) pairs$n_obs <- as.integer(t(n))
    return(pairs)
  }
  # Enumerate the upper triangle in row order to preserve legacy edge order.
  idx <- which(lower.tri(r), arr.ind = TRUE)[, 2:1, drop = FALSE]
  if (scope == "cross") {
    idx <- idx[source_id[idx[, 1L]] != source_id[idx[, 2L]], , drop = FALSE]
  }
  pairs <- data.frame(i = idx[, 1L], j = idx[, 2L], r = as.numeric(r[idx]),
                      p = if (is.null(p)) rep(NA_real_, nrow(idx)) else p[idx])
  if (keep_stats) {
    pairs$n_obs <- if (length(n) == 1L) rep.int(as.integer(n), nrow(idx)) else as.integer(n[idx])
  }
  pairs
}

.ggnv_matrix_membership <- function(g, method) {
  if (!igraph::vcount(g)) return(integer())
  if (method == "Fast_greedy") g <- .ggnv_community_graph(g)
  # Filtering can separate a network into components. Spin glass requires
  # connected input, so assign non-overlapping labels component by component.
  if (method == "Spinglass" && !igraph::is_connected(g, mode = "weak")) {
    group <- igraph::components(g, mode = "weak")$membership
    labels <- integer(length(group))
    offset <- 0L
    for (idx in split(seq_along(group), group)) {
      sub <- igraph::induced_subgraph(g, idx)
      membership <- igraph::membership(igraph::cluster_spinglass(sub))
      labels[idx] <- offset + membership
      offset <- offset + max(membership)
    }
    return(labels)
  }
  igraph::membership(switch(method,
    Fast_greedy = igraph::cluster_fast_greedy(g),
    Walktrap = igraph::cluster_walktrap(g),
    Edge_betweenness = igraph::cluster_edge_betweenness(g),
    Spinglass = igraph::cluster_spinglass(g)
  ))
}

.ggnv_matrix_modules <- function(g, module.method, top_modules) {
  supplied <- is.null(module.method)
  if (supplied) {
    labels <- as.character(igraph::V(g)$Modularity)
  } else {
    membership <- .ggnv_matrix_membership(g, module.method)
    igraph::V(g)$modularity <- membership
    labels <- as.character(membership)
  }
  ranked <- names(sort(table(labels), decreasing = TRUE))
  if (length(ranked) < top_modules) {
    message(paste("The max module in network is", length(ranked), "we use the",
                  length(ranked), " modules for next analysis"))
  }
  labels[!labels %in% head(ranked, top_modules)] <- "Others"
  igraph::V(g)$modularity2 <- labels

  # Preserve the original column order, factor levels and Segree alias.
  graph <- tidygraph::as_tbl_graph(g)
  if (supplied) {
    levels_out <- c(setdiff(ranked, "Others"), "Others")
    graph <- tidygraph::mutate(graph, modularity2 = factor(modularity2, levels = levels_out, ordered = TRUE),
                                Modularity = modularity2, modularity3 = as.character(modularity2))
  } else {
    graph <- tidygraph::mutate(graph, modularity = factor(modularity),
                                modularity2 = factor(modularity2),
                                modularity3 = as.character(modularity2), Modularity = modularity2)
  }
  graph %>%
    tidygraph::mutate(Degree = tidygraph::centrality_degree(mode = "out"),
                      Segree = Degree,
                      Strength = tidygraph::centrality_degree(weights = weight)) %>%
    tidygraph::arrange(modularity2, desc(Degree))
}
