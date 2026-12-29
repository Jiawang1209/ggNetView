# The same survivor metrics apply to every strategy and to its null draws.
.ggnv_attack_metrics <- function(sub, n_original) {
  nv <- igraph::vcount(sub)
  if (nv == 0L) {
    return(c(LCC_fraction = 0, N_components = 0, Natural_connectivity = 0,
             Efficiency = 0, Mean_degree = 0, Density = 0,
             Transitivity_global = 0, Modularity = 0))
  }
  comps <- igraph::components(sub)
  lcc   <- max(comps$csize) / n_original
  ncomp <- comps$no

  # natural connectivity: log(mean(exp(eigenvalues of adjacency)))
  # Use the log-sum-exp trick to avoid Inf when the largest eigenvalue is
  # large (exp() overflow) in dense subgraphs.
  # For directed graphs this structural metric is defined on the unweighted
  # undirected union projection: either arc creates one undirected edge.
  # This yields real eigenvalues and is invariant to vertex ordering.
  # Reuse the projection for modularity, which also uses its edge strengths.
  community_graph <- .ggnv_community_graph(sub)
  A  <- as.matrix(igraph::as_adjacency_matrix(community_graph, sparse = FALSE))
  ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  ev_max <- max(ev)
  nat <- ev_max + log(mean(exp(ev - ev_max)))

  dd <- 1 / igraph::distances(sub, weights = NA)
  diag(dd) <- NA
  eff <- mean(dd, na.rm = TRUE)

  deg <- mean(igraph::degree(sub))
  den <- igraph::edge_density(sub)
  tg  <- igraph::transitivity(sub, type = "global")
  mod <- tryCatch(
    igraph::modularity(community_graph,
                       igraph::membership(igraph::cluster_fast_greedy(community_graph))),
    error = function(e) NA_real_
  )
  c(LCC_fraction = lcc, N_components = ncomp, Natural_connectivity = nat,
    Efficiency = eff, Mean_degree = deg, Density = den,
    Transitivity_global = ifelse(is.nan(tg), 0, tg),
    Modularity = mod)
}

.ggnv_attack_rank <- function(ig, centrality, decreasing, stable) {
  vnames <- igraph::V(ig)$name
  score <- switch(
    centrality,
    degree      = igraph::degree(ig),
    strength    = igraph::strength(ig, weights = igraph::E(ig)$weight),
    betweenness = igraph::betweenness(ig, weights = NA),
    closeness   = igraph::closeness(ig, weights = NA),
    eigenvector = igraph::eigen_centrality(ig)$vector,
    ivi = {
      if (!requireNamespace("influential", quietly = TRUE)) {
        stop("centrality = 'ivi' requires the `influential` package.",
             call. = FALSE)
      }
      gi <- get_node_ivi(tidygraph::as_tbl_graph(ig))
      iv <- gi %>% tidygraph::activate(nodes) %>% tidygraph::as_tibble()
      stats::setNames(iv$IVI, iv$name)[vnames]
    }
  )
  if (stable && centrality == "eigenvector") score <- round(score, 12)
  names(score) <- vnames
  order(score, decreasing = decreasing)
}

.ggnv_attack_input <- function(graph) {
  if (!inherits(graph, "tbl_graph")) {
    stop("`graph_obj` must be a tbl_graph (e.g. produced by build_graph_from_mat()).",
         call. = FALSE)
  }
  ig <- tidygraph::as.igraph(graph)
  n <- igraph::vcount(ig)
  if (!n) stop("`graph_obj` has zero vertices.", call. = FALSE)
  ids <- igraph::V(ig)$name
  if (is.null(ids)) ids <- as.character(seq_len(n))
  ids <- as.character(ids)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("Node names must be unique, nonmissing and nonempty.", call. = FALSE)
  }
  igraph::set_vertex_attr(ig, "name", value = ids)
}

# Ties keep vertex order. Adaptive ranking follows the surviving vertex
# indices, even when the original names look like integer indices.
.ggnv_attack_order <- function(ig, centrality, decreasing, adaptive, k, stable) {
  if (!adaptive) return(.ggnv_attack_rank(ig, centrality, decreasing, stable))
  current <- ig
  indices <- seq_len(igraph::vcount(ig))
  removed <- integer(k)
  for (i in seq_len(k)) {
    pos <- if (length(indices) == 1L || igraph::ecount(current) == 0L) 1L else {
      .ggnv_attack_rank(current, centrality, decreasing, stable)[1L]
    }
    removed[i] <- indices[pos]
    indices <- indices[-pos]
    current <- igraph::delete_vertices(current, pos)
  }
  removed
}

.ggnv_survivors <- function(ig, removed, keep_isolates) {
  if (!length(removed)) return(ig)
  g <- igraph::delete_vertices(ig, removed)
  if (!keep_isolates && igraph::vcount(g)) {
    g <- igraph::delete_vertices(g, which(igraph::degree(g) == 0L))
  }
  g
}

.ggnv_survivor_graph <- function(ig, update_centrality, recompute_modules) {
  if (update_centrality) {
    igraph::V(ig)$Degree <- igraph::degree(ig, mode = "out")
    if ("Segree" %in% igraph::vertex_attr_names(ig)) igraph::V(ig)$Segree <- igraph::V(ig)$Degree
    igraph::V(ig)$Strength <- igraph::strength(ig, mode = "out")
  }
  if (recompute_modules && igraph::vcount(ig)) {
    m <- if (igraph::ecount(ig)) {
      igraph::membership(igraph::cluster_fast_greedy(.ggnv_community_graph(ig)))
    } else seq_len(igraph::vcount(ig))
    igraph::V(ig)$modularity <- as.integer(m)
    igraph::V(ig)$modularity2 <- as.character(m)
    igraph::V(ig)$modularity3 <- as.character(m)
    igraph::V(ig)$Modularity <- factor(as.character(m), levels = as.character(sort(unique(m))),
                                        ordered = TRUE)
  }
  tidygraph::as_tbl_graph(ig)
}
