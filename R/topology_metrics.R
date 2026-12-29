# Full fits, stability draws and label permutations share these target
# measurements. Resampling omits only the random graph comparison.
.ggnv_topology_metrics <- function(ig, network.raw, mat, sp.ra2, bootstrap,
                                   target_only = FALSE, execution = NULL) {
  removal <- .ggnv_topology_removals(network.raw, sp.ra2, bootstrap)
  cohesion <- .compute_cohension(network.raw, mat)
  measure <- function() .ggnv_graph_metrics(
    ig, cohesion$cohension_position, cohesion$cohension_negative,
    mean(removal$remain.mean[removal$weighted == "weighted"]),
    mean(removal$remain.mean[removal$weighted == "unweighted"])
  )
  if (target_only) {
    # Empty graphs retain finite counts but have undefined extrema.
    values <- if (igraph::vcount(ig)) measure() else suppressWarnings(measure())
    values[!is.finite(values)] <- NA_real_
    return(values)
  }

  target <- measure()
  reference <- .ggnv_topology_nulls(igraph::vcount(ig), igraph::ecount(ig),
                                     igraph::is_directed(ig), bootstrap, execution)
  # Preserve the original metric names and output column spellings.
  topology <- tibble::tibble(
    Topology = names(target), Target_network = unname(target),
    Random_nerwork = if (length(reference)) unname(colMeans(do.call(rbind, reference))) else NA_real_
  )
  list(topology = topology, Robustness = removal)
}

# Simulate weighted removals first, then unweighted, in the original order
# of fractions and replicates. Switching this order changes seeded results.
.ggnv_topology_removals <- function(raw, abundance, bootstrap) {
  fractions <- seq(0.05, 1, by = 0.05)
  simulate <- function(weighted) {
    if (is.null(raw) || bootstrap == 0L || nrow(raw) == 0L) {
      return(data.frame(remain.mean = NA, remain.sd = NA, remain.se = NA))
    }
    n <- nrow(raw)
    t(vapply(fractions, function(fraction) {
      remaining <- vapply(seq_len(bootstrap), function(i) {
        removed <- sample(seq_len(n), round(n * fraction))
        net <- raw
        net[removed, ] <- 0
        net[, removed] <- 0
        if (weighted) net <- net * abundance
        lost <- which(colMeans(net) <= 0)
        (n - length(lost)) / n
      }, numeric(1))
      spread <- stats::sd(remaining)
      c(remain.mean = mean(remaining), remain.sd = spread, remain.se = spread / bootstrap^0.5)
    }, numeric(3)))
  }
  weighted <- simulate(TRUE)
  unweighted <- simulate(FALSE)
  data.frame(Proportion.removed = rep(fractions, 2L),
             rbind(weighted, unweighted),
             weighted = rep(c("weighted", "unweighted"), each = length(fractions)))
}

.ggnv_network_efficiency <- function(ig) {
  inverse <- 1 / igraph::distances(ig, weights = NA)
  diag(inverse) <- NA
  mean(inverse, na.rm = TRUE)
}

# Structural paths are unweighted for both target and G(n,m) graphs.
# Only directed modularity uses the undirected strength projection.
.ggnv_graph_metrics <- function(ig, positive = NA_real_, negative = NA_real_,
                                weighted = NA_real_, unweighted = NA_real_) {
  efficiency <- .ggnv_network_efficiency(ig)
  # One set of node-deletion distances supplies both the sum and maximum.
  information <- vapply(seq_len(igraph::vcount(ig)), function(i) {
    remaining <- .ggnv_network_efficiency(igraph::delete_vertices(ig, i))
    (efficiency - remaining) / efficiency
  }, numeric(1))
  eigen <- mean(igraph::eigen_centrality(ig)$vector, na.rm = TRUE)
  community <- .ggnv_community_graph(ig)
  membership <- igraph::membership(igraph::cluster_fast_greedy(community))
  core <- igraph::coreness(ig)
  c(
    Node = igraph::vcount(ig),
    Edge = igraph::ecount(ig),
    Degree = mean(igraph::degree(ig, mode = "all")),
    Distance = igraph::mean_distance(ig, directed = FALSE, weights = NA),
    Diameter = igraph::diameter(ig, directed = FALSE, weights = NA),
    Density = igraph::edge_density(ig),
    Transitivity_global = igraph::transitivity(ig, type = "global"),
    Transitivity_local = mean(igraph::transitivity(ig, type = "local"), na.rm = TRUE),
    Betweenness = mean(igraph::betweenness(ig, weights = NA), na.rm = TRUE),
    Betweenness_edge = mean(igraph::edge_betweenness(ig, weights = NA), na.rm = TRUE),
    Closeness = mean(igraph::closeness(ig, weights = NA), na.rm = TRUE),
    Eigen_centrality = eigen,
    Modularity = igraph::modularity(community, membership),
    K_core_mean = mean(core, na.rm = TRUE),
    K_core_max = max(core, na.rm = TRUE),
    K_core_min = min(core, na.rm = TRUE),
    Network_efficiency = efficiency,
    Network_info.centrality = sum(information),
    Cohension_Positive = positive,
    Cohension_Negative = negative,
    Robustness_weight = weighted,
    Robustness_unweight = unweighted,
    Vulenrability = max(information),
    Stability = mean(c(weighted, unweighted))
  )
}

# Null graphs require only three scalars from the target. Keep the large
# matrices and removal simulations out of the future's captured environment.
.ggnv_topology_nulls <- function(n, m, directed, bootstrap, execution) {
  force(n)
  force(m)
  force(directed)
  previous <- future::plan("list")
  limit <- getOption("future.globals.maxSize")
  on.exit({
    options(future.globals.maxSize = limit)
    future::plan(previous)
  }, add = TRUE)

  if (is.null(execution) || isFALSE(execution$parallel)) {
    options(future.globals.maxSize = Inf)
    future::plan(future::sequential)
  } else if (isTRUE(execution$parallel)) {
    options(future.globals.maxSize = 6 * 1024^3)
    workers <- execution$n_workers
    if (is.null(workers) || !is.finite(workers) || workers < 1L) {
      workers <- future::availableCores()
    }
    future::plan(future::multisession, workers = workers)
    message("Number of parallel workers: ", workers)
  } else {
    stop("`parallel` must be TRUE or FALSE.", call. = FALSE)
  }

  # The same L'Ecuyer streams make the comparison invariant to worker count.
  simulate <- function(progress = NULL) {
    future.apply::future_lapply(seq_len(bootstrap), function(i) {
      graph <- igraph::sample_gnm(n = n, m = m, directed = directed, loops = FALSE)
      metrics <- .ggnv_graph_metrics(graph)
      if (!is.null(progress)) progress()
      metrics
    }, future.seed = TRUE)
  }
  if (is.null(execution)) return(simulate())
  progressr::with_progress({
    progress <- progressr::progressor(steps = bootstrap)
    simulate(progress)
  })
}
