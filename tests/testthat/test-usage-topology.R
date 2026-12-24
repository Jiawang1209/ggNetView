test_that("topology and builders apply the same strict adjusted p cutoff", {
  m <- rbind(A = 1:12, B = 1:12 + c(1, -1),
             C = c(8, 2, 5, 10, 11, 1, 4, 7, 9, 6, 3, 2))
  m <- rbind(m, D = m["C", ] + c(-0.5, 0.5))
  colnames(m) <- paste0("s", seq_len(ncol(m)))

  # Real Pearson correlations have two strong positive pairs and four
  # negative pairs with Holm-adjusted p exactly 1. For SparCC, control the
  # permutation boundary so this check does not depend on a random draw.
  r <- stats::cor(t(m))
  p <- matrix(0.05, 4, 4)
  p[1, 2] <- p[2, 1] <- p[3, 4] <- p[4, 3] <- 0.001
  diag(p) <- 0
  local_mocked_bindings(
    sparcc_matrix_rcpp = function(...) r,
    sparcc_pvalue_rcpp = function(...) p,
    .package = "ggNetView"
  )

  for (method in c("WGCNA", "cor", "SPARCC")) {
    proc <- if (method == "SPARCC") "none" else "holm"
    cutoff <- if (method == "SPARCC") 0.05 else 1
    g <- suppressMessages(build_graph_from_mat(m, method = method, proc = proc,
      r.threshold = 0, p.threshold = cutoff))
    expect_equal(igraph::ecount(g), 2L)
    expect_true(all(igraph::E(g)$correlation > 0))
    expected <- mean(rowMeans(m) * rep(c(r[1, 2], r[3, 4]), each = 2))

    for (f in list(get_network_topology, get_network_topology_parallel)) {
      at <- f(g, mat = m, method = method, proc = proc, r.threshold = 0,
              p.threshold = cutoff, bootstrap = 2)
      below <- f(g, mat = m, method = method, proc = proc, r.threshold = 0,
                 p.threshold = cutoff - 1e-8, bootstrap = 2)
      z <- at$topology
      expect_true(is.na(z$Target_network[z$Topology == "Cohension_Negative"]))
      expect_equal(z$Target_network[z$Topology == "Cohension_Positive"], expected)
      expect_equal(at$Robustness, below$Robustness)
    }
  }
})

test_that("attack modularity uses the same strength projection as static topology", {
  arcs <- data.frame(from = c("A", "B", "B", "C", "D", "D", "E"),
                     to = c("B", "A", "C", "D", "C", "E", "A"),
                     weight = c(5, 2, 0.1, 3, 6, 0.1, 0.2))
  directed <- igraph::graph_from_data_frame(arcs, directed = TRUE)
  # Independent undirected reference with both reciprocal pairs summed.
  edges <- arcs[c(1, 3, 4, 6, 7), ]
  edges$weight <- c(7, 0.1, 9, 0.1, 0.2)
  reference <- igraph::graph_from_data_frame(edges, directed = FALSE)
  modularity <- function(g) {
    igraph::modularity(g, igraph::membership(igraph::cluster_fast_greedy(g)))
  }
  expected <- c(modularity(reference), modularity(igraph::delete_vertices(reference, "E")))

  for (ig in list(directed, reference)) {
    g <- tidygraph::as_tbl_graph(ig)
    curve <- get_network_perturbation(g, strategy = "manual", target = "E", plot = FALSE)$curve
    expect_equal(curve$value[curve$metric == "Modularity"], expected)
    expect_equal(curve$value[curve$metric == "Density" & curve$fraction == 0],
                 igraph::edge_density(ig))
    static <- get_network_topology(g, bootstrap = 0)$topology
    expect_equal(static$Target_network[static$Topology == "Modularity"], expected[1])
  }
})
