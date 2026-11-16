audit_triangle <- function(weights = c(0.1, 0.1, 0.9)) {
  ig <- igraph::graph_from_edgelist(matrix(c('A','B','B','C','A','C'), ncol = 2, byrow = TRUE), directed = FALSE)
  igraph::E(ig)$weight <- weights
  tidygraph::as_tbl_graph(ig)
}

audit_nodes <- function(g) tidygraph::as_tibble(tidygraph::activate(g, nodes))

test_that('centralities use explicit unweighted, distance and strength definitions', {
  g <- audit_triangle()
  ig <- tidygraph::as.igraph(g)
  for (weighted in c(FALSE, TRUE)) {
    nd <- audit_nodes(get_node_centrality(g, weighted = weighted))
    distance <- if (weighted) 1 / igraph::E(ig)$weight else NA
    strength <- if (weighted) igraph::E(ig)$weight else NA
    expect_equal(nd$Betweenness, as.numeric(igraph::betweenness(ig, directed = FALSE, weights = distance)))
    expect_equal(nd$Closeness, as.numeric(igraph::closeness(ig, mode = 'all', weights = distance)))
    expect_equal(nd$Harmonic, as.numeric(igraph::harmonic_centrality(ig, weights = distance)))
    expect_equal(nd$Eigenvector, as.numeric(igraph::eigen_centrality(ig, directed = FALSE, weights = strength)$vector))
    expect_equal(nd$PageRank, as.numeric(igraph::page_rank(ig, directed = FALSE, weights = strength)$vector))
    if ('hits_scores' %in% getNamespaceExports('igraph')) {
      hits <- igraph::hits_scores(ig, weights = strength)
      expect_equal(nd$Hub_score, as.numeric(hits$hub))
      expect_equal(nd$Authority_score, as.numeric(hits$authority))
    }
  }
})

test_that('invalid weighted centrality falls back explicitly and warns', {
  for (bad in c(0, -1, NA, Inf)) {
    g <- audit_triangle(c(0.1, bad, 0.9))
    out <- NULL
    expect_warning(out <- get_node_centrality(g, measures = 'Betweenness', weighted = TRUE), 'unweighted')
    expect_equal(audit_nodes(out)$Betweenness, rep(0, 3))
  }
})

test_that('topology compares target and null with the same unweighted paths', {
  g <- audit_triangle()
  for (fun in list(get_network_topology, get_network_topology_parallel)) {
    out <- fun(graph_obj = g, bootstrap = 2, seed = 21)$topology
    expected <- c(Distance = 1, Diameter = 1, Network_efficiency = 1, Betweenness = 0, Betweenness_edge = 1, Closeness = 0.5)
    for (nm in names(expected)) {
      row <- out[out$Topology == nm, ]
      expect_equal(row$Target_network, unname(expected[nm]))
      expect_equal(row$Random_nerwork, unname(expected[nm]))
    }
    expect_equal(out$Target_network[out$Topology == 'Eigen_centrality'], mean(igraph::eigen_centrality(tidygraph::as.igraph(g))$vector))
  }
})

test_that('structural attacks use unweighted paths and retain binary natural connectivity', {
  g <- audit_triangle()
  out <- get_network_perturbation(g, strategy = 'targeted', centrality = 'betweenness', fractions = 1, plot = FALSE)
  expect_equal(out$curve$value[out$curve$fraction == 0 & out$curve$metric == 'Efficiency'], 1)
  ig <- tidygraph::as.igraph(g)
  A <- as.matrix(igraph::as_adjacency_matrix(ig, sparse = FALSE))
  ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  ref <- max(ev) + log(mean(exp(ev - max(ev))))
  expect_equal(out$curve$value[out$curve$fraction == 0 & out$curve$metric == 'Natural_connectivity'], ref)
})

test_that('attack R_index integrates sampled fraction coordinates', {
  g <- tidygraph::as_tbl_graph(igraph::make_full_graph(10))
  for (strategy in c('targeted', 'random')) {
    out <- get_network_perturbation(g, strategy = strategy, fractions = c(0.9, 1), bootstrap = 2, plot = FALSE)
    expect_equal(out$robustness_index$R_index, 0.5)
    full <- get_network_perturbation(g, strategy = strategy, bootstrap = 2, plot = FALSE)
    # With ten nodes, round(10 * fraction) makes the default 5% grid
    # a staircase; its observed-coordinate trapezoidal area is 0.495.
    expect_equal(full$robustness_index$R_index, 0.495)
    tiny <- get_network_perturbation(g, strategy = strategy, fractions = c(0.01, 0.02), bootstrap = 2, plot = FALSE)
    expect_equal(unique(tiny$curve$fraction), c(0, 0.01, 0.02))
    expect_equal(tiny$robustness_index$R_index, 0.02)
  }
  for (bad in list(numeric(), 0, -0.1, 1.1, NA_real_, Inf, '0.5')) {
    expect_error(get_network_perturbation(g, fractions = bad, bootstrap = 2, plot = FALSE), 'fractions')
  }
})

test_that('RMT constant and one-point score components have finite stable scores', {
  set.seed(42)
  mat <- matrix(rnorm(120 * 100), 120, 100, dimnames = list(paste0('v', 1:120), paste0('s', 1:100)))
  out <- ggNetView_RMT(mat, method = 'cor', interval = c(0, 0.1), nr_thresholds = 5, verbose = FALSE)
  expect_true(all(is.finite(out$scores$auto_score)))
  expect_length(out$chosen_threshold, 1)
  one <- ggNetView_RMT(mat, method = 'cor', interval = c(0, max(abs(cor(t(mat)))[upper.tri(cor(t(mat)))])), nr_thresholds = 2, min.mat.dim = 120, verbose = FALSE)
  expect_equal(one$scores$auto_score, 0)
  expect_equal(one$chosen_threshold, 0)
  single <- ggNetView_RMT(mat, method = 'cor', interval = c(0, 0.1), nr_thresholds = 1, verbose = FALSE)
  expect_equal(single$scores$auto_score, 0)
  expect_equal(single$chosen_threshold, 0)
  expect_error(ggNetView_RMT(mat, method = 'cor', min.mat.dim = 121, verbose = FALSE), 'No valid threshold')
})

test_that('SparCC topology applies proc to the unique-pair p matrix', {
  set.seed(4)
  mat <- matrix(rexp(40), 4, 10, dimnames = list(LETTERS[1:4], paste0('s', 1:10)))
  corr <- matrix(0.6, 4, 4); diag(corr) <- 1
  p <- matrix(0.02, 4, 4); diag(p) <- 0
  p[1,2] <- p[2,1] <- 0.001
  seen <- list()
  original <- .ggnv_adjust_p_matrix
  local_mocked_bindings(sparcc_matrix_rcpp = function(...) corr,
    sparcc_pvalue_rcpp = function(...) p,
    .ggnv_adjust_p_matrix = function(p_mat, proc_method) {
      seen[[length(seen) + 1L]] <<- proc_method
      original(p_mat, proc_method)
    }, .package = 'ggNetView')
  g <- audit_triangle()
  for (fun in list(get_network_topology, get_network_topology_parallel)) {
    for (proc in c('none', 'bonferroni')) {
      out <- fun(graph_obj = g, mat = mat, method = 'SPARCC', proc = proc, r.threshold = 0.5, p.threshold = 0.05, bootstrap = 2)
      # All six pairs pass raw p < 0.05; only A--B survives six-test Bonferroni.
      keep <- if (proc == 'none') 1:4 else 1:2
      expected <- 0.6 * mean(rowMeans(mat)[keep])
      expect_equal(out$topology$Target_network[out$topology$Topology == 'Cohension_Positive'], expected)
    }
  }
  expect_equal(unlist(seen), rep(c('none', 'bonferroni'), 2))
})


test_that('RMT missing NNSD components contribute neutral finite scores', {
  set.seed(42)
  mat <- matrix(rnorm(8 * 20), 8, 20, dimnames = list(LETTERS[1:8], paste0('s', 1:20)))
  out <- suppressWarnings(ggNetView_RMT(mat, method = 'cor', interval = c(0, 0.1),
    nr_thresholds = 3, min.mat.dim = 2, verbose = FALSE))
  expect_true(all(is.na(out$scores$kld_exp)))
  expect_equal(out$scores$auto_score, rep(0, nrow(out$scores)))
  expect_equal(out$chosen_threshold, 0)
})

test_that('targeted path centralities rank on structural unweighted paths', {
  ig <- igraph::graph_from_edgelist(matrix(c('A','B','B','C','A','C','C','D'), ncol = 2, byrow = TRUE), directed = FALSE)
  igraph::E(ig)$weight <- c(0.1, 0.1, 0.9, 0.1)
  g <- tidygraph::as_tbl_graph(ig)
  for (centrality in c('betweenness', 'closeness')) {
    out <- get_network_perturbation(g, strategy = 'targeted', centrality = centrality, fractions = 0.25, plot = FALSE)
    # C is the unweighted articulation-point target; removing it leaves A--B
    # and the isolated D, hence LCC = 2 / 4.
    expect_equal(out$curve$value[out$curve$metric == 'LCC_fraction' & out$curve$fraction == 0.25], 0.5)
  }
})

test_that('manual attack area stops at the observed removal fraction', {
  ig <- igraph::make_full_graph(10)
  igraph::V(ig)$name <- as.character(1:10)
  out <- get_network_perturbation(tidygraph::as_tbl_graph(ig), strategy = 'manual', target = c('1', '2'), plot = FALSE)
  expect_equal(out$robustness_index$R_index, 0.18)
})
