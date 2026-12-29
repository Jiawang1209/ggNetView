test_that("list inputs preserve names, seed offsets and complete topology results", {
  m <- rbind(a = 1:9, b = 9:1, c = c(1, 4, 2, 7, 3, 8, 5, 6, 9))
  colnames(m) <- paste0("s", 1:9)
  g <- tidygraph::as_tbl_graph(igraph::make_ring(3))
  fit <- function(fun, ...) fun(..., proc = "none", p.threshold = 1,
                                r.threshold = .1, bootstrap = 2)
  set.seed(276)
  before <- .Random.seed
  expected <- list(first = fit(get_network_topology, g, mat = m, seed = 41),
                   second = fit(get_network_topology, g, mat = m, seed = 42))
  for (fun in list(get_network_topology, get_network_topology_parallel)) {
    results <- fit(fun, graph_obj_list = list(g, g), seed = 41,
                   graph_mat_list = list(first = m, second = m))
    expect_identical(results, expected)
    expect_identical(.Random.seed, before)
    expect_error(fun(graph_obj_list = list(g), graph_mat_list = list(m, m)), "same length")
    expect_error(fun(g, method = "unsupported"), "arg")
  }
})

test_that("information centrality and vulnerability reflect the same node deletions", {
  g <- igraph::make_star(5, mode = "undirected")
  out <- get_network_topology(tidygraph::as_tbl_graph(g), bootstrap = 0)$topology
  # Efficiency is 7/10, 0 after removing the hub and 3/4 after removing a leaf.
  losses <- (7/10 - c(0, rep(3/4, 4))) / (7/10)
  expect_equal(out$Target_network[out$Topology == "Network_info.centrality"], sum(losses))
  expect_equal(out$Target_network[out$Topology == "Vulenrability"], max(losses))
})
