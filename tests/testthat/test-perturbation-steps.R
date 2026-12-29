test_that("adaptive attacks rerank the survivor graph and snapshots retain attributes", {
  # All nodes initially tie on the cycle. After removing vertex 1 the
  # surviving endpoints are no longer the highest degree vertices.
  ig <- igraph::make_ring(6)
  igraph::V(ig)$name <- letters[1:6]
  igraph::V(ig)$network <- rep("site", 6)
  g <- tidygraph::as_tbl_graph(ig)
  fixed <- get_network_perturbation(g, "targeted", fractions = 2/6, return_graph=TRUE)
  changed <- get_network_perturbation(g, "targeted", fractions = c(1/6,2/6,1),
    adaptive = TRUE, return_graph = TRUE, recompute_modules = TRUE)
  expect_identical(fixed$removed_nodes$name, c("a","b"))
  expect_identical(changed$removed_nodes$name[changed$removed_nodes$n_removed == 2], c("a","c"))
  expect_equal(changed$removed_nodes$original_network, rep("site", 9))
  expect_equal(igraph::vcount(changed$graph[[3L]]), 0)
  expect_true("Modularity" %in% names(get_graph_nodes(changed$graph[[2L]])))
  expect_error(get_network_perturbation(g, "random", adaptive = TRUE), "targeted")
  r <- get_network_perturbation(g, "random", fractions = c(0.01, 0.5), bootstrap=3, return_graph=TRUE)
  expect_equal(igraph::vcount(r$graph[[1L]]), 6)
  expect_equal(nrow(r$removed_nodes), 3L)
  expect_equal(igraph::vcount(r$graph[[2L]]), 3)
})

test_that("leave-one-out losses agree with independent manual deletions", {
  g <- make_test_wgcna_graph()
  r <- get_node_robustness(g, target = c("9","1"))
  expect_identical(r$node_info$name, c("9","1"))
  for (node in r$node_info$name) {
    m <- get_network_perturbation(g, "manual", target = node, return_graph = TRUE)
    expect_equal(r$topology$loss[r$topology$name == node], m$topology$loss)
  }
  expect_true(all(is.na(get_graph_nodes(r$graph)$delta_lcc[-c(1,9)])))
  expect_error(get_node_robustness(g, "missing"), "target")
  all_nodes <- get_node_robustness(g)
  expect_no_error(ggplot2::ggplot_build(ggNetView(all_nodes$graph, layout = "pack",
                                                   node_size = "delta_connectivity")))
})

test_that("threshold, steepest decline and fitted knot have distinct definitions", {
  d <- data.frame(strategy="targeted",fraction=(0:6)/10,metric="test",
                  value=c(10,9,8,7,5,3,1))
  a <- get_network_critical_point(d, "test", method="all")
  expect_equal(a$fraction[c(1,3)], c(0.4,0.3))
  expect_true(a$fraction[2] %in% c(.4,.5,.6))
  b <- get_network_critical_point(d[1:4, ], "test", method="all")
  expect_identical(b$status,c("not_reached","ok","insufficient_data"))
  expect_true(is.na(b$fraction[1L]))
  d$value <- 7:1
  expect_equal(get_network_critical_point(d,"test",method="breakpoint")$status,"no_break")
  g <- make_test_wgcna_graph()
  res <- get_network_perturbation(graph_obj_list=list(A=g,B=g), strategy="targeted",
                                  fractions=c(.1,.3,.7,1))
  expect_equal(nrow(get_network_critical_point(res)),2)
  expect_equal(length(ggplot2::ggplot_build(res$plot)$layout$panel_params),2L)
  expect_error(ggnetview_perturbation_heatmap(res), "fraction")
  expect_no_error(ggplot2::ggplot_build(ggnetview_perturbation_heatmap(res, fraction=.3)))
})
