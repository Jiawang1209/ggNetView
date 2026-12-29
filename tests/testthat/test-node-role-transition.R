test_that("roles follow ggnetview_zipi on the original graphs before ID matching", {
  ig <- igraph::make_graph("Zachary")
  igraph::V(ig)$name <- as.character(seq_len(igraph::vcount(ig)))
  g <- suppressMessages(build_graph_from_igraph(ig))
  sub <- igraph::delete_vertices(g, 1L)
  roles <- get_node_role_transition(list(full = g, subset = sub),
                                    zi_threshold = 1.2, pi_threshold = 0.45)
  expected <- ggnetview_zipi(get_graph_nodes(g), get_graph_adjacency(g),
                             "Modularity", "Degree", zi_threshold = 1.2, pi_threshold = 0.45)$data
  d <- roles$transitions
  expect_identical(d$name, expected$name)
  expect_equal(d$zi_a, expected$within_module_connectivities)
  expect_equal(d$pi_a, expected$among_module_connectivities)
  expect_identical(d$role_a, as.character(expected$type))
  expect_identical(d$status[1L], "lost")
  expect_true(is.na(d$role_b[1L]))
  expect_equal(sum(roles$counts$n), 34)
  expect_equal(sum(roles$counts$fraction), 1)
})

test_that("role_col allows custom categories, reordered IDs, missing nodes and isolated graphs", {
  a <- igraph::make_empty_graph(3, directed = FALSE)
  igraph::V(a)$name <- c("a|b", "b", "c")
  igraph::V(a)$label <- c("one", "two", "Absent")
  b <- igraph::make_empty_graph(3, directed = FALSE)
  igraph::V(b)$name <- c("b", "a|b", "d")
  igraph::V(b)$label <- c("two", "two", "one")
  blank <- igraph::make_empty_graph(directed = FALSE)
  graphs <- list("A|B" = a, C = b, D = blank)
  roles <- get_node_role_transition(graphs, role_col = "label", comparisons = "adjacent")
  expect_identical(roles$settings$pairs$group_b, c("C", "D"))
  expect_identical(roles$transitions$status[1:4], c("changed", "retained", "lost", "gained"))
  expect_true(all(is.na(roles$node_info$zi)))
  expect_equal(sum(roles$counts$n), 7)
  ref <- get_node_role_transition(graphs, reference = "D", role_col = "label")
  expect_true(all(ref$transitions$status == "gained"))
  expect_equal(ref$settings$pairs$group_b, c("A|B", "C"))
  for (type in c("heatmap", "flow")) {
    p <- ggnetview_role_transition(roles, type)
    expect_s3_class(p, "ggplot")
    bld <- ggplot2::ggplot_build(p)
    expect_equal(nrow(bld$layout$layout), 2L)
    if (type == "flow") {
      bars <- bld$data[[2L]]
      expect_equal(sum(bars$ymax - bars$ymin), 4)
    }
  }
  expect_error(get_node_role_transition(graphs, comparisons = "adjacent", reference = "D"), "reference")
  expect_error(get_node_role_transition(graphs, pi_threshold = 1.1), "pi_threshold")
  expect_error(get_node_role_transition(graphs, zi_threshold = NA), "zi_threshold")
  expect_error(get_node_role_transition(graphs, role_col = "missing"), "role_col")
  expect_error(get_node_role_transition(graphs), "module_col")
  expect_error(ggnetview_role_transition(1), "get_node_role_transition")
})

test_that("isolates are classified, empty graphs are absent, directed rows use outgoing neighbours", {
  g <- igraph::make_empty_graph(4L, directed = TRUE)
  g <- igraph::add_edges(g, c(1, 2, 1, 3))
  igraph::V(g)$name <- letters[1:4]
  igraph::V(g)$partition <- c("x", "y", "z", "z")
  blank <- igraph::make_empty_graph(directed = TRUE)
  d <- get_node_role_transition(list(a = g, b = blank), module_col = "partition",
                                pi_threshold = 0.5)
  expect_equal(d$node_info$pi, c(0.5, 0, 0, 0))
  expect_equal(d$node_info$role, c("Connectors", rep("Peripherals", 3)))
  expect_true(all(d$transitions$status == "lost"))
  empty <- get_node_role_transition(list(a = blank, b = blank))
  expect_equal(nrow(empty$counts), 0L)
  expect_s3_class(ggnetview_role_transition(empty), "ggplot")
})
