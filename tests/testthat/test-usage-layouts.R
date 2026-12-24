.usage_layout_graph <- function(counts = c(2L, 6L)) {
  ig <- igraph::make_ring(sum(counts))
  igraph::V(ig)$name <- paste0("n", seq_len(sum(counts)))
  igraph::V(ig)$Modularity <- rep(LETTERS[seq_along(counts)], counts)
  suppressMessages(build_graph_from_igraph(ig))
}

.usage_layout_points <- function(plot) {
  Filter(function(l) inherits(l$geom, "GeomPoint"), plot$layers)[[1L]]$data
}

test_that("explicit order keeps unequal modules on their own bipartite sides", {
  g <- update_graph_modules(.usage_layout_graph(), c(A = "small", B = "large"),
                            levels = c("small", "large"))
  out <- ggNetView(g, layout = "bipartite_gephi_layout", layout_module = "order",
                   return_layout = TRUE)
  points <- out$layout_data$graph_ly_final
  expect_true(max(points$x[points$Modularity == "small"]) < 0)
  expect_true(min(points$x[points$Modularity == "large"]) > 0)

  p <- ggNetView_multi_link(graph_obj_list = list(one = g), comparisons = FALSE,
                            layout = "bipartite_gephi_layout", layout_module = "order")$p
  points <- .usage_layout_points(p)
  expect_lt(max(points$x[points$Modularity == "small"]),
            min(points$x[points$Modularity == "large"]))
})

test_that("ordered group coordinates stay aligned when graph rows are interleaved", {
  g <- order_graph(.usage_layout_graph(c(2L, 4L, 6L)), c("A", "B", "C"))
  g <- tidygraph::arrange(g, name)
  for (layout in c("tripartite_gephi_layout", "tripartite_equal_gephi_layout",
                   "consensus_module_equal_gephi", "circular_modules_gephi_layout")) {
    slots <- get(paste0("create_layout_", layout), envir = asNamespace("ggNetView"))(
      g, anchor_dist = 20, scale = FALSE)
    out <- ggNetView(g, layout = layout, layout_module = "order",
                     anchor_dist = 20, scale = FALSE, return_layout = TRUE)
    points <- out$layout_data$graph_ly_final
    expect_identical(as.character(points$Modularity), rep(c("A", "B", "C"), c(2, 4, 6)))
    for (mod in c("A", "B", "C")) {
      expect_equal(points$x[points$Modularity == mod], slots$x[slots$group == mod])
      expect_equal(points$y[points$Modularity == mod], slots$y[slots$group == mod])
    }
  }
})

test_that("WGCNA keeps its size-based node to disc assignment", {
  g <- .usage_layout_graph()
  coords <- function(graph) {
    out <- ggNetView(graph, layout = "WGCNA", layout_module = "order", seed = 7,
                     return_layout = TRUE)
    out$layout_data$graph_ly_final[c("name", "x", "y")]
  }
  expect_equal(coords(g), coords(order_graph(g, c("A", "B"))))
})

test_that("multi-link seeds stochastic layouts locally and restores the caller RNG", {
  g <- .usage_layout_graph()
  coords <- function(seed) {
    p <- ggNetView_multi_link(graph_obj_list = list(one = g), comparisons = FALSE,
                              layout = "fr", node_jitter = TRUE, seed = seed)$p
    .usage_layout_points(p)[c("name", "x", "y")]
  }
  set.seed(1)
  before <- .Random.seed
  first <- coords(123)
  expect_identical(.Random.seed, before)
  set.seed(2)
  expect_identical(coords(123), first)
  set.seed(1)
  expect_false(identical(coords(456), first))
})
