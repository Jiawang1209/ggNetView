usage_builder_matrix <- function() {
  set.seed(123)
  matrix(stats::rnorm(72), 6, dimnames = list(paste0(LETTERS[1:6], "1"), paste0("s", 1:12)))
}

test_that("double-matrix builders reject ambiguous IDs before combining unrelated edges", {
  x <- usage_builder_matrix()[1:2, ]
  y <- x[2:1, ] + matrix(seq_len(24) / 100, nrow = 2)
  rownames(y) <- rownames(x)
  ann <- data.frame(name = rownames(x), Modularity = c("M1", "M2"))
  expect_error(build_graph_from_double_mat(x, y), "feature.*A1.*B1.*prefix")
  expect_error(build_graph_from_double_mat_with_module(x, y, node_annotation = ann),
               "feature.*A1.*B1.*prefix")

  rownames(y) <- paste0("right_", rownames(y))
  ann <- rbind(ann, transform(ann, name = rownames(y)))
  expected <- stats::cor(t(x), t(y))
  for (builder in list(build_graph_from_double_mat, build_graph_from_double_mat_with_module)) {
    g <- suppressMessages(builder(x, y[, 12:1], node_annotation = ann))
    expect_setequal(igraph::V(g)$name, ann$name)
    edges <- igraph::as_data_frame(g)
    expect_equal(nrow(edges), 4L)
    left <- edges$from %in% rownames(x)
    pairs <- cbind(ifelse(left, edges$from, edges$to), ifelse(left, edges$to, edges$from))
    expect_equal(edges$correlation, expected[pairs], tolerance = 1e-12)
  }
})

test_that("named extra matrices retain every cross-block pair and its original IDs", {
  m <- usage_builder_matrix()
  x <- m[1:2, ]
  y <- m[3:4, ]
  z <- m[5:6, 12:1]
  positional <- suppressMessages(build_graph_from_multi_mat(x, y, z))
  named <- suppressMessages(build_graph_from_multi_mat(x, y, mat3 = z))
  expect_setequal(igraph::V(named)$name, rownames(m))
  edges <- igraph::as_data_frame(named)
  expect_equal(nrow(edges), 12L)
  expect_equal(edges, igraph::as_data_frame(positional))
  expect_equal(edges$correlation, stats::cor(t(m))[cbind(edges$from, edges$to)], tolerance = 1e-12)
})

test_that("sample names sum and ID are ordinary samples throughout matrix and group builders", {
  m <- usage_builder_matrix()
  expected <- stats::cor(t(m))
  args <- list(method = "cor", proc = "none", r.threshold = 0, p.threshold = 1)
  for (id in c("sum", "ID")) {
    colnames(m)[12] <- id
    args$mat <- m
    g <- suppressMessages(do.call(build_graph_from_mat, args))
    group_args <- c(args, list(layout = "circle",
      group_info = data.frame(Sample = colnames(m), Group = "all")))
    linked <- suppressMessages(do.call(ggNetView_multi_link, group_args))
    for (graph in list(g, linked$graph[[1]])) {
      edges <- igraph::as_data_frame(graph)
      expect_equal(nrow(edges), 15L)
      expect_equal(edges$correlation, expected[cbind(edges$from, edges$to)], tolerance = 1e-12)
    }
    p <- suppressMessages(do.call(ggNetView_multi, group_args))
    plotted <- p[[1]]$layers[[1]]$data
    expect_equal(nrow(plotted), 15L)
    expect_equal(plotted$correlation,
      expected[cbind(plotted$from_id, plotted$to_id)], tolerance = 1e-12)
  }
})

test_that("zero-row filtering retains original numeric feature IDs when row names are absent", {
  x <- usage_builder_matrix()
  rownames(x) <- NULL
  x[2, ] <- 0
  g <- suppressMessages(build_graph_from_mat(x, method = "cor", proc = "none",
    r.threshold = 0, p.threshold = 1))
  expect_setequal(igraph::V(g)$name, as.character(c(1, 3:6)))
})
