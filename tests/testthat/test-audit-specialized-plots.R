test_that("GO builder output renders directly as its documented dendrogram", {
  g <- build_graph_from_enrichGO(data.frame(
    ONTOLOGY = c("BP", "BP", "CC"),
    ID = c("GO:1", "GO:2", "GO:3"), Count = c(5, 3, 2)))
  p <- ggNetView(g, layout = "dendrogram")
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  out <- ggNetView(g, layout = "dendrogram", return_layout = TRUE)
  expect_named(out, c("plot", "layout_data"))
  expect_named(out$layout_data,
               c("graph_ly_final", "graph_obj", "ggplot_data", "module_centroids"))
  expect_equal(nrow(out$layout_data$graph_ly_final), igraph::vcount(g))
})

test_that("named directed trees need no GO-specific attributes to render", {
  ig <- igraph::make_tree(31, children = 2, mode = "out")
  igraph::V(ig)$name <- paste0("node", seq_len(igraph::vcount(ig)))
  g <- build_graph_from_igraph(ig, module.method = "Walktrap")
  p <- ggNetView(g, layout = "dendrogram")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("pie builder uses only original numeric composition attributes", {
  nd <- data.frame(name = c("A", "B", "C"),
                   X = c(1, 2, 3), Y = c(3, 2, 1),
                   label = c("one", "two", "three"))
  g <- build_graph_from_pie(data.frame(from = c("A", "B", "C"),
                                     to = c("B", "C", "A")), nd)
  for (ly in c("fr", "circle")) {
    out <- ggNetView(g, layout = ly, group_by = "pie", return_layout = TRUE)
    expect_named(out, c("plot", "layout_data"))
    expect_no_error(ggplot2::ggplot_build(out$plot))
    expect_equal(out$layout_data$graph_ly_final$X, nd$X)
    expect_equal(out$layout_data$graph_ly_final$Y, nd$Y)
    expect_true(all(is.finite(out$layout_data$graph_ly_final$x)))
  }
})

test_that("pie palettes extend beyond four existing components", {
  nd <- data.frame(name = c("A", "B", "C"),
                   X = 1:3, Y = 2:4, Z = 3:5, U = 4:6, V = 5:7)
  g <- build_graph_from_pie(data.frame(from = c("A", "B"), to = c("B", "C")), nd)
  expect_no_error(ggplot2::ggplot_build(ggNetView(g, layout = "circle", group_by = "pie")))
})
