.premerge_pie_graph <- function(components) {
  ig <- igraph::make_ring(4)
  igraph::V(ig)$modularity3 <- rep("1", 4)
  igraph::V(ig)$Modularity <- factor(rep("1", 4))
  igraph::V(ig)$Degree <- igraph::degree(ig)
  igraph::V(ig)$name <- LETTERS[1:4]
  for (nm in names(components)) ig <- igraph::set_vertex_attr(ig, nm, value = components[[nm]])
  tidygraph::as_tbl_graph(ig)
}

for (nm in c("Strength", "Segree", "node_size", "modularity")) {
  test_that(paste("legacy pie component name", nm, "does not remove user data"), {
    components <- stats::setNames(list(c(1, 2, 3, 4), c(4, 3, 2, 1)), c(nm, "X"))
    g <- .premerge_pie_graph(components)
    p <- ggNetView(g, layout = "circle", group_by = "pie")
    built <- ggplot2::ggplot_build(p)
    expect_equal(sort(built$plot$scales$get_scales("fill")$get_limits()), sort(c(nm, "X")), info = nm)
    expect_equal(length(unique(built$data[[2]]$fill)), 2L, info = nm)
    single <- ggNetView(.premerge_pie_graph(components[1]), layout = "circle", group_by = "pie")
    expect_no_error(ggplot2::ggplot_build(single))
  })
}

test_that("logical pie compositions remain supported as zero-one values", {
  g <- .premerge_pie_graph(list(X = c(TRUE, FALSE, TRUE, FALSE), Y = c(FALSE, TRUE, FALSE, TRUE)))
  numeric <- .premerge_pie_graph(list(X = c(1, 0, 1, 0), Y = c(0, 1, 0, 1)))
  p <- ggNetView(g, layout = "circle", group_by = "pie")
  q <- ggNetView(numeric, layout = "circle", group_by = "pie")
  logical_data <- ggplot2::ggplot_build(p)$data[[2]]
  numeric_data <- ggplot2::ggplot_build(q)$data[[2]]
  expect_true(is.logical(logical_data$amount))
  cols <- c("x", "y", "group", "fill", "PANEL")
  expect_equal(logical_data[cols], numeric_data[cols])
})

test_that("pie dispatch compares parameter values without names or factor attributes", {
  g <- .premerge_pie_graph(list(X = 1:4, Y = 4:1))
  expected <- ggplot2::ggplot_build(ggNetView(g, layout = "circle", group_by = "pie"))$data
  for (group in list(c(group = "pie"), factor("pie"))) {
    p <- ggNetView(g, layout = "circle", group_by = group)
    expect_equal(ggplot2::ggplot_build(p)$data, expected)
  }
})

test_that("named scalar layouts keep dendrogram dispatch", {
  g <- build_graph_from_enrichGO(data.frame(ONTOLOGY = c("BP", "BP", "CC"),
    ID = c("GO:1", "GO:2", "GO:3"), Count = c(5, 3, 2)))
  g <- tidygraph::mutate(g, name = node, modularity3 = "1",
                        Modularity = factor("1"), Degree = tidygraph::centrality_degree())
  expected <- ggplot2::ggplot_build(ggNetView(g, layout = "dendrogram"))$data
  p <- ggNetView(g, layout = c(layout = "dendrogram"))
  expect_equal(ggplot2::ggplot_build(p)$data, expected)
})
