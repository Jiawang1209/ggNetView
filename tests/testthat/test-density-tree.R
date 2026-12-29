test_that("tree density draws only requested overlays at the original positions", {
  branches <- data.frame(from = c("All", "All", "M1", "M1", "M2", "M2"),
                         to = c("M1", "M2", "a", "b", "c", "d"))
  tree <- tidygraph::as_tbl_graph(branches, directed = TRUE)
  net <- ggNetView(tree, layout = "dendrogram", return_layout = TRUE)
  d <- net$layout_data$graph_ly_final
  surface <- ggnetview_density(net, grid_size = 20, return_layout = TRUE)
  expect_length(surface$plot$layers, 1L)
  for (x in list(net, net$layout_data, tree)) {
    draw <- function(...) ggnetview_density(
      x, layout = if (inherits(x, "tbl_graph")) "dendrogram",
      grid_size = 20, return_layout = TRUE, ...)
    edge <- draw(show_edges = TRUE)
    expect_identical(edge$density_data, surface$density_data)
    expect_identical(edge$layout_data$graph_ly_final, d)
    expect_length(edge$plot$layers, 2L)
    expect_s3_class(edge$plot$layers[[2L]]$geom, "GeomSegment")
    links <- ggplot2::ggplot_build(edge$plot)$data[[2L]]
    expect_equal(links$x, d$x[match(branches$from, d$name)])
    expect_equal(links$yend, d$y[match(branches$to, d$name)])
    expect_no_warning(ggplot2::ggplotGrob(edge$plot))

    nodes <- draw(node_size = 2, show_edges = FALSE)
    expect_length(nodes$plot$layers, 2L)
    expect_no_warning(ggplot2::ggplotGrob(nodes$plot))
    dots <- ggplot2::ggplot_build(nodes$plot)$data[[2L]]
    expect_equal(dots$x, d$x)
    expect_equal(dots$y, d$y)
    expect_true(all(dots$size == 2))
  }
  expect_false("Modularity" %in% names(net$layout_data$graph_ly_final))
})

test_that("tree density uses actual degree and tree types for missing annotations", {
  branches <- data.frame(from = c("root", "root", "a", "a", "b"),
                         to = c("a", "b", "c", "d", "e"))
  tree <- tidygraph::as_tbl_graph(branches, directed = TRUE) %>%
    tidygraph::mutate(type = ifelse(name %in% c("a", "c", "d"), "left", "right"),
                      node_size = 1)
  net <- ggNetView(tree, "dendrogram", return_layout = TRUE)
  p <- ggnetview_density(net, grid_size = 20, weight = "Degree", node_label = "top1",
                         node_size = "Degree", module_label = TRUE,
                         module_label_layout = "above")
  expect_no_warning(ggplot2::ggplotGrob(p))
  layers <- ggplot2::ggplot_build(p)$data
  expect_equal(length(unique(layers[[2L]]$size)), 3L)
  expect_setequal(layers[[3L]]$label, c("Modularityleft", "Modularityright"))
  expect_length(layers[[4L]]$label, 2L)
  expect_true("a" %in% layers[[4L]]$label)
})

test_that("tree density follows the rendered separation without moving the saved tree", {
  edges <- data.frame(from = rep(c("root", "a", "b"), c(2, 15, 15)),
                      to = c("a", "b", paste0("v", 1:30)))
  tree <- tidygraph::as_tbl_graph(edges, directed = TRUE)
  make_tree <- function(...) ggNetView(
    tree, "dendrogram", prevent_overlap = TRUE, return_layout = TRUE,
    module_strength = .65, shrink = .5, ...
  )
  net <- make_tree()
  original <- net$layout_data$graph_ly_final
  render <- function() {
    grDevices::pdf(NULL, width = 10, height = 10)
    on.exit(grDevices::dev.off())
    print(net$plot)
  }
  render()
  map <- ggnetview_density(net, grid_size = 24, show_edges = TRUE, return_layout = TRUE)
  d <- map$layout_data$graph_ly_final
  expect_false(isTRUE(all.equal(d$x, original$x)))
  expect_identical(net$layout_data$graph_ly_final, original)
  endpoints <- ggplot2::ggplot_build(map$plot)$data[[2L]]
  expect_equal(endpoints$xend, d$x[match(edges$to, d$name)])
  fixed <- ggnetview_density(net$layout_data, grid_size = 24, overlap_span_mm = 145,
                             return_layout = TRUE)
  expect_equal(fixed$layout_data$graph_ly_final,
               make_tree(overlap_span_mm = 145)$layout_data$graph_ly_final)
})
