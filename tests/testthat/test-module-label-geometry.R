test_that("unrelated node attributes do not affect module label positions", {
  g <- make_test_wgcna_graph()
  extra <- tidygraph::mutate(g, mid = 1000, outer = 2000, radius = 3000)
  anchors <- function(graph, style) {
    p <- ggNetView(graph, layout = "WGCNA", module_label = "Group",
                   module_label_layout = style, seed = 19)
    text <- Filter(function(layer) inherits(layer$geom, "GeomTextRepel"), p$layers)
    d <- text[[1L]]$data
    d[, c(".label_text", "x", "y", "x_anchor", "y_anchor")]
  }
  for (style in c("two_column", "two_column_follow", "label_circle")) {
    expect_identical(anchors(extra, style), anchors(g, style), info = style)
  }
})
