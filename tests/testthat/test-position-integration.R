test_that("Others belongs to the chosen grouping, before and after layout", {
  g <- tidygraph::mutate(make_test_wgcna_graph(),
    part = ifelse(name %in% c("1", "2"), "Others", ifelse(as.integer(name) < 11, "X", "Y")))
  all_others <- tidygraph::mutate(g, part = "Others")
  for (ly in c("multipartite_linear", "core_periphery", "circular_modules_centered")) {
    run <- function(graph, ...) {
      ggNetView(graph, ly, group_by = "part", return_layout = TRUE, ...)$layout_data
    }
    full <- run(g)$graph_ly_final
    hidden <- run(g, hide_others = TRUE)
    dropped <- run(g, drop_others = TRUE)
    keep <- full$part != "Others"
    expect_equal(hidden$graph_ly_final$x, full$x[keep])
    expect_equal(hidden$graph_ly_final$y, full$y[keep])
    for (out in list(hidden, dropped)) {
      expect_identical(out$graph_ly_final$name, full$name[keep])
      expect_identical(igraph::V(out$graph_obj)$name, full$name[keep])
      e <- out$ggplot_data$ggplot_edge_df
      expect_true(all(c(e$from_id, e$to_id) %in% full$name[keep]))
    }
    expect_error(run(all_others, hide_others = TRUE), "hide_others")
    expect_error(run(all_others, drop_others = TRUE), "drop_others")
    p <- ggNetView_multi_link(graph_obj_list = list(one = g), layout = ly, group_by = "part",
                              comparisons = FALSE, drop_others = TRUE)$p
    point <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)[[1]]
    expect_setequal(point$data$name, full$name[keep])
  }
})

test_that("the full network circle fits even for tall or wide columns", {
  g <- tidygraph::mutate(make_test_wgcna_graph(), part = as.integer(name) %% 2)
  for (rotation in c("up", "right")) {
    p <- ggNetView(g, "multipartite_linear", group_by = "part", anchor_dist = 1,
                   orientation = rotation, network_outline = TRUE)
    panel <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
    expect_gt(min(diff(panel$x.range), diff(panel$y.range)), 12)
    expect_identical(p$coordinates$clip, "off")
  }
})

test_that("a saved density follows the most recent automatic separation", {
  g <- make_test_wgcna_graph()
  net <- ggNetView(g, "multipartite_linear", shrink = .08, prevent_overlap = TRUE,
                   node_size = 3, return_layout = TRUE)
  original <- net$layout_data$graph_ly_final
  render <- function(side) {
    grDevices::pdf(NULL, width = side, height = side)
    on.exit(grDevices::dev.off())
    print(net$plot)
    saved <- ggnetview_density(net, grid_size = 24, return_layout = TRUE)
    bare <- ggnetview_density(net$layout_data, grid_size = 24, return_layout = TRUE)
    expect_identical(saved$density_data, bare$density_data)
    expect_identical(net$layout_data$graph_ly_final, original)
    d <- saved$layout_data$graph_ly_final
    expect_false(isTRUE(all.equal(d$y, original$y)))
    e <- saved$layout_data$ggplot_data$ggplot_edge_df
    expect_equal(e$from_y, d$y[match(e$from_id, d$name)])
    expect_equal(e$to_y, d$y[match(e$to_id, d$name)])
    expect_equal(saved$layout_data$module_centroids$y,
                 as.numeric(tapply(d$y, d$Modularity, mean)[1:3]))
    d$y
  }
  first <- render(6)
  second <- render(10)
  expect_false(isTRUE(all.equal(first, second)))
  fixed <- ggnetview_density(net, overlap_span_mm = 145, grid_size = 24, return_layout = TRUE)
  reference <- ggNetView(g, "multipartite_linear", shrink = .08, prevent_overlap = TRUE,
                         overlap_span_mm = 145, node_size = 3, return_layout = TRUE)
  expect_equal(fixed$layout_data$graph_ly_final, reference$layout_data$graph_ly_final)
})

test_that("fixed separation precedes scaling and hiding on both density paths", {
  g <- make_test_wgcna_graph()
  for (ly in c("multipartite_linear", "circular_modules_centered", "core_periphery", "WGCNA")) {
    net <- function(...) ggNetView(g, ly, shrink = .2, module_strength = .5,
       node_size = "Degree", hide_others = TRUE, scale_radius = 12,
       prevent_overlap = TRUE, return_layout = TRUE, ...)
    a <- ggnetview_density(net(), overlap_span_mm = 120, grid_size = 16, return_layout = TRUE)
    b <- ggnetview_density(net(overlap_span_mm = 120), grid_size = 16, return_layout = TRUE)
    expect_identical(a$layout_data$graph_ly_final, b$layout_data$graph_ly_final, info = ly)
    expect_identical(a$density_data, b$density_data, info = ly)
  }
})

test_that("matched multi-link networks use the visual grouping for their boundaries", {
  g <- tidygraph::mutate(make_test_wgcna_graph(),
    part = ifelse(name %in% c("1", "2"), "Others", ifelse(as.integer(name) < 11, "X", "Y")))
  p <- ggNetView_multi_link(graph_obj_list = list(A = g, B = g),
                            layout = "multipartite_linear", group_by = "part",
                            module_outline = "circle", link_level = "Module")$p
  outlines <- Filter(function(l) inherits(l$geom, "GeomMarkCircle"), p$layers)
  expect_length(outlines, 2L)
  for (l in outlines) expect_setequal(l$data$name, as.character(3:25))
})

test_that("a visible Others-only network has no empty module scales or labels", {
  g <- tidygraph::mutate(make_test_wgcna_graph(), part = factor("Others"))
  for (ly in c("multipartite_linear", "circular_modules_centered", "core_periphery")) {
    for (label in c("above", "two_column")) {
      p <- ggNetView(g, ly, group_by = "part", node_fill = "part",
                     module_outline = TRUE, module_label = TRUE,
                     module_label_layout = label, network_outline = TRUE)
      expect_no_warning(ggplot2::ggplotGrob(p))
      geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1))
      expect_true(all(c("GeomPoint", "GeomMarkCircle") %in% geoms))
      expect_false(any(c("GeomPolygon", "GeomLabel", "GeomTextRepel") %in% geoms))
    }
  }
})
