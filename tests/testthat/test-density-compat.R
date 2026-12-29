test_that("density uses the network's grouping and text settings unless overridden", {
  g <- tidygraph::mutate(make_test_wgcna_graph(), type = as.integer(name) %% 2,
                         freq = dplyr::row_number())
  for (layout in c("pack", "multipartite_linear", "circular_modules_centered", "core_periphery")) {
    net <- ggNetView(g, layout, group_by = "type", node_label = "top2",
                     node_label_size = "freq", node_label_size_range = c(3, 8),
                     node_label_family = "mono", node_label_check_overlap = FALSE,
                     return_layout = TRUE)
    original <- ggplot2::ggplot_build(net$plot)$data[[3]]
    for (input in list(net, net$layout_data)) {
      p <- ggnetview_density(input, grid_size = 24)
      expect_length(p$layers, 2)
      expect_false(p$layers[[2]]$geom_params$check_overlap)
      text <- ggplot2::ggplot_build(p)$data[[2]]
      cols <- c("label", "x", "y", "family", "size")
      expect_equal(text[cols], original[cols])
      off <- ggnetview_density(input, node_label = NULL, grid_size = 24)
      expect_length(off$layers, 1)
      changed <- ggnetview_density(input, node_label = "top1", node_label_size = 4,
                                   node_label_family = "serif", grid_size = 24)
      text <- ggplot2::ggplot_build(changed)$data[[2]]
      expect_equal(nrow(text), 2L)
      expect_true(all(text$size == 4 & text$family == "serif"))
      expect_false(changed$layers[[2]]$geom_params$check_overlap)
    }
  }
})

test_that("legacy arguments use the ggNetView registry and keep color separate from colors", {
  rlang::local_options(lifecycle_verbosity = "warning", warnPartialMatchArgs = TRUE)
  g <- tidygraph::mutate(make_test_wgcna_graph(), type = factor(as.integer(name) %% 2))
  deprecated <- character()
  p <- withCallingHandlers(
    ggnetview_density(g, "multipartite_linear", group.by = "type",
                      pointlabel = "top1", pointlabelsize = 4, color.by = "type",
                      color = c("red", "blue"), grid_size = 24),
    lifecycle_warning_deprecated = function(w) {
      deprecated <<- c(deprecated, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_length(deprecated, 5L)
  expect_equal(p$scales$get_scales("fill")$palette(0), "#1020D2")
  layers <- ggplot2::ggplot_build(p)$data
  expect_setequal(layers[[2]]$colour, c("red", "blue"))
  expect_equal(layers[[3]]$size, c(4, 4))

  rlang::local_options(lifecycle_verbosity = "quiet")
  net <- ggNetView(g, "core_periphery", return_layout = TRUE)
  p <- ggnetview_density(net, group.by = "Modularity", group_by = "type",
                         pointlabel = "ALL", node_label = "top1",
                         pointlabelsize = 10, node_label_size = 3, grid_size = 24)
  expect_equal(ggplot2::ggplot_build(p)$data[[2]]$size, c(3, 3))
  palette <- ggnetview_density(net, color = "purple", colors = c("navy", "white"),
                               grid_size = 24)
  expect_length(palette$layers, 1L)
  expect_equal(palette$scales$get_scales("fill")$palette(0), "#000080")
})

test_that("explicit network layers use the density coordinates for graph and saved inputs", {
  g <- make_test_wgcna_graph()
  net <- ggNetView(g, "core_periphery", return_layout = TRUE)
  plain <- ggnetview_density(net, grid_size = 24, return_layout = TRUE)
  expect_length(plain$plot$layers, 1)
  for (input in list(g, net, net$layout_data)) {
    result <- ggnetview_density(
      input, layout = if (inherits(input, "tbl_graph")) "core_periphery",
      grid_size = 24, node_fill = "Degree", node_size = 3, node_alpha = .7,
      edge_curve = TRUE, edge_color = "navy", edge_width = .8, edge_alpha = .3,
      module_outline = TRUE, module_label = TRUE, module_label_layout = "above",
      network_outline = TRUE, node_label = "top1", return_layout = TRUE)
    expect_identical(result$density_data, plain$density_data)
    expect_identical(result$layout_data$graph_ly_final, net$layout_data$graph_ly_final)
    p <- result$plot
    expect_no_warning(ggplot2::ggplotGrob(p))
    visible <- !vapply(p$layers, function(layer) inherits(layer$geom, "GeomBlank"), logical(1))
    layers <- p$layers[visible]
    types <- c("GeomRaster", "GeomMarkCircle", "GeomCurve", "GeomPoint",
               "GeomPolygon", "GeomLabel", "GeomText")
    expect_length(layers, length(types))
    for (i in seq_along(types)) expect_true(inherits(layers[[i]]$geom, types[i]))
    data <- ggplot2::ggplot_build(p)$data[visible]
    edge_colour <- grep("^colour", names(data[[3]]), value = TRUE)
    expect_equal(unique(data[[3]][[edge_colour]]), "navy")
    expect_equal(unique(data[[3]]$linewidth), .8)
    expect_true(all(data[[4]]$size == 3 & data[[4]]$alpha == .7))
    expect_equal(data[[4]]$x, net$layout_data$ggplot_data[[1]]$x)
  }
  no_edges <- ggnetview_density(net, grid_size = 24, show_edges = FALSE, edge_alpha = .6)
  expect_length(no_edges$layers, 1)
  only_edges <- ggnetview_density(net, grid_size = 24, show_edges = TRUE)
  expect_length(only_edges$layers, 2)
  expect_s3_class(only_edges$layers[[2]]$geom, "GeomSegment")
  expect_no_warning(ggplot2::ggplotGrob(only_edges))
})

test_that("density draws only enabled mappings and outlines", {
  net <- ggNetView(make_test_wgcna_graph(), "core_periphery", return_layout = TRUE)
  p <- ggnetview_density(net, grid_size = 24, edge_width_range = c(1, 3),
                         edge_curvature = .2, module_label_layout = "above",
                         module_outline_alpha = .1, network_outline = FALSE)
  expect_length(p$layers, 1L)
  fills <- c("red", "blue", "orange", "grey")
  p <- ggnetview_density(net, grid_size = 24, node_fill_values = fills)
  expect_length(p$layers, 2L)
  points <- ggplot2::ggplot_build(p)$data[[2]]
  key <- grep("^fill", names(points), value = TRUE)
  expect_setequal(points[[key]], fills)
  p <- ggnetview_density(net, grid_size = 24, network_outline = TRUE,
                         module_label = TRUE, module_label_layout = "above")
  expect_false(any(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1))))
  expect_no_warning(ggplot2::ggplotGrob(p))
  # Module titles should not create a second guide with raster glyphs.
  p <- ggnetview_density(net, grid_size = 24, node_size = 2, node_fill = "Modularity",
                         module_label = TRUE, module_label_layout = "above")
  guides <- Filter(function(g) identical(g$name, "guide-box"), ggplot2::ggplotGrob(p)$grobs)
  expect_equal(sum(guides[[1]]$layout$name == "guides"), 2L)
})
