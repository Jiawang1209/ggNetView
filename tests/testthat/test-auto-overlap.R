# Measure grid grobs rather than ggplot_build() coordinates, since the
# latter are deliberately independent of the destination device.
.auto_panel <- function(plot) {
  gt <- ggplot2::ggplotGrob(plot)
  panel <- gt$grobs[[which(gt$layout$name == "panel")]]
  Filter(function(x) inherits(x, "ggnv_layer"), panel$children)
}

.auto_draw <- function(layers, width, height = width) {
  grid::pushViewport(grid::viewport(width = grid::unit(width, "mm"),
                                    height = grid::unit(height, "mm")))
  on.exit(grid::popViewport())
  lapply(layers, function(x) grid::makeContent(x)$children[[1]])
}

test_that("redrawing one grob uses the viewport and keeps edges and labels attached", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  g <- make_test_wgcna_graph()
  for (ly in c("forceatlas2", "pack", "WGCNA")) {
    run <- function(...) ggNetView(
      g, ly, layout_module = "order", module_strength = .5, shrink = .08,
      node_jitter = TRUE, node_jitter_sd = .005, node_stroke = .4,
      node_label = "all", node_size_range = c(1, 3), return_layout = TRUE, ...
    )
    original <- run()
    out <- run(prevent_overlap = TRUE, overlap_padding = .3)
    expect_identical(out$layout_data$graph_ly_final, original$layout_data$graph_ly_final)
    expect_length(.auto_panel(original$plot), 0)
    expect_length(.auto_panel(run(prevent_overlap = TRUE, overlap_span_mm = 180)$plot), 0)
    # A user-supplied scale after ggNetView() must change the radii too.
    p <- suppressMessages(out$plot + ggplot2::scale_size(range = c(3, 6)))
    layers <- .auto_panel(p)
    kinds <- vapply(layers, function(x) x$spec$kind, character(1))
    pi <- which(kinds == "points")
    ei <- which(kinds == "edge")
    ti <- which(kinds == "node")
    dots <- layers[[pi]]$data
    edges <- out$layout_data$ggplot_data$ggplot_edge_df
    nodes <- out$layout_data$ggplot_data$ggplot_node_df
    radius <- (dots$size + dots$stroke) / 2
    measure <- function(mm) {
      drawn <- .auto_draw(layers, mm, mm * .8)
      pt <- drawn[[pi]]
      line <- drawn[[ei]]
      labels <- drawn[[ti]]
      x <- as.numeric(pt$x)
      y <- as.numeric(pt$y)
      expect_equal(as.numeric(line$x0), x[match(edges$from_id, nodes$name)])
      expect_equal(as.numeric(line$y1), y[match(edges$to_id, nodes$name)])
      expect_equal(as.numeric(labels$x), x)
      expect_equal(as.numeric(labels$y), y)
      gap <- as.matrix(dist(cbind(x * mm, y * mm * .8))) - outer(radius, radius, "+")
      expect_gte(min(gap[lower.tri(gap)]), .3 - 1e-5)
      cbind(x, y)
    }
    small <- measure(80)
    large <- measure(180)
    expect_false(isTRUE(all.equal(small, large)))
    expect_identical(measure(80), small)
    expect_identical(layers[[pi]]$data, dots)
  }
})

test_that("automatic redraw handles outlines, group leaders and shared network links", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  g <- make_test_wgcna_graph()
  plot <- ggNetView(g, "pack", layout_module = "order", module_strength = .5,
                    shrink = .12, module_outline = TRUE, module_label = TRUE,
                    module_label_layout = "two_column_follow", prevent_overlap = TRUE)
  layers <- .auto_panel(plot)
  .auto_draw(layers, 140)
  state <- layers[[1]]$state
  net <- state$positions$network
  for (layer in layers) {
    spec <- layer$spec
    moved <- .ggnv_panel_data(layer$data, spec, state$positions)
    if (spec$kind == "centres") {
      for (j in seq_along(spec$ids)) {
        rows <- net$nodes$Modularity == spec$ids[j]
        expect_equal(moved$x[j], mean(net$xy[rows, 1]))
        expect_equal(moved$y[j], mean(net$xy[rows, 2]))
      }
    }
    if (spec$kind == "mask") {
      expect_gt(nrow(moved), 0)
      expect_false(isTRUE(all.equal(layer$data$x, moved$x)))
    }
  }
  for (curve in c(FALSE, TRUE)) {
    p <- suppressMessages(ggNetView_multi_link(
      graph_obj_list = list(A = g, B = g), layout = "pack",
      link_level = "node", link_curve = curve, link_curve_mode = "cross",
      anchor_dist = 1.5, node_size_range = c(1, 3), prevent_overlap = TRUE,
      shrink = .25, module_strength = .5
    )$p)
    layers <- .auto_panel(p)
    .auto_draw(layers, 220)
    layer <- Filter(function(z) z$spec$kind == "link", layers)[[1]]
    pos <- layer$state$positions
    d <- .ggnv_panel_data(layer$data, layer$spec, pos)
    a <- pos[[layer$spec$a]]
    b <- pos[[layer$spec$b]]
    x <- if (curve) d$x[!duplicated(d$group)] else d$x
    y <- if (curve) d$y[!duplicated(d$group, fromLast = TRUE)] else d$yend
    expect_equal(x, unname(a$xy[match(layer$spec$source, a$nodes$name), 1]))
    expect_equal(y, unname(b$xy[match(layer$spec$target, b$nodes$name), 2]))
  }
})

test_that("automatic separation works on ggsave and warns on impossible sizes", {
  g <- make_test_wgcna_graph()
  p <- ggNetView(g, "pack", node_size = 5, prevent_overlap = TRUE) +
    ggplot2::theme(legend.position = "none") + ggplot2::labs(title = NULL)
  file <- tempfile(fileext = ".pdf")
  on.exit(unlink(file))
  save <- function(mm) ggplot2::ggsave(file, p, width = mm, height = mm, units = "mm")
  expect_no_warning(save(150))
  expect_warning(save(30), "overlap")
  expect_no_warning(save(100))
  expect_gt(file.size(file), 0)
})
