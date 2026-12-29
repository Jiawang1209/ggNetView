.position_graph <- function() {
  g <- make_test_wgcna_graph()
  tidygraph::mutate(g, score = c(20, 40, rep(5, 8), 12:23, 0:2),
                    priority = rev(seq_len(25)), equal = 7,
                    custom = factor(rep(letters[1:6], length.out = 25),
                                    levels = c("d", "c", "a", "b", "f", "e", "unused")))
}

.position_out <- function(g, layout, ...) {
  ggNetView(g, layout, return_layout = TRUE, ...)$layout_data$graph_ly_final
}

test_that("linear columns preserve groups, user order and vertex correspondence", {
  g <- .position_graph()
  d <- .position_out(g, "multipartite_linear", group_by = "custom",
                     node_order = "priority", anchor_dist = 4, r = 2)
  expect_identical(d$name, igraph::V(g)$name)
  by_column <- split(d, d$custom, drop = TRUE)
  expect_length(by_column, 6)
  expect_equal(unname(vapply(by_column, function(x) unique(x$x), 0)), seq(-10, 10, 4))
  for (col in by_column) {
    expect_true(all(diff(col$priority[order(-col$y)]) > 0))
    expect_equal(range(col$y), c(-4, 4))
  }
  raw <- .position_out(g, "multipartite_linear", scale = FALSE, r = 2)
  for (col in split(raw, raw$Modularity)) expect_equal(diff(col$y), rep(-2, nrow(col)-1))
  h <- tidygraph::mutate(g, single = ifelse(name == "1", "B", "A"))
  d <- .position_out(h, "multipartite_linear", group_by = "single")
  expect_equal(d$y[d$name == "1"], 0)
  expect_equal(length(unique(d$x)), 2)
})

test_that("core scores decrease outwards, ties share a radius without collapsing", {
  g <- .position_graph()
  for (metric in c("Degree", "Strength", "score", "equal")) {
    d <- .position_out(g, "core_periphery", core_by = metric)
    r <- sqrt(d$x^2 + d$y^2)
    expect_true(all(diff(r[order(-d[[metric]])]) >= -1e-10))
    expect_true(all(vapply(split(r, d[[metric]]), function(v) diff(range(v)) < 1e-10, TRUE)))
    expect_gt(min(stats::dist(d[c("x", "y")])), 1e-8)
    expect_identical(d$Modularity, igraph::V(g)$Modularity)
  }
  d <- .position_out(g, "core_periphery", core_by = "score")
  expect_equal(d$x[which.max(d$score)], 0, tolerance = 1e-10)
  expect_equal(d$y[which.max(d$score)], 0, tolerance = 1e-10)
  expect_equal(d, .position_out(g, "core_periphery", core_by = "score", layout_module = "adjacent"))
  expect_equal(.position_out(g, "core_periphery"), .position_out(g, "core_periphery", core_by = "Degree"))
  expect_error(ggNetView(g, "core_periphery", core_by = "name"), "core_by")
  expect_error(ggNetView(tidygraph::mutate(g, score = NA_real_), "core_periphery",
                         core_by = "score"), "core_by")
})

test_that("layout selectors are explicit and columns must exist", {
  g <- .position_graph()
  expect_error(ggNetView(g, "gephi", center_module = "M2"), "center_module")
  expect_error(ggNetView(g, "pack", core_by = "score"), "core_by")
  expect_error(ggNetView(g, "multirings", node_order = "name"), "node_order")
  expect_error(ggNetView(g, "multipartite_linear", node_order = "miss"), "node_order")
  expect_error(ggNetView(g, "multipartite_linear", group_by = "miss"), "group_by")
  expect_error(ggNetView(g, "core_periphery", group_by = "pie"), "pie")
})

test_that("positioned layouts keep original node and edge IDs through controls", {
  g <- .position_graph()
  for (ly in c("multipartite_linear", "core_periphery", "circular_modules_centered")) {
    a <- .position_out(g, ly)
    b <- .position_out(g, ly, orientation = "right")
    expect_equal(b$x, a$y, tolerance = 1e-9, info = ly)
    expect_equal(b$y, -a$x, tolerance = 1e-9, info = ly)
    out <- ggNetView(g, ly, node_jitter = TRUE, module_strength = .3, shrink = .82,
                     prevent_overlap = TRUE, overlap_span_mm = 190, hide_others = TRUE,
                     edge_curve = TRUE, return_layout = TRUE)
    xy <- out$layout_data$graph_ly_final
    edges <- out$layout_data$ggplot_data$ggplot_edge_df
    expect_identical(xy$name, a$name[a$Modularity != "Others"])
    expect_equal(edges$from_x, xy$x[match(edges$from_id, xy$name)])
    expect_equal(edges$to_y, xy$y[match(edges$to_id, xy$name)])
    expect_no_error(ggplot2::ggplot_build(out$plot))
    p <- ggNetView_multi_link(graph_obj_list = list(one = g), comparisons = FALSE,
                             layout = ly, module_outline = FALSE)$p
    expect_no_error(ggplot2::ggplot_build(p))
  }
})

test_that("mapped node text and local titles respect size ranges and module order", {
  g <- .position_graph()
  out <- ggNetView(g, "circular_modules_centered", center_module = "M2",
    node_label = "ALL", node_label_size = "score", node_label_size_range = c(2, 5),
    node_label_check_overlap = TRUE, module_label = "#", module_label_layout = "above",
    module_outline = TRUE, return_layout = TRUE)
  b <- ggplot2::ggplot_build(out$plot)$data
  labels <- Filter(function(x) "label" %in% names(x), b)
  expect_length(labels, 2)
  expect_setequal(labels[[1]]$label, paste0("#M", 1:3))
  expect_equal(range(labels[[2]]$size), c(2, 5))
  expect_equal(labels[[2]]$size, sort(labels[[2]]$size, decreasing = TRUE))
  expect_identical(as.character(labels[[2]]$label[1]), "2")
  expect_error(ggNetView(g, "gephi", node_label = "ALL", node_label_size = "bad"),
               "node_label_size")
})

test_that("rescaling preserves the specified origin in radial layouts", {
  g <- .position_graph()
  core <- .position_out(g, "core_periphery", core_by = "score", scale_radius = 6)
  radii <- sqrt(core$x^2 + core$y^2)
  expect_equal(radii[which.max(core$score)], 0, tolerance = 1e-10)
  expect_true(all(diff(radii[order(-core$score)]) >= -1e-10))
  ring <- .position_out(g, "circular_modules_centered", center_module = "M2", scale_radius = 6)
  expect_equal(mean(ring$x[ring$Modularity == "M2"]), 0, tolerance = 1e-10)
  expect_equal(mean(ring$y[ring$Modularity == "M2"]), 0, tolerance = 1e-10)
})

test_that("linear columns have visible boundaries even for small or rotated groups", {
  g <- .position_graph()
  for (method in c("spline", "mascarade", "kde")) {
    p <- ggNetView(g, "multipartite_linear", group_by = "custom", angle = 35,
                   module_outline = TRUE, module_outline_method = method,
                   module_label = "#", module_label_layout = "above", prevent_overlap = TRUE)
    mask <- Filter(function(l) inherits(l$geom, "GeomPolygon"), p$layers)[[1]]$data
    expect_setequal(as.character(unique(mask$cluster)), letters[1:6])
    expect_no_warning(ggplot2::ggplotGrob(p))
  }
})

test_that("node text inherits the ggplot theme until a family is requested", {
  g <- .position_graph()
  family <- function(...) {
    p <- ggNetView(g, "pack", node_label = "ALL", ...) +
      ggplot2::theme_bw(base_family = "monospace")
    unique(ggplot2::ggplot_build(p)$data[[3L]]$family)
  }
  expect_equal(family(), "monospace")
  expect_equal(family(node_label_family = "serif"), "serif")
})

test_that("saved density coordinates support labels without a degree column", {
  d <- data.frame(name = c("x", "y"), x = 1:2, y = 3:4)
  p <- ggnetview_density(list(graph_ly_final = d), node_label = "ALL", grid_size = 12)
  expect_identical(ggplot2::ggplot_build(p)$data[[2]]$label, d$name)
})

test_that("column spacing respects sort order under compression and rotation", {
  g <- .position_graph()
  for (angle in c(0, 45, 90)) {
    d <- .position_out(g, "multipartite_linear", group_by = "custom",
      node_order = "priority", angle = angle, shrink = .15, node_size = 3,
      node_stroke = 0, overlap_padding = 0, prevent_overlap = TRUE, overlap_span_mm = 100)
    ref <- .position_out(g, "multipartite_linear", group_by = "custom",
                         node_order = "priority", angle = angle, shrink = .15)
    xy <- as.matrix(d[c("x", "y")])
    span <- max(diff(range(ref$x)), diff(range(ref$y)))
    expect_gte(min(stats::dist(xy)), span * .03 - 1e-10)
    for (i in split(seq_len(nrow(d)), d$custom, drop = TRUE)) {
      v <- i[order(d$priority[i])]
      axis <- as.numeric(ref[v[1], c("x", "y")] - ref[v[2], c("x", "y")])
      expect_true(all(diff(as.vector(xy[v, ] %*% axis)) < 0))
      cross <- xy[v, ] %*% c(-axis[2], axis[1])
      expect_lt(diff(range(cross)), 1e-9)
    }
  }
})

test_that("automatic column spacing reserves room before the panel is drawn", {
  g <- .position_graph()
  p <- ggNetView(g, "multipartite_linear", node_order = "priority",
                 shrink = .2, module_strength = .5, prevent_overlap = TRUE,
                 node_size_range = c(1, 4), module_outline = TRUE,
                 module_label = "#", module_label_layout = "above")
  b <- ggplot2::ggplot_build(p)
  ref <- .position_out(g, "multipartite_linear")
  expect_gte(diff(b$layout$panel_params[[1L]]$y.range), diff(range(ref$y)))
  grDevices::pdf(NULL, width = 9, height = 8)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(print(p))
})

test_that("above is a public choice and does not turn on the network circle", {
  choices <- eval(formals(ggNetView)$module_label_layout)
  expect_identical(choices, c("two_column", "two_column_follow", "label_circle", "above"))
  expect_identical(formals(ggNetView)$network_outline, FALSE)
  g <- .position_graph()
  has_layer <- function(p, cls) any(vapply(p$layers, function(l) inherits(l$geom, cls), logical(1)))
  for (layout in c("multipartite_linear", "circular_modules_centered", "core_periphery")) {
    p <- ggNetView(g, layout, module_label = TRUE, module_label_layout = "above",
                   network_outline = FALSE)
    expect_true(has_layer(p, "GeomLabel"))
    expect_equal(p$layers[[length(p$layers)]]$aes_params$size, 4)
    expect_false(has_layer(p, "GeomMarkCircle"))
    expect_identical(p$coordinates$clip, "off")
    expect_no_warning(ggplot2::ggplotGrob(p))
  }
  quiet <- ggNetView(g, "pack", module_label_layout = "above", network_outline = FALSE)
  expect_false(has_layer(quiet, "GeomLabel"))
  expect_identical(quiet$coordinates$clip, "on")
  titled <- ggNetView(g, "pack", module_label = TRUE, module_label_layout = "above",
                      network_outline = TRUE, module_label_size = 6)
  expect_true(has_layer(titled, "GeomMarkCircle"))
  expect_true(has_layer(titled, "GeomLabel"))
  expect_equal(titled$layers[[length(titled$layers)]]$aes_params$size, 6)
  # Existing wrappers can still forward the full vector of original choices.
  old <- ggNetView(g, "pack", module_label = TRUE, module_label_layout = choices[1:3])
  default <- ggNetView(g, "pack", module_label = TRUE)
  expect_identical(ggplot2::ggplot_build(old)$data, ggplot2::ggplot_build(default)$data)
})
