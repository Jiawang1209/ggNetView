# Two well-separated modules, each large enough for all three outline methods.
.outline_inputs <- function() {
  .ggnv_local_seed(42)
  m <- matrix(runif(32 * 24), 32, dimnames = list(paste0("N", 1:32), paste0("S", 1:24)))
  m[1:16, ] <- sweep(m[1:16, ], 2, 1:24, "+")
  m[17:32, ] <- sweep(m[17:32, ], 2, rep(1:4, 6) * 6, "+")
  list(mat = m, graph = suppressMessages(build_graph_from_mat(m, method = "cor")),
       env = data.frame(x = rnorm(24), y = rnorm(24), z = rnorm(24), row.names = colnames(m)))
}

.outline_polygon <- function(p) {
  i <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPolygon") &&
    !inherits(l$geom, "GeomMarkCircle"), logical(1)))
  expect_length(i, 1L)
  d <- ggplot2::ggplot_build(p)$data[[i]]
  expect_gt(nrow(d), 3L)
  d[c("x", "y", "group")]
}

.check_outline_methods <- function(panels) {
  draw <- function(...) lapply(suppressMessages(panels(...)), .outline_polygon)
  default <- draw()
  spline <- draw(module_outline_method = "spline")
  expect_equal(default, spline)
  kde <- draw(module_outline_method = "kde")
  mascarade <- draw(module_outline_method = "mascarade")
  for (i in seq_along(default)) {
    expect_false(isTRUE(all.equal(spline[[i]], mascarade[[i]])))
    expect_false(isTRUE(all.equal(kde[[i]], mascarade[[i]])))
    expect_false(isTRUE(all.equal(spline[[i]], kde[[i]])))
  }
  invisible(list(spline = spline, kde = kde))
}

test_that("switching module boundaries keeps coordinates, labels and the network circle", {
  g <- .outline_inputs()$graph
  draw <- function(...) ggNetView(g, layout = "fr", module_label = TRUE,
    network_outline = TRUE, return_layout = TRUE, ...)
  original <- draw()
  default <- draw(module_outline = TRUE)
  spline <- draw(module_outline = TRUE, module_outline_method = "spline")
  mascarade <- draw(module_outline = TRUE, module_outline_method = "mascarade")
  expect_identical(original$layout_data$graph_ly_final, default$layout_data$graph_ly_final)
  expect_identical(original$layout_data$graph_ly_final, mascarade$layout_data$graph_ly_final)
  layers <- function(p) {
    polygon <- vapply(p$plot$layers, function(l) inherits(l$geom, "GeomPolygon") &&
      !inherits(l$geom, "GeomMarkCircle"), logical(1))
    expect_equal(sum(polygon), 1L)
    ggplot2::ggplot_build(p$plot)$data[!polygon]
  }
  expect_equal(layers(default), layers(mascarade))
  expect_equal(.outline_polygon(default$plot), .outline_polygon(spline$plot))
  expect_false(isTRUE(all.equal(.outline_polygon(default$plot), .outline_polygon(mascarade$plot))))
})

test_that("network circles and legacy methods run without computing mascarade masks", {
  g <- .outline_inputs()$graph
  local_mocked_bindings(.mask_mascarade = function(...) stop("unexpected mask"),
                       .package = "ggNetView")
  expect_no_error(ggNetView(g, layout = "fr", network_outline = TRUE))
  expect_no_error(ggNetView(g, layout = "fr", module_outline = TRUE))
  for (method in c("spline", "kde")) {
    expect_no_error(ggNetView(g, layout = "fr", module_outline = TRUE,
                              module_outline_method = method))
  }
  expect_no_error(suppressMessages(ggNetView_multi_link(graph_obj_list = list(one = g),
    layout = "fr", comparisons = FALSE, module_outline = "circle")))
})

test_that("multi forwards the default and explicit polygon methods", {
  m <- .outline_inputs()$mat
  groups <- data.frame(Sample = colnames(m), Group = "one")
  .check_outline_methods(function(...) list(ggNetView_multi(m, groups, method = "cor",
    layout = "fr", module_outline = TRUE, ...)[[1]]))
})

test_that("multi-link keeps circles by default and uses spline for manual polygons", {
  g <- .outline_inputs()$graph
  draw <- function(...) ggNetView_multi_link(graph_obj_list = list(one = g),
    layout = "fr", comparisons = FALSE, ...)$p
  p <- suppressMessages(draw())
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomMarkCircle"), logical(1))))
  .check_outline_methods(function(...) list(draw(module_outline = "manual", ...)))
})

test_that("module heatmaps default to spline with both central network renderers", {
  d <- .outline_inputs()
  draw <- function(...) ggnetview_modularity_heatmaps(d$graph, d$env, d$mat,
    env_select = list(E = 1:3), orientation = "top_right", layout = "fr",
    module_label = FALSE, module_outline = TRUE, ...)[[1]]
  .check_outline_methods(function(...) list(draw(...), draw(node_size = 3, ...)))
})

test_that("both full and magnified subgraph panels honor the outline method", {
  g <- .outline_inputs()$graph
  draw <- function(full, sub) {
    p <- suppressMessages(ggnetview_subgraph(g, "1", full_layout = "fr", arrow = FALSE,
      full_args = c(list(module_outline = TRUE), full),
      sub_args = c(list(module_outline = TRUE), sub)))
    list(p[[1]], p[[2]])
  }
  ref <- .check_outline_methods(function(...) draw(list(...), list(...)))
  mixed <- draw(list(module_outline_method = "spline"), list(module_outline_method = "kde"))
  expect_equal(lapply(mixed, .outline_polygon), list(ref$spline[[1]], ref$kde[[2]]))
})
