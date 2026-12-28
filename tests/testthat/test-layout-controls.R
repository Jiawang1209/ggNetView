.layout_result <- function(g, layout, ...) {
  ggNetView(g, layout = layout, return_layout = TRUE, ...)$layout_data
}

.layout_xy <- function(g, layout, ...) {
  d <- .layout_result(g, layout, ...)$graph_ly_final
  as.matrix(d[, c("x", "y")])
}

test_that("ForceAtlas2 retains vertex identity, determinism and the caller RNG", {
  g <- tidygraph::arrange(make_test_wgcna_graph(), dplyr::desc(name))
  set.seed(112)
  rng <- .Random.seed
  out <- .layout_result(g, "forceatlas2", iterations = 90, module_strength = 0.5,
                        seed = 12, layout_module = "adjacent")
  expect_identical(.Random.seed, rng)
  d <- out$graph_ly_final
  expect_identical(d$name, igraph::V(g)$name)
  xy <- as.matrix(d[, c("x", "y")])
  expect_true(all(is.finite(xy)))
  expect_identical(xy, .layout_xy(g, "forceatlas2", iterations = 90,
                                  module_strength = .5, seed = 12, layout_module = "order"))
  expect_false(identical(xy, .layout_xy(g, "forceatlas2", iterations = 90,
                                        module_strength = .5, seed = 23)))
  expect_identical(out$ggplot_data$ggplot_edge_df$from_id,
                   igraph::as_edgelist(g, names = TRUE)[, 1])
})

test_that("FA2 uses all edges, absolute weights, selectable groups and force settings", {
  g <- make_test_wgcna_graph()
  xy <- function(graph, ...) .layout_xy(graph, "forceatlas2", iterations = 100, ...)
  a <- xy(g)
  for (arg in list(list(linlog = TRUE), list(gravity = .1), list(strong_gravity = TRUE),
                   list(scaling_ratio = 4), list(module_strength = 1))) {
    expect_false(isTRUE(all.equal(a, do.call(xy, c(list(g), arg)))))
  }
  signed <- tidygraph::as_tbl_graph(igraph::set_edge_attr(g, "weight", value = -1))
  expect_identical(xy(signed), a)
  weighted <- tidygraph::as_tbl_graph(igraph::set_edge_attr(g, "weight", value = 2))
  expect_false(isTRUE(all.equal(a, xy(weighted))))
  g2 <- tidygraph::mutate(g, all_other = "Others", custom = rep(c("A", "B"), length.out = 25))
  expect_identical(xy(g2, module_strength = 1, group_by = "all_other"), a)
  expect_false(isTRUE(all.equal(xy(g2, module_strength = 1, group_by = "custom"),
                                 xy(g2, module_strength = 1))))
  expect_equal(xy(g, angle = 180), -a, tolerance = 1e-10)
  expect_equal(create_layout_forceatlas2(igraph::make_empty_graph(1)), data.frame(x=0,y=0))
  expect_equal(nrow(create_layout_forceatlas2(igraph::make_empty_graph(0))), 0)
  expect_true(all(is.finite(as.matrix(create_layout_forceatlas2(
    igraph::make_empty_graph(6), iterations = 25)))))
})

test_that("geometric optimization conserves slots and reduces module dispersion", {
  g <- make_test_wgcna_graph()
  sorted <- function(x) unname(x[order(x[, 1], x[, 2]), , drop = FALSE])
  for (ly in c("pack", "grid", "gephi", "star")) {
    raw <- .layout_xy(g, ly, layout_module = "order")
    new <- .layout_xy(g, ly, layout_module = "order", module_strength = 1)
    expect_equal(sorted(raw), sorted(new), info = ly)
  }
  raw <- cbind(c(0, 8, 1, 9, 6), rep(0, 5))
  new <- ggnv_swap_slots_cpp(raw, c(1L, 1L, 2L, 2L, 0L), 1)
  expect_identical(sorted(raw), sorted(new))
  expect_lt(abs(new[1, 1] - new[2, 1]), 8)
  expect_equal(new[5, ], raw[5, ])
})

test_that("shrink preserves FA2 group centres and excludes Others", {
  g <- make_test_wgcna_graph()
  run <- function(r) .layout_xy(g, "forceatlas2", iterations = 80,
                                module_strength = .4, shrink = r)
  a <- run(1)
  b <- run(.6)
  for (i in split(seq_len(nrow(a)), igraph::V(g)$Modularity)) {
    expect_equal(colMeans(a[i, ]), colMeans(b[i, ]))
    ratio <- if (igraph::V(g)$Modularity[i[1]] == "Others") 1 else .6
    expect_equal(as.numeric(dist(b[i, ])), as.numeric(dist(a[i, ])) * ratio)
  }
})

test_that("final separation uses plotted size and stroke after jitter and shrink", {
  g <- make_test_wgcna_graph()
  for (ly in c("WGCNA", "circlepack", "grid", "forceatlas2", "fr", "kk")) {
    p <- ggNetView(g, layout = ly, layout_module = "order",
                   module_strength = .5, shrink = .15, node_jitter = TRUE,
                   node_jitter_sd = .005, prevent_overlap = TRUE,
                   overlap_padding = 1, overlap_span_mm = 100,
                   node_size_range = c(1, 6), node_stroke = .3,
                   scale_radius = 15, return_layout = TRUE)
    d <- p$layout_data$graph_ly_final
    e <- p$layout_data$ggplot_data$ggplot_edge_df
    expect_equal(e$from_x, d$x[match(e$from_id, d$name)])
    expect_equal(e$to_y, d$y[match(e$to_id, d$name)])
    built <- ggplot2::ggplot_build(p$plot)$data
    dots <- Filter(function(z) "shape" %in% names(z), built)[[1L]]
    expect_equal(dots$x, d$x)
    expect_equal(dots$y, d$y)
    xy <- as.matrix(d[, c("x", "y")])
    footprint <- (dots$size + dots$stroke + 1)/2
    gap <- as.matrix(dist(xy))*100/15 - outer(footprint, footprint, "+")
    expect_gte(min(gap[lower.tri(gap)]), -1e-5, label = ly)
  }
  d <- data.frame(x = c(0, 0, 1), y = c(0, 0, 1))
  xy <- .ggnv_separate_nodes(d, 3, NULL, .5, 1, 100)
  expect_gte(min(dist(xy)), .045 - 1e-7)
})

test_that("iteration limits are opt-in and invalid control combinations are explicit", {
  g <- make_test_wgcna_graph()
  for (ly in c("fr", "fr1", "kk", "WGCNA", "stress", "forceatlas2")) {
    a <- .layout_xy(g, ly, layout_module = "order", iterations = 2)
    b <- .layout_xy(g, ly, layout_module = "order", iterations = 35)
    expect_false(isTRUE(all.equal(a, b)), info = ly)
  }
  expect_error(ggNetView(g, "gephi", iterations = 3), "iterations")
  expect_error(ggNetView(g, "fr", linlog = TRUE), "forceatlas2")
  expect_error(ggNetView(g, "circle", group_by = "pie", module_strength = 1), "pie")
  expect_error(ggNetView(g, "forceatlas2", module_strength = 1, group_by = "missing"), "group_by")
  for (bad in list(list(iterations = 0), list(iterations = 1.5), list(gravity = Inf),
                   list(scaling_ratio = 0), list(module_strength = NA_real_),
                   list(linlog = 1), list(strong_gravity = NA), list(prevent_overlap = "no"),
                   list(overlap_padding = -1), list(overlap_span_mm = 0))) {
    expect_error(do.call(ggNetView, c(list(g, "forceatlas2"), bad)), names(bad)[1])
  }
})

test_that("concentric rings and sibling leaves contract along their arcs", {
  go <- build_graph_from_enrichGO(data.frame(
    ONTOLOGY = rep(c("BP", "CC", "MF"), each = 6),
    ID = paste0("T", 1:18), Count = 1:18))
  for (ly in c("multirings", "dendrogram")) {
    g <- if (ly == "multirings") make_test_wgcna_graph() else go
    run <- function(...) ggNetView(g, ly, layout_module = "order",
                                    seed = 181, return_layout = TRUE, ...)
    coords <- function(out) {
      as.matrix(out$layout_data$graph_ly_final[, c("x", "y")])
    }
    a <- coords(run())
    b <- coords(run(module_strength = .5))
    c <- coords(run(module_strength = .5, shrink = .9))
    expect_false(isTRUE(all.equal(a, b)))
    expect_false(isTRUE(all.equal(b, c)))
    expect_equal(rowSums(a^2), rowSums(c^2))
    if (ly == "dendrogram") expect_equal(a[1:4, ], c[1:4, ])
    final <- run(module_strength = .5, shrink = .9, node_jitter = TRUE,
                 node_jitter_sd = .002, prevent_overlap = TRUE, overlap_padding = 1,
                 overlap_span_mm = 180)
    d <- final$layout_data$graph_ly_final
    e <- final$layout_data$ggplot_data$ggplot_edge_df
    expect_equal(e$to_x, d$x[match(e$to_id, d$name)])
    pts <- ggplot2::ggplot_build(final$plot)$data
    pts <- Filter(function(x) "shape" %in% names(x), pts)[[1]]
    expect_equal(sort(pts$x), sort(d$x))
    expect_false(isTRUE(all.equal(c, coords(final))))
    r <- (pts$size + pts$stroke + 1) / 2
    span <- max(diff(range(pts$x)), diff(range(pts$y)))
    gap <- as.matrix(dist(pts[, c("x", "y")])) * 180 / span - outer(r, r, "+")
    expect_gte(min(gap[lower.tri(gap)]), -1e-5)
  }
})

test_that("multi-link renders optimized force and geometric layouts", {
  g <- make_test_wgcna_graph()
  for (ly in c("pack", "forceatlas2")) {
    out <- ggNetView_multi_link(graph_obj_list = list(one = g, two = g), layout = ly,
                                 iterations = if (ly == "forceatlas2") 60 else NULL,
                                 prevent_overlap = TRUE, module_strength = .5,
                                 comparisons = FALSE)
    expect_no_error(ggplot2::ggplot_build(out$p))
  }
})

test_that("the first FA2 step balances weighted attraction, repulsion and speed", {
  start <- cbind(c(-1, 1), c(0, 0))
  edge <- matrix(1:2, 1L, 2L)
  step <- function(w) ggnv_forceatlas2_cpp(start, edge, w, c(0L, 0L), 1L,
                                           2, 0, 0, FALSE, FALSE)
  # Distance 2, masses 2, repulsion 4. At weight 2 the edge balances it.
  expect_equal(step(2), start)
  # At weight 1, net force is 2 per node and mass-weighted swing is 4.
  speed <- sqrt(.05 * sqrt(2)) / 2
  shift <- 2 * speed / (1 + sqrt(4 * speed))
  expect_equal(step(1)[, 1], c(-1 - shift, 1 + shift))
})

test_that("group spacing is opt-in and keeps unassigned labels separate", {
  groups <- .ggnv_layout_groups(list(g = c("A", "Others", NA, "B", "A")), "g")
  expect_identical(groups, c(1L, 0L, 0L, 2L, 1L))
  # Coincident nodes, different modules, a spare singleton and no edges.
  xy <- cbind(c(-.5, .5, 0, 0, 0), c(0, 0, 0, 0, 0))
  ids <- c(0L, 0L, 1L, 2L, 2L)
  result <- .ggnv_reserve_groups(xy, ids, rep(.025, 5))
  expect_true(all(is.finite(result)))
  expect_gt(sum((result[3, ] - result[4, ])^2), 0)
  expect_identical(.ggnv_reserve_groups(xy, integer(5), rep(.025, 5)), xy)
  expect_warning(ggnv_separate_cpp(matrix(0, 2, 2), c(1, 1)), "overlap")
})
