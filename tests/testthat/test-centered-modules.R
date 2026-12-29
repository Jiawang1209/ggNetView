.centered_layout <- function(g, ...) {
  ggNetView(g, layout = "circular_modules_centered", return_layout = TRUE, ...)$layout_data
}

test_that("a selected module stays central and outer groups follow factor order", {
  g <- make_test_wgcna_graph() |>
    tidygraph::arrange(as.integer(name) %% 5) |>
    tidygraph::mutate(topic = factor(modularity3, levels = c("M3", "M1", "M2", "Others")))
  run <- function(...) .centered_layout(g, group_by = "topic", center_module = "M2",
                                       anchor_dist = 12, seed = 81, ...)
  rng <- .Random.seed
  z <- run(iterations = 30)
  expect_identical(.Random.seed, rng)
  d <- z$graph_ly_final
  expect_identical(d$name, igraph::V(g)$name)
  xy <- as.matrix(d[c("x", "y")])
  centres <- rowsum(xy, d$topic, reorder = FALSE)
  centres <- centres[levels(d$topic), ] / as.numeric(table(d$topic))
  expect_equal(unname(centres["M2", ]), c(0, 0), tolerance = 1e-10)
  theta <- 2 * pi * (0:2) / 3
  expect_equal(unname(centres[c("M3", "M1", "Others"), ]),
               12 * cbind(sin(theta), cos(theta)), tolerance = 1e-10)
  e <- z$ggplot_data$ggplot_edge_df
  expect_equal(e$from_x, d$x[match(e$from_id, d$name)])
  expect_equal(e$to_y, d$y[match(e$to_id, d$name)])

  # The group order and edge identities survive all slot assignment modes.
  again <- run(iterations = 30, layout_module = "adjacent")$graph_ly_final
  expect_identical(d$x, again$x)
  rotated <- run(iterations = 30, angle = 180)$graph_ly_final
  expect_equal(rotated$x, -d$x, tolerance = 1e-10)
  expect_equal(rotated$y, -d$y, tolerance = 1e-10)
  tight <- run(iterations = 30, inner_shrink = .5)$graph_ly_final
  expect_equal(tight$x, (d$x + centres[as.character(d$topic), "x"]) / 2,
               ignore_attr = TRUE)
  expect_false(isTRUE(all.equal(d$x, run(iterations = 2)$graph_ly_final$x)))
})

test_that("default centre respects ties and deprioritises Others, including isolates", {
  g <- make_test_wgcna_graph() |>
    tidygraph::mutate(topic = factor(c(1, 1, 2, 2, rep("Others", 21)),
                                     levels = c("2", "1", "Others")))
  run <- function(...) .centered_layout(g, group_by = "topic", ...)$graph_ly_final
  d <- run()
  expect_equal(mean(d$x[d$topic == "2"]), 0, tolerance = 1e-10)
  expect_equal(mean(d$y[d$topic == "2"]), 0, tolerance = 1e-10)
  expect_identical(d$x, run(center_module = 2)$x)
  expect_identical(d$y, run(center_module = 2)$y)
  one <- .centered_layout(tidygraph::mutate(g, topic = "Others"), group_by = "topic")
  expect_equal(mean(one$graph_ly_final$x), 0, tolerance = 1e-10)
  expect_equal(mean(one$graph_ly_final$y), 0, tolerance = 1e-10)
})

test_that("centred disc bounds and vertex identities survive crowded rings", {
  g <- make_test_wgcna_graph() |>
    tidygraph::mutate(topic = rep(letters[1:12], length.out = 25))
  # Mixed singleton, edgeless and differently sized groups. Make the
  # requested ring far too small to fit the modules without expansion.
  g <- tidygraph::mutate(g, topic = ifelse(name == "2", "a", topic))
  for (scaled in c(TRUE, FALSE)) {
    d <- .centered_layout(g, group_by = "topic", anchor_dist = .1, r = 2,
                          scale = scaled)$graph_ly_final
    xy <- as.matrix(d[c("x", "y")])
    n <- as.numeric(table(d$topic))
    centres <- rowsum(xy, d$topic) / n
    radii <- 2 * sqrt(n)
    if (!scaled) radii[] <- max(radii)
    offsets <- xy - centres[d$topic, ]
    expect_true(all(sqrt(rowSums(offsets^2)) <= radii[match(d$topic, rownames(centres))] + 1e-9))
    gap <- as.matrix(dist(centres)) - outer(radii, radii, "+")
    expect_gt(min(gap[upper.tri(gap)]), 0)
  }
})

test_that("zero-weight edges are retained and invalid centre controls are rejected", {
  g <- make_test_wgcna_graph() |>
    tidygraph::activate(edges) |>
    tidygraph::mutate(weight = 0) |>
    tidygraph::activate(nodes)
  z <- .centered_layout(g)
  expect_true(all(is.finite(z$graph_ly_final$x)))
  expect_equal(nrow(z$ggplot_data$ggplot_edge_df), igraph::ecount(g))
  for (bad in list("missing", NA, c("M1", "M2"), TRUE, Inf)) {
    expect_error(.centered_layout(g, center_module = bad), "center_module")
  }
  expect_error(.centered_layout(g, center_module = "Others", drop_others = TRUE), "center_module")
  expect_error(.centered_layout(g, r = 0), "r`")
  expect_error(.centered_layout(g, inner_shrink = 0), "inner_shrink")
  expect_error(.centered_layout(g, anchor_dist = -1), "anchor_dist")
  expect_error(.centered_layout(g, scale = NA), "scale")
})
