.control_graph <- function() {
  tidygraph::mutate(make_test_wgcna_graph(),
                    score = seq_len(25), tied = score %/% 3,
                    topic = rep(c("A", "B", "C", "D", "Others"), 5))
}

.control_nodes <- function(g, layout, ...) {
  ggNetView(g, layout, group_by = "topic", return_layout = TRUE, ...)$layout_data$graph_ly_final
}

test_that("core contraction changes angles within a band without changing radii", {
  g <- .control_graph()
  run <- function(...) .control_nodes(g, "core_periphery", r = 2.3, node_add = 7, ...)
  radius <- function(d) sqrt(d$x^2 + d$y^2)
  base <- run(core_by = "score")
  # The first group has four distinct ranks in the outer band.
  members <- which(base$topic == "A" & radius(base) > 2 * 2.3)
  expect_length(members, 4)
  arc <- function(d) diff(range(atan2(d$x[members], d$y[members])))
  tight <- run(core_by = "score", shrink = .55)
  pulled <- run(core_by = "score", module_strength = .5)
  expect_equal(arc(tight), .55 * arc(base))
  expect_equal(arc(pulled), arc(base) / 1.5)
  for (d in list(tight, pulled)) {
    expect_equal(radius(d), radius(base))
    others <- d$topic == "Others"
    expect_equal(d[others, c("x", "y")], base[others, c("x", "y")])
  }
  rotated <- run(core_by = "score", shrink = .55, orientation = "right")
  expect_equal(rotated$x, tight$y)
  expect_equal(rotated$y, -tight$x)
  tied <- run(core_by = "tied", center = FALSE, shrink = .7, module_strength = .4)
  expect_equal(radius(tied), radius(run(core_by = "tied", center = FALSE)))
  expect_true(all(diff(radius(tied)[order(-tied$tied)]) >= -1e-10))
})

test_that("a single core node respects the centre switch", {
  one <- tidygraph::filter(.control_graph(), name == "1")
  radius <- function(center) {
    d <- .control_nodes(one, "core_periphery", center = center, r = 2.3)
    sqrt(d$x^2 + d$y^2)
  }
  expect_equal(radius(TRUE), 0)
  expect_equal(radius(FALSE), 2.3)
})

test_that("module attraction preserves the central and surrounding disc anchors", {
  g <- .control_graph()
  run <- function(...) .control_nodes(g, "circular_modules_centered",
                                     center_module = "A", angle = 31, seed = 81, ...)
  before <- run()
  after <- run(module_strength = .75, shrink = .8, inner_shrink = .9)
  centres <- function(d) rowsum(as.matrix(d[c("x", "y")]), d$topic) / as.numeric(table(d$topic))
  expect_equal(centres(after), centres(before), tolerance = 1e-10)
  expect_equal(unname(centres(after)["A", ]), c(0, 0), tolerance = 1e-10)
  spread <- function(d) sum(d$x[d$topic == "A"]^2 + d$y[d$topic == "A"]^2)
  expect_lt(spread(after), spread(before) * (.8 * .9)^2)
})

test_that("ordered positions use degree locally and respect explicit selectors", {
  g <- tidygraph::mutate(.control_graph(), Degree = score)
  run <- function(layout, ...) .control_nodes(g, layout, seed = 81, layout_module = "order", ...)
  linear <- run("multipartite_linear")
  explicit <- run("multipartite_linear", node_order = "score")
  expect_equal(linear$x, explicit$x)
  expect_equal(linear$y, -explicit$y)

  disc <- run("circular_modules_centered", center_module = "C", module_strength = .75)
  for (i in split(seq_len(nrow(disc)), disc$topic)) {
    xy <- as.matrix(disc[i, c("x", "y")])
    distance <- rowSums(sweep(xy, 2L, colMeans(xy))^2)
    expect_true(all(diff(distance[order(-disc$Degree[i])]) >= -1e-10))
  }
  expect_equal(unname(colMeans(disc[disc$topic == "C", c("x", "y")])), c(0, 0),
               tolerance = 1e-10)

  core <- run("core_periphery", core_by = "tied", node_add = 100)
  base <- .control_nodes(g, "core_periphery", core_by = "tied", node_add = 100)
  expect_equal(core$x^2 + core$y^2, base$x^2 + base$y^2)
  theta <- atan2(core$x, core$y) %% (2 * pi)
  expect_equal(order(theta), order(core$topic, -core$Degree))
  for (d in list(linear, explicit, disc, core)) {
    expect_identical(d$name, igraph::V(g)$name)
  }
})

test_that("multi-link passes the same local ordering and contraction controls", {
  g <- tidygraph::mutate(.control_graph(), Degree = score)
  for (layout in c("multipartite_linear", "circular_modules_centered", "core_periphery")) {
    d <- .control_nodes(g, layout, layout_module = "order", module_strength = .6,
                        shrink = .75, angle = 31, seed = 81, scale = FALSE)
    p <- ggNetView_multi_link(graph_obj_list = list(one = g), layout = layout,
      group_by = "topic", layout_module = "order", module_strength = .6,
      shrink = .75, angle = 31, seed = 81, group_layout = "row", scale_groups = FALSE,
      comparisons = FALSE, module_outline = FALSE)$p
    nodes <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)[[1L]]$data
    i <- match(d$name, nodes$name)
    expect_equal(nodes$x[i], d$x, info = layout)
    expect_equal(nodes$y[i], d$y, info = layout)
  }
})
