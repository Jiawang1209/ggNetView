test_that("stability topology panels show observed values, means and empirical ranges", {
  d <- data.frame(Topology = c("Node", "Density", "Stability"),
                  Target_network = c(12, 0.1, NA), mean = c(14, 0.2, NA),
                  lower = c(11, 0.15, NA), upper = c(18, 0.3, NA), n_valid = c(20, 19, 0))
  s <- structure(list(topology = d, settings = list(conf.level = 0.9)),
                 class = "ggnetview_stability")
  p <- ggnetview_stability(s, metric = "topology", topology = c("Density", "Node"))
  expect_identical(as.character(p$data$Topology), c("Density", "Node"))
  expect_match(p$labels$caption, "90%")
  b <- ggplot2::ggplot_build(p)
  expect_equal(b$data[[2]]$ymin, c(.15, 11))
  expect_equal(b$data[[2]]$ymax, c(.30, 18))
  expect_equal(b$data[[3]]$y, c(.1, 12))
  expect_equal(b$data[[5]]$y, c(.2, 14))
  expect_equal(length(b$layout$panel_scales_y), 2)
  expect_no_warning(ggplot2::ggplotGrob(ggnetview_stability(s, "topology", topology = "Stability")))
  expect_error(ggnetview_stability(s, "edges", topology = "Node"), "metric")
  s$topology <- NULL
  expect_error(ggnetview_stability(s, "topology"), "topology = TRUE")
})

test_that("topology group displays select measures without recalculating P values", {
  d <- data.frame(Topology = c("Density", "Node", "Stability"), group1 = c(.1, 12, NA),
                  group2 = c(.12, 9, .3), p_adjusted = c(.08, .2, NA),
                  valid_permutations = c(99, 99, 0))
  x <- structure(list(topology = d, groups = c("WT", "KO"), settings = list(topology.proc = "BH")),
                 class = "ggnetview_differential_topology")
  p <- ggnetview_differential(x)
  expect_true(inherits(p, "ggplot"))
  expect_equal(p$data$p_adjusted, c(.2, .08))
  b <- ggplot2::ggplot_build(p)
  expect_equal(b$data[[2]]$y, c(12, .1))
  expect_equal(b$data[[4]]$y, c(9, .12))
  expect_no_warning(ggplot2::ggplotGrob(ggnetview_differential(x, topology = d$Topology)))
  for (ids in list("Bad", c("Density", "Density"), character(), NA_character_)) {
    expect_error(ggnetview_differential(x, topology = ids), "distinct")
  }
  expect_error(ggnetview_differential(x, type = "network"), "edge plotting")
  expect_error(ggnetview_differential(x, layout = "pack"), "edge plotting")
  expect_error(ggnetview_differential(x, edge_alpha = .5), "edge plotting")
  expect_error(ggnetview_differential(list(), topology = "Node"), "get_differential_topology")
})
