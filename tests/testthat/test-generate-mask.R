test_that("spline mask gives one closed polygon per cluster", {
  set.seed(1)
  d <- data.frame(x = rnorm(60), y = rnorm(60))
  cl <- rep(c("a", "b", "c"), each = 20)
  m <- generateMask_ggnetview(d, cl, method = "spline")
  expect_identical(generateMask_ggnetview(d, cl), m)
  expect_setequal(as.character(unique(m$cluster)), c("a", "b", "c"))
  expect_true(all(m$polygon_id == 1L))
  for (k in c("a", "b", "c")) {
    mk <- m[m$cluster == k, ]
    expect_equal(mk$x[1], mk$x[nrow(mk)])
    expect_equal(mk$y[1], mk$y[nrow(mk)])
  }
})

test_that("mask method switches between spline and kde", {
  set.seed(2)
  d <- data.frame(x = rnorm(30), y = rnorm(30))
  cl <- rep("a", 30)
  sp <- generateMask_ggnetview(d, cl, method = "spline")
  kd <- generateMask_ggnetview(d, cl, method = "kde", bandwidth_scale = 2)
  expect_gt(nrow(sp), 100L)
  expect_false(isTRUE(all.equal(sp$x, kd$x)))
  expect_error(generateMask_ggnetview(d, cl, method = "hull"))
})

test_that("spline remains first without changing the outline switches", {
  methods <- c("spline", "kde", "mascarade")
  expect_identical(eval(formals(generateMask_ggnetview)$method), methods)
  for (fn in list(ggNetView, ggNetView_multi_link)) {
    expect_identical(eval(formals(fn)$module_outline_method), methods)
  }
  expect_false(formals(ggNetView)$module_outline)
  expect_identical(formals(ggNetView_multi_link)$module_outline, "circle")
})

test_that("mascarade uses a joint mask and preserves separated pieces of a module", {
  set.seed(21)
  d <- data.frame(x = rnorm(90) + rep(c(-8, 0, 8), each = 30), y = rnorm(90))
  cl <- rep(c("A#1", "B", "A#1"), each = 30)
  ref <- mascarade::generateMask(as.matrix(d), cl)
  m <- generateMask_ggnetview(d, factor(cl), expand = 1, method = "mascarade")
  expect_equal(m$x, ref$x)
  expect_equal(m$y, ref$y)
  expect_identical(as.character(m$cluster), ref$cluster)
  expect_equal(length(unique(m$polygon_id[m$cluster == "A#1"])), 2L)

  # Hidden modules and invalid rows must not change the shared density grid.
  extra <- data.frame(x = c(101:111, Inf, NA), y = 1:13)
  scaled <- generateMask_ggnetview(rbind(d, extra),
    c(cl, rep("Others", 6), rep("tiny", 4), NA, "B", "B"),
    method = "mascarade", expand = 1.1, q = .2, bandwidth_scale = 4)
  for (axis in c("x", "y")) {
    center <- ave(m[[axis]], m$polygon_id)
    expect_equal(scaled[[axis]], center + 1.1 * (m[[axis]] - center))
  }
})

test_that("mascarade retains a ring's interior boundary in the polygon layer", {
  theta <- 1:60 * pi / 30
  m <- generateMask_ggnetview(data.frame(x = cos(theta), y = sin(theta)), rep("A", 60),
                             method = "mascarade")
  p <- ggplot2::ggplot() + ggplot2::geom_polygon(.ggnv_mask_aes(m), data = m)
  built <- ggplot2::ggplot_build(p)$data[[1L]]
  expect_length(unique(built$group), 1L)
  expect_length(unique(built$subgroup), 2L)
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("tiny and degenerate modules are handled by spline and mascarade", {
  d <- data.frame(x = 1:5, y = 0)
  for (method in c("spline", "mascarade")) {
    expect_identical(generateMask_ggnetview(d, rep("A", 5), method = method), .empty_mask_table())
    expect_identical(generateMask_ggnetview(d, c("A", "A", "A", "A", NA), method = method),
                     .empty_mask_table())
  }
  theta <- 1:5 * 2 * pi / 5
  m <- generateMask_ggnetview(data.frame(x = cos(theta), y = sin(theta)), rep("A", 5),
                             method = "mascarade")
  expect_gt(nrow(m), 3L)
  expect_true(all(is.finite(m$x) & is.finite(m$y)))
  expect_equal(m$x[1], m$x[nrow(m)])
  expect_equal(m$y[1], m$y[nrow(m)])
})
