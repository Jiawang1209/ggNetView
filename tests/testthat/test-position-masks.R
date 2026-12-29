.position_mask_area <- function(d) {
  parts <- split(d, d$polygon_id)
  sum(vapply(parts, function(p) {
    j <- c(seq_len(nrow(p))[-1L], 1L)
    abs(sum(p$x * p$y[j] - p$y * p$x[j])) / 2
  }, numeric(1)))
}

test_that("rotated columns respond to the selected outline method and its controls", {
  xy <- cbind(rep(c(0, 5, 10), c(16, 6, 1)), c(1:16, 6:11, 8))
  groups <- factor(rep(letters[1:3], c(16, 6, 1)), levels = letters[1:4])
  area <- function(method, q = .88, bw = 2, expand = 1, angle = .53) {
    r <- matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), 2L)
    d <- as.data.frame(xy %*% r)
    names(d) <- c("x", "y")
    out <- generateMask_ggnetview(d, groups, layout = "multipartite_linear",
      method = method, q = q, bandwidth_scale = bw, expand = expand)
    expect_setequal(as.character(unique(out$cluster)), letters[1:3])
    expect_true(all(is.finite(out$x) & is.finite(out$y)))
    if (method == "mascarade") expect_true(all(is.finite(out$ring_id)))
    areas <- vapply(split(out, out$cluster, drop = TRUE), .position_mask_area, numeric(1))
    expect_true(all(areas > 0))
    areas[["a"]]
  }
  methods <- c("spline", "kde", "mascarade")
  base <- vapply(methods, area, numeric(1))
  expect_length(unique(round(base, 4)), 3L)
  for (m in methods) {
    expect_equal(area(m, expand = 1.25), base[[m]] * 1.25^2)
  }
  for (m in c("spline", "kde")) {
    expect_lt(area(m, q = .5), base[[m]])
    expect_equal(area(m, angle = 0), base[[m]], tolerance = 1e-5)
  }
  expect_lt(area("kde", bw = 1), base[["kde"]])
  expect_equal(area("spline", bw = 1), base[["spline"]])
  expect_equal(area("mascarade", q = .5, bw = 1), base[["mascarade"]])
})

test_that("small radial groups and isolated points keep their own visible outlines", {
  g <- tidygraph::mutate(make_test_wgcna_graph(),
                         part = rep(letters[1:7], c(1, rep(4, 6))))
  for (layout in c("circular_modules_centered", "core_periphery")) {
    for (method in c("spline", "kde", "mascarade")) {
      p <- ggNetView(g, layout, group_by = "part", node_fill = "part",
                     module_outline = TRUE, module_outline_method = method)
      mask <- Filter(function(l) inherits(l$geom, "GeomPolygon"), p$layers)[[1L]]$data
      expect_setequal(as.character(unique(mask$cluster)), letters[1:7])
      expect_true(all(vapply(split(mask, mask$cluster), .position_mask_area, 0) > 0))
      expect_no_warning(ggplot2::ggplotGrob(p))
    }
  }
})

test_that("collinear fallback is restricted to the new layouts", {
  d <- data.frame(x = 1:7, y = 2 * (1:7))
  cl <- c(rep("a", 6), "b")
  for (layout in c("core_periphery", "circular_modules_centered")) {
    p <- generateMask_ggnetview(d, cl, layout = layout)
    expect_true(all(vapply(split(p, p$cluster), .position_mask_area, 0) > 0))
  }
  expect_identical(generateMask_ggnetview(d, cl, layout = "pack"), .empty_mask_table())
})
