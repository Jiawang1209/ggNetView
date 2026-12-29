test_that("node and module links keep their own ordering, styles and endpoints", {
  g <- make_test_wgcna_graph()
  pairs <- list(c("C", "A_B"), c("A_B", "B"))
  out <- suppressMessages(ggNetView_multi_link(
    graph_obj_list = list(A_B = g, B = g, C = g), comparisons_groups = pairs,
    layout = "pack", link_level = "Module&Node", link_curve = TRUE,
    link_curve_mode = "cross", prevent_overlap = TRUE,
    link_width_node = c("A_B|B" = 1.1, "A_B|C" = 1.2), link_width_module = c(.6, .7)
  ))
  links <- out$link_info
  expect_identical(rownames(links), as.character(seq_len(nrow(links))))
  expect_identical(links$link_level, rep(c("node", "module"), c(50, 6)))
  expect_identical(links$group_a, rep(c("C", "A_B", "A_B", "C"), c(25, 25, 3, 3)))
  expect_identical(links$source, links$target)
  expect_false(any(links$source == "Others"))
  layers <- out$p$layers
  arcs <- Filter(function(l) !is.null(attr(l$data, "ggnv_links")), layers)
  expect_length(arcs, 4L)
  expect_equal(unname(vapply(arcs, function(l) l$aes_params$linewidth, numeric(1))),
               c(1.2, 1.1, .6, .7))
  paths <- dplyr::bind_rows(lapply(arcs, function(l) attr(l$data, "ggnv_links")))
  expect_identical(paths$.source, links$source)
  expect_identical(paths$.target, links$target)
  expect_identical(paths$.link_type, links$link_level)
  for (col in c("x", "xend", "y", "yend")) expect_equal(paths[[col]], links[[col]])
  for (l in arcs) {
    endpoints <- attr(l$data, "ggnv_links")
    expect_equal(l$data$x[l$data$.pt == 1L], endpoints$x)
    expect_equal(l$data$y[l$data$.pt == 3L], endpoints$yend)
  }
})

test_that("node-in-module links omit unmatched nodes but retain the module links", {
  graph <- make_test_wgcna_graph()
  draw <- function(level, g = graph) suppressMessages(ggNetView_multi_link(
    graph_obj_list = list(A = g, B = g), layout = "pack", link_level = level
  ))$link_info
  links <- draw("NodeinModule")
  expect_identical(links$link_level, rep(c("nodeinmodule", "module"), c(22, 3)))
  expect_equal(utils::tail(links, 3L), draw("Module"))
  expect_setequal(links$source[links$link_level == "nodeinmodule"], as.character(1:22))
  extra <- tidygraph::mutate(graph, a = "other", b = "other", mod_a = "none", mod_b = "none")
  expect_identical(draw("NodeinModule", extra), links)
})
