test_that("density reuses saved coordinates, graph settings and the caller's RNG", {
  g <- make_test_wgcna_graph()
  rng <- .Random.seed
  net <- ggNetView(g, "gephi", seed = 25, node_jitter = TRUE, hide_others = TRUE,
                   prevent_overlap = TRUE, overlap_span_mm = 180, return_layout = TRUE)
  saved <- ggnetview_density(net, weight = "Degree", return_layout = TRUE, grid_size = 30)
  direct <- ggnetview_density(g, layout = "gephi", weight = "Degree", seed = 25,
                              node_jitter = TRUE, hide_others = TRUE, prevent_overlap = TRUE,
                              overlap_span_mm = 180, return_layout = TRUE, grid_size = 30)
  bare <- ggnetview_density(net$layout_data, weight = "Degree", grid_size = 30,
                            return_layout = TRUE)
  expect_identical(.Random.seed, rng)
  expect_identical(saved$layout_data, net$layout_data)
  expect_identical(bare$layout_data, net$layout_data)
  expect_identical(direct$layout_data$graph_ly_final, net$layout_data$graph_ly_final)
  expect_identical(direct$density_data, saved$density_data)
  expect_identical(bare$density_data, saved$density_data)
  expect_equal(nrow(bare$density_data), 30^2)
  expect_s3_class(saved$plot, "ggplot")
  expect_no_warning(ggplot2::ggplotGrob(saved$plot))
  dynamic <- ggNetView(g, "pack", prevent_overlap = TRUE, return_layout = TRUE)
  expect_warning(ggnetview_density(dynamic, grid_size = 24), "overlap_span_mm")
})

test_that("relative density agrees with a direct weighted Gaussian sum", {
  d <- data.frame(name = letters[1:3], x = c(-2, 1, 0), y = c(0, 3, 2),
                  freq = c(2, 7, 0))
  surface <- function(d, weight = "freq") {
    ggnetview_density(list(graph_ly_final = d), weight = weight, bandwidth = .7,
                      return_layout = TRUE, grid_size = 31)$density_data
  }
  grid <- surface(d)
  expected <- vapply(seq_len(nrow(grid)), function(i) {
    sum(d$freq * stats::dnorm(grid$x[i], d$x, .7) * stats::dnorm(grid$y[i], d$y, .7))
  }, numeric(1))
  expect_equal(grid$density, expected / max(expected), tolerance = 1e-12)
  expect_equal(surface(d[3:1, ]), grid)
  expect_false(isTRUE(all.equal(surface(d, NULL), grid)))
  expect_equal(surface(transform(d, freq = freq * 2e307)), grid)
  # More than one block, with zero weights interleaved throughout.
  many <- d[rep(1:3, 300), ]
  many$name <- paste0("v", seq_len(nrow(many)))
  expect_equal(surface(many), grid)
})

test_that("density text uses the stored ID, sizes and original node coordinates", {
  g <- tidygraph::mutate(make_test_wgcna_graph(), ID = paste0("label", name),
                         freq = dplyr::row_number(), type = as.integer(name) %% 3)
  net <- ggNetView(g, "pack", group_by = "type", node_label = "top2", return_layout = TRUE)
  d <- net$layout_data$graph_ly_final
  p <- ggnetview_density(net, node_label = "ALL", node_label_size = "freq",
                         node_label_size_range = c(2, 7), grid_size = 32,
                         colors = c("navy", "white"), show_legend = FALSE)
  expect_s3_class(p, "ggplot")
  expect_false(p$layers[[1]]$show.legend)
  expect_true(p$layers[[2]]$geom_params$check_overlap)
  all <- ggplot2::ggplot_build(p)$data[[2]]
  expect_equal(range(all$size), c(2, 7))
  expect_false(is.unsorted(-all$size))
  expect_setequal(all$label, d$ID)
  expect_equal(all$x, d$x[match(all$label, d$ID)])
  expect_equal(all$y, d$y[match(all$label, d$ID)])
  top <- ggnetview_density(net, node_label = "top2", group_by = "type",
                           node_label_size = "freq", node_label_size_range = c(2, 7),
                           node_label_check_overlap = FALSE, grid_size = 32)
  expect_false(top$layers[[2]]$geom_params$check_overlap)
  selected <- ggplot2::ggplot_build(top)$data[[2]]
  expect_setequal(selected$label, ggplot2::ggplot_build(net$plot)$data[[3]]$label)
  expect_equal(selected$size, all$size[match(selected$label, all$label)])
  expect_equal(nrow(selected), 6L)
})

test_that("density handles coincident nodes and rejects incompatible inputs", {
  one <- list(graph_ly_final = data.frame(name = "a", x = 1, y = -2, w = 1))
  grid <- ggnetview_density(one, grid_size = 11, return_layout = TRUE)$density_data
  expect_equal(grid$density[grid$x == 1 & grid$y == -2], 1)
  expect_true(all(is.finite(grid$density)))
  expect_error(ggnetview_density(one, layout = "pack"), "saved coordinates")
  expect_error(ggnetview_density(one, seed = 123), "saved coordinates")
  expect_error(ggnetview_density(ggplot2::ggplot()), "return_layout")
  expect_error(ggnetview_density(make_test_wgcna_graph()), "layout")
  expect_error(ggnetview_density(list(layout_data = FALSE)), "graph_ly_final")
  expect_error(ggnetview_density(list(layout_data = FALSE), show_edges = TRUE), "graph_ly_final")
  repeated <- rbind(one$graph_ly_final, one$graph_ly_final)
  expect_error(ggnetview_density(list(graph_ly_final = repeated)), "unique")
  sparse <- data.frame(name = letters[1:3], x = 0:2, y = 0:2, w = c(0, 1, 0))
  expect_error(ggnetview_density(list(graph_ly_final = sparse), weight = "w", bandwidth = 1e-8,
                                grid_size = 8), "bandwidth")
  expect_error(ggnetview_density(one, weight = "missing"), "weight")
  expect_error(ggnetview_density(one, weight = "name"), "weight")
  expect_error(ggnetview_density(one, colors = "blue"), "colors")
  expect_error(ggnetview_density(one, colors = c("blue", "wrong")), "colors")
  expect_error(ggnetview_density(one, show_legend = NA), "show_legend")
  for (bad in list(0, -1, NA_real_, Inf)) {
    one$graph_ly_final$w <- bad
    expect_error(ggnetview_density(one, weight = "w"), "weight")
    expect_error(ggnetview_density(one, bandwidth = bad), "bandwidth")
  }
  for (bad in list(1, 4.5, Inf, 1025, NA, c(32, 32))) {
    expect_error(ggnetview_density(one, grid_size = bad), "grid_size")
  }
  one$graph_ly_final$x <- NA_real_
  expect_error(ggnetview_density(one), "finite")
})
