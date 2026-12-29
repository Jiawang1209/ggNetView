# The full drawing, its data and an exported table are separate input paths.
reference_panel <- function(p) {
  ggplot2::ggplot_build(p)$layout$panel_params[[1]][c("x.range", "y.range")]
}

reference_points <- function(p) {
  index <- which(vapply(p$layers, function(x) inherits(x$geom, "GeomPoint"), logical(1)))
  ggplot2::ggplot_build(p)$data[[index]]
}

test_that("reference coordinates follow name across vertex permutations and omissions", {
  g <- make_test_wgcna_graph()
  ref <- ggNetView(g, "pack", node_size_range = c(2, 6), return_layout = TRUE)
  d <- ref$layout_data$graph_ly_final
  # Include an isolated vertex, remove the first module and all high degrees.
  target <- g %>% dplyr::filter(Modularity != "M1", Degree < 4) %>%
    dplyr::arrange(dplyr::desc(name)) %>% dplyr::mutate(annotation = paste0("id-", name))
  target <- tidygraph::activate(target, edges) %>% dplyr::mutate(tag = "target")
  rng <- .Random.seed
  out <- ggNetView(target, layout_reference = ref, return_layout = TRUE)
  expect_identical(.Random.seed, rng)
  nd <- out$layout_data$graph_ly_final
  ids <- igraph::V(target)$name
  i <- match(ids, d$name)
  expect_identical(nd$name, ids)
  expect_identical(nd$annotation, paste0("id-", ids))
  expect_true(any(nd$Degree == 0))
  expect_identical(nd$x, d$x[i])
  expect_identical(nd$y, d$y[i])
  expect_identical(reference_panel(out$plot), reference_panel(ref$plot))
  actual <- reference_points(out$plot)
  original <- reference_points(ref$plot)
  expect_equal(actual$size, original$size[i])
  expect_identical(actual$fill, original$fill[i])
  ed <- out$layout_data$ggplot_data$ggplot_edge_df
  expect_equal(nrow(ed), igraph::ecount(target))
  expect_true(all(ed$tag == "target"))
  expect_identical(ed$from_x, d$x[match(ed$from_id, d$name)])
  expect_identical(ed$to_y, d$y[match(ed$to_id, d$name)])
  expect_false("tag" %in% igraph::edge_attr_names(ref$layout_data$graph_obj))
  for (x in list(ref$layout_data, d[nrow(d):1, c("name", "x", "y")])) {
    fixed <- ggNetView(target, layout_reference = x, return_layout = TRUE)
    expect_equal(reference_panel(fixed$plot), reference_panel(ref$plot))
    expect_identical(fixed$layout_data$graph_ly_final, nd)
  }
})

test_that("shared geometry retains target attributes and fixed scale endpoints", {
  g <- make_test_wgcna_graph()
  ref <- ggNetView(g, "gephi", node_size_range = c(1, 4), return_layout = TRUE)
  target <- dplyr::mutate(g, Degree = ifelse(name == "2", 120, 1))
  expect_warning(
    out <- ggNetView(target, layout_reference = ref, return_layout = TRUE),
    "outside the reference"
  )
  expect_equal(max(out$layout_data$graph_ly_final$Degree), 120)
  points <- reference_points(out$plot)
  expect_true(all(is.finite(points$size)))
  expect_equal(max(points$size), 4)
  sub <- dplyr::filter(g, name %in% c("10", "11"))
  again <- ggNetView(sub, layout_reference = out$layout_data, return_layout = TRUE)
  expect_identical(reference_panel(again$plot), reference_panel(ref$plot))
  expected <- reference_points(ref$plot)$size[ref$layout_data$graph_ly_final$name == "10"]
  expect_equal(reference_points(again$plot)$size, rep(expected, 2))
  expect_no_warning(ggplot2::ggplotGrob(again$plot))
  surface <- ggnetview_density(again, node_size = "Degree", grid_size = 18)
  expect_identical(reference_points(surface)$size, reference_points(again$plot)$size)
})

test_that("fixed layouts reject ambiguous input, unknown vertex IDs and motion", {
  g <- make_test_wgcna_graph()
  xy <- data.frame(name = igraph::V(g)$name, x = 1:25, y = -(1:25))
  fixed <- function(x, ...) ggNetView(g, layout_reference = x, ...)
  expect_error(fixed("pack"), "layout_reference")
  expect_error(fixed(xy[-1, ]), "target node.*1")
  expect_error(fixed(rbind(xy, xy[1, ])), "unique")
  expect_error(fixed(transform(xy, name = NA_character_)), "non-empty")
  expect_error(fixed(transform(xy, name = " ")), "non-empty")
  expect_error(fixed(transform(xy, y = Inf)), "finite")
  expect_error(fixed(xy[, c("name", "x")]), "name, x and y")
  expect_error(fixed(xy, layout = "gephi"), "Omit")
  expect_error(fixed(xy, prevent_overlap = TRUE), "fixed")
  expect_error(fixed(xy, node_jitter = TRUE), "fixed")
  expect_error(fixed(xy, scale_radius = 3), "fixed")
  expect_error(fixed(xy, group_by = "pie"), "Pie")
  all_others <- dplyr::filter(g, Modularity == "Others")
  expect_error(ggNetView(all_others, layout_reference = xy, hide_others = TRUE),
               "hide_others")
  bad <- dplyr::mutate(g, name = "a")
  expect_error(ggNetView(bad, layout_reference = xy), "graph_obj.*unique")
})

test_that("references and density share the full grid but only use target nodes", {
  g <- make_test_wgcna_graph()
  ref <- ggNetView(g, "multipartite_linear", node_size = 2, module_label = TRUE,
                   module_label_layout = "above", return_layout = TRUE)
  target <- dplyr::filter(g, Modularity == "M3")
  out <- ggNetView(target, layout_reference = ref, return_layout = TRUE)
  expect_identical(reference_panel(out$plot), reference_panel(ref$plot))
  density <- function(x, ...) ggnetview_density(x, grid_size = 28, return_layout = TRUE, ...)
  whole <- density(ref)
  part <- density(out, node_size = 2, show_edges = TRUE)
  direct <- density(target, layout_reference = ref, node_size = 2, show_edges = TRUE)
  expect_identical(whole$density_data[1:2], part$density_data[1:2])
  expect_false(isTRUE(all.equal(whole$density_data$density, part$density_data$density)))
  expect_identical(part$density_data, direct$density_data)
  expect_identical(part$layout_data$graph_ly_final, out$layout_data$graph_ly_final)
  expect_no_warning(ggplot2::ggplotGrob(part$plot))
  expect_no_warning(ggplot2::ggplotGrob(direct$plot))
})

test_that("an automatic reference freezes the last rendered separation", {
  g <- make_test_wgcna_graph()
  ref <- ggNetView(g, "multipartite_linear", shrink = .08, prevent_overlap = TRUE,
                   node_size = 3, return_layout = TRUE)
  grDevices::pdf(NULL, width = 8, height = 8)
  on.exit(grDevices::dev.off())
  print(ref$plot)
  expected <- ggnetview_density(ref, grid_size = 16, return_layout = TRUE)$layout_data$graph_ly_final
  frozen <- ggNetView(g, layout_reference = ref, return_layout = TRUE)
  expect_identical(frozen$layout_data$graph_ly_final$x, expected$x)
  expect_identical(frozen$layout_data$graph_ly_final$y, expected$y)
  expect_identical(reference_panel(frozen$plot), reference_panel(ref$plot))
})

test_that("multi-link normalizes against one frame before translating to group anchors", {
  g <- make_test_wgcna_graph()
  target <- dplyr::filter(g, Modularity == "M2") %>% dplyr::arrange(dplyr::desc(name))
  ref <- ggNetView(g, "multipartite_linear", return_layout = TRUE)
  for (normalize in c(TRUE, FALSE)) {
    p <- suppressMessages(ggNetView_multi_link(
      graph_obj_list = list(A = g, B = target), layout_reference = ref,
      scale_groups = normalize, group_layout = "row", anchor_dist = 2,
      comparisons = FALSE, module_outline = FALSE
    )$p)
    points <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)
    expect_length(points, 2L)
    a <- points[[1]]$data
    b <- points[[2]]$data
    i <- match(b$name, a$name)
    expect_equal(b$x, a$x[i] + 2)
    expect_equal(b$y, a$y[i])
    expect_no_warning(ggplot2::ggplotGrob(p))
  }
})

test_that("ggNetView_multi forwards a shared coordinate table to both panels", {
  set.seed(88)
  m <- matrix(stats::rnorm(6 * 24), 6, dimnames = list(letters[1:6], paste0("s", 1:24)))
  groups <- data.frame(Sample = colnames(m), Group = rep(c("a", "b"), each = 12))
  xy <- data.frame(name = rev(rownames(m)), x = 1:6, y = c(1, 2, 1, 2, 1, 2))
  p <- ggNetView_multi(m, groups, method = "cor", r.threshold = 0, p.threshold = 1,
                       proc = "none", layout_reference = xy)
  for (i in 1:2) {
    pts <- Filter(function(l) inherits(l$geom, "GeomPoint"), p[[i]]$layers)[[1]]$data
    expect_identical(pts$x, xy$x[match(pts$name, xy$name)])
    expect_identical(pts$y, xy$y[match(pts$name, xy$name)])
  }
})

test_that("a filtered-out group keeps the reference panel and cannot supply density", {
  g <- make_test_wgcna_graph()
  ref <- ggNetView(g, "pack", return_layout = TRUE)
  blank <- dplyr::filter(g, FALSE)
  out <- ggNetView(blank, layout_reference = ref, return_layout = TRUE)
  expect_identical(reference_panel(out$plot), reference_panel(ref$plot))
  expect_equal(nrow(out$layout_data$graph_ly_final), 0L)
  expect_equal(nrow(out$layout_data$ggplot_data$ggplot_edge_df), 0L)
  expect_match(out$plot$labels$title, "Node = 0")
  expect_no_warning(ggplot2::ggplotGrob(out$plot))
  expect_error(ggnetview_density(out), "at least one retained node")
  for (compare in c(TRUE, FALSE)) {
    expect_no_warning({
      p <- suppressMessages(ggNetView_multi_link(
        graph_obj_list = list(A = g, B = blank), layout_reference = ref,
        comparisons = compare, group_layout = "row"
      )$p)
      ggplot2::ggplotGrob(p)
    })
  }
})

test_that("multiple empty groups retain their shared limits", {
  set.seed(103)
  m <- matrix(stats::rnorm(6 * 24), 6, dimnames = list(letters[1:6], paste0("s", 1:24)))
  groups <- data.frame(Sample = colnames(m), Group = rep(c("a", "b"), each = 12))
  xy <- data.frame(name = rownames(m), x = 1:6, y = 6:1)
  p <- ggNetView_multi(m, groups, method = "cor", r.threshold = 1, p.threshold = 0,
                       proc = "none", layout_reference = xy)
  expect_identical(reference_panel(p[[1]]), reference_panel(p[[2]]))
  expect_no_warning(ggplot2::ggplotGrob(p[[1]]))
})
