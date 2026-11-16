deep_plot_fixture <- function() {
  ig <- igraph::disjoint_union(
    igraph::make_star(4, mode = "undirected"), igraph::make_ring(3)
  )
  igraph::V(ig)$name <- LETTERS[seq_len(igraph::vcount(ig))]
  igraph::V(ig)$Modularity <- rep(c("A", "B"), c(4, 3))
  igraph::E(ig)$weight <- 1
  suppressMessages(build_graph_from_igraph(ig, use_existing_modules = TRUE))
}

deep_edge_keys <- function(from, to) {
  sort(vapply(seq_along(from), function(i) {
    paste(sort(c(from[i], to[i])), collapse = ":")
  }, character(1)))
}

test_that("multi-link retains nonzero centered variables (PF01)", {
  v <- c(-2, -1, 1, 2)
  m <- rbind(a = v, b = 2 * v, c = v^2, d = v^2 + 2)
  colnames(m) <- paste0("S", seq_len(ncol(m)))
  groups <- data.frame(Sample = colnames(m), Group = "one")
  args <- list(method = "cor", r.threshold = .5, p.threshold = 1, proc = "none")
  direct <- suppressWarnings(suppressMessages(do.call(build_graph_from_mat,
    c(list(mat = m), args))))
  out <- suppressWarnings(suppressMessages(do.call(ggNetView_multi_link,
    c(list(mat = m, group_info = groups, layout = "circle", comparisons = FALSE), args))))
  expect_setequal(igraph::V(out$graph$one)$name, igraph::V(direct)$name)
  expect_setequal(igraph::V(out$graph$one)$name, rownames(m))
})

test_that("adjacent layouts preserve named edge identities after node sorting (PF02)", {
  g <- tidygraph::arrange(deep_plot_fixture(), dplyr::desc(name))
  out <- suppressWarnings(ggNetView(g, layout = "circle",
    layout_module = "adjacent", return_layout = TRUE))
  expected <- igraph::as_edgelist(out$layout_data$graph_obj, names = TRUE)
  actual <- out$layout_data$ggplot_data$ggplot_edge_df
  expect_equal(deep_edge_keys(actual$from_id, actual$to_id),
    deep_edge_keys(expected[, 1], expected[, 2]))
  nodes <- out$layout_data$graph_ly_final
  expect_equal(actual$from_x, nodes$x[match(actual$from_id, nodes$name)])
  expect_equal(actual$to_y, nodes$y[match(actual$to_id, nodes$name)])
})

test_that("rectangle rings cover all four sides (PF03)", {
  g <- tidygraph::as_tbl_graph(igraph::make_full_graph(8))
  d <- create_layout_rectangle(g, node_add = 7, r = 1, ratio = 1.5)[-1, ]
  expect_true(any(abs(d$x + 1.5) < 1e-9))
  expect_true(any(abs(d$x - 1.5) < 1e-9))
  expect_true(any(abs(d$y + 1) < 1e-9))
  expect_true(any(abs(d$y - 1) < 1e-9))
})

test_that("logical scale FALSE does not collapse star coordinates (PF04)", {
  g <- deep_plot_fixture()
  out <- ggNetView(g, layout = "star_concentric", scale = FALSE, return_layout = TRUE)
  d <- out$layout_data$graph_ly_final
  expect_equal(nrow(d), igraph::vcount(g))
  expect_equal(nrow(unique(d[c("x", "y")])), nrow(d))
  expect_true(all(is.finite(d$x) & is.finite(d$y)))
})

test_that("multi-link respects custom node fill and outline grouping (PF05)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Category = rep(c("X", "Y", "Z"), length.out = 7))
  p <- suppressMessages(ggNetView_multi_link(graph_obj_list = list(one = g),
    layout = "circle", comparisons = FALSE, node_fill = "Category", group_by = "Category",
    node_fill_values = c(X = "red", Y = "blue", Z = "green")))$p
  built <- ggplot2::ggplot_build(p)
  points <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))
  expect_setequal(built$data[[points]]$fill, c("red", "blue", "green"))
  circles <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomMarkCircle"), logical(1)))
  expect_equal(length(unique(built$data[[circles]]$group)), 3L)
})

test_that("magnified modules inherit the effective custom full palette (PF07)", {
  g <- deep_plot_fixture()
  for (layout in c("same", "circle")) {
    p <- ggnetview_subgraph(g, "B", full_layout = "circle", sub_layout = layout,
      full_args = list(node_fill_values = c(A = "red", B = "blue")), arrow = FALSE)
    points <- Filter(function(d) "fill" %in% names(d) && nrow(d) == 3,
      ggplot2::ggplot_build(p)$data)
    expect_equal(length(points), 1L)
    expect_setequal(points[[1]]$fill, "blue")
  }
})

test_that("non-module full palettes do not recolour magnified modules (PF07)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Category = rep(c("X", "Y", "Z"), length.out = 7))
  expected <- unname(get_palette(c("A", "B"))["B"])
  for (layout in c("same", "circle")) {
    p <- ggnetview_subgraph(g, "B", full_layout = "circle", sub_layout = layout,
      full_args = list(node_fill = "Category",
        node_fill_values = c(X = "red", Y = "blue", Z = "green")), arrow = FALSE)
    points <- Filter(function(d) "fill" %in% names(d) && nrow(d) == 3,
      suppressWarnings(ggplot2::ggplot_build(p))$data)
    expect_length(points, 1L)
    expect_setequal(points[[1]]$fill, expected)
  }
})

test_that("multi-network wrappers accept numeric group labels (PF08)", {
  set.seed(3)
  mat <- matrix(rnorm(4 * 16), 4,
    dimnames = list(paste0("N", 1:4), paste0("S", 1:16)))
  groups <- data.frame(Sample = colnames(mat), Group = rep(c(10, 20), each = 8))
  p <- suppressWarnings(suppressMessages(ggNetView_multi(mat, groups, method = "cor",
    r.threshold = 0, p.threshold = 1, layout = "circle")))
  expect_s3_class(p, "patchwork")
  expect_length(p$patches$plots, 1L)
})

test_that("custom grouping drives all module text placement strategies (PF09)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Category = rep(c("X", "Y", "Z"), length.out = 7))
  for (placement in c("two_column", "two_column_follow", "label_circle")) {
    p <- ggNetView(g, layout = "circle", group_by = "Category",
      module_label = TRUE, module_label_layout = placement)
    lab <- Filter(function(l) "label" %in% names(l$mapping), p$layers)[[1]]$data
    expect_setequal(lab$.label_text, paste0("Modularity", c("X", "Y", "Z")))
    expect_equal(nrow(lab), 3L)
  }
})

test_that("multi-link optional layout branches do not require direction metadata (PF10)", {
  g <- deep_plot_fixture()
  g <- igraph::delete_edge_attr(g, "corr_direction")
  for (args in list(list(node_jitter = TRUE), list(scale_groups = FALSE))) {
    p <- do.call(ggNetView_multi_link, c(list(graph_obj_list = list(one = g),
      layout = "circle", comparisons = FALSE), args))$p
    expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  }
})

test_that("single-node multi-link groups have finite centered coordinates (PF11)", {
  ig <- igraph::make_empty_graph(1, directed = FALSE)
  igraph::V(ig)$name <- "A"
  g <- suppressMessages(build_graph_from_igraph(ig))
  p <- suppressMessages(ggNetView_multi_link(graph_obj_list = list(one = g, two = g),
    layout = "circle", comparisons = FALSE))$p
  pts <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)
  expect_length(pts, 2L)
  for (l in pts) expect_true(all(is.finite(l$data$x) & is.finite(l$data$y)))
})

test_that("ring layouts reject zero node_add before entering a loop (PF13)", {
  limited <- function(expr) {
    setTimeLimit(elapsed = .25, transient = TRUE)
    on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE))
    force(expr)
  }
  expect_error(limited(create_layout_square(deep_plot_fixture(), node_add = 0)), "node_add")
})

test_that("module summaries can include Others explicitly (PF14)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Modularity = factor(rep(c("A", "Others"), c(4, 3))))
  set.seed(12)
  m <- matrix(runif(7 * 8), 7, dimnames = list(igraph::V(g)$name, paste0("S", 1:8)))
  expect_setequal(colnames(get_module_abundance(m, g, exclude_others = FALSE)), c("A", "Others"))
  expect_setequal(colnames(get_module_eigengene(m, g, exclude_others = FALSE)), c("A", "Others"))
})

test_that("numeric style columns work as discrete shape and linetype mappings (PF15)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Code = rep(1:2, length.out = 7))
  g <- tidygraph::activate(g, edges)
  g <- tidygraph::mutate(g, Style = rep(1:2, length.out = igraph::ecount(g)))
  g <- tidygraph::activate(g, nodes)
  p <- ggNetView(g, layout = "circle", node_shape = "Code", edge_linetype = "Style")
  built <- ggplot2::ggplot_build(p)
  expect_setequal(built$data[[2]]$shape, c(21L, 22L))
  expect_equal(length(unique(built$data[[1]]$linetype)), 2L)
})

test_that("custom group labels share their mapped node palette (PF09)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Category = rep(c("X", "Y", "Z"), length.out = 7))
  p <- ggNetView(g, layout = "circle", group_by = "Category", node_fill = "Category",
    node_fill_values = c(X = "red", Y = "blue", Z = "green"), module_label = TRUE)
  built <- ggplot2::ggplot_build(p)
  index <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1)))
  expect_setequal(built$data[[index]]$colour, c("red", "blue", "green"))
})

test_that("custom group label and leader colours survive module outlines (PF09)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Category = rep(c("X", "Y", "Z"), length.out = 7))
  palette <- c(X = "red", Y = "blue", Z = "green")
  for (placement in c("two_column", "two_column_follow", "label_circle")) {
    p <- ggNetView(g, layout = "circle", group_by = "Category", node_fill = "Category",
      node_fill_values = palette, module_label = TRUE, module_outline = TRUE,
      module_label_layout = placement)
    built <- suppressWarnings(ggplot2::ggplot_build(p))
    labels <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1)))
    expect_setequal(built$data[[labels]]$colour, unname(palette))
    leaders <- which(vapply(p$layers, function(l) {
      inherits(l$geom, "GeomSegment") && "elbow_x" %in% names(l$data)
    }, logical(1)))
    for (index in leaders) {
      expect_equal(built$data[[index]]$colour, unname(palette[as.character(p$layers[[index]]$data$Category)]))
    }
  }
})

test_that("numeric outline groups are discrete independently of numeric node fill (PF05)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Category = rep(1:3, length.out = 7))
  for (fill in c("Modularity", "Category")) {
    p <- suppressMessages(ggNetView_multi_link(graph_obj_list = list(one = g),
      layout = "circle", comparisons = FALSE, group_by = "Category", node_fill = fill))$p
    built <- ggplot2::ggplot_build(p)
    circles <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomMarkCircle"), logical(1)))
    expect_equal(length(unique(built$data[[circles]]$group)), 3L)
  }
})

test_that("numeric custom module labels are rendered as groups (PF09)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Category = rep(1:3, length.out = 7))
  for (placement in c("two_column", "two_column_follow", "label_circle")) {
    p <- ggNetView(g, layout = "circle", group_by = "Category",
      module_label = TRUE, module_label_layout = placement)
    index <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1)))
    expect_equal(nrow(ggplot2::ggplot_build(p)$data[[index]]), 3L)
  }
})

test_that("edge metadata cannot collide with layout coordinate joins (PF02 BF03)", {
  g <- deep_plot_fixture()
  igraph::E(g)$name <- paste0("edge", seq_len(igraph::ecount(g)))
  igraph::E(g)$x <- seq_len(igraph::ecount(g))
  igraph::E(g)$from_x <- "user metadata"
  out <- ggNetView(g, layout = "circle", layout_module = "adjacent", return_layout = TRUE)
  ed <- out$layout_data$ggplot_data$ggplot_edge_df
  expect_equal(ed$name, igraph::E(g)$name)
  expect_equal(ed$x, igraph::E(g)$x)
  expect_true(all(is.finite(ed$from_x)))
  expect_equal(ed$from_x_edge, rep("user metadata", igraph::ecount(g)))
})

test_that("multi-link mapped edge colours survive every curve branch (PF10)", {
  g <- tidygraph::activate(deep_plot_fixture(), edges)
  g <- tidygraph::mutate(g, Channel = rep(c("a", "b"), length.out = igraph::ecount(g)))
  g <- tidygraph::activate(g, nodes)
  for (style in list(list(edge_curve = FALSE),
                    list(edge_curve = TRUE, edge_curve_adaptive = FALSE),
                    list(edge_curve = TRUE, edge_curve_adaptive = TRUE))) {
    p <- do.call(ggNetView_multi_link, c(list(graph_obj_list = list(one = g),
      layout = "circle", comparisons = FALSE, node_jitter = TRUE,
      edge_color = "Channel", edge_color_values = c(a = "red", b = "blue")), style))$p
    expect_no_warning(built <- ggplot2::ggplot_build(p))
    ids <- which(vapply(p$layers, function(l) is.data.frame(l$data) &&
      "Channel" %in% names(l$data), logical(1)))
    actual_colors <- unlist(lapply(built$data[ids], function(d) {
      field <- grep("^colour", names(d), value = TRUE)[1L]
      if (is.na(field)) character() else as.character(d[[field]])
    }))
    expect_setequal(actual_colors, c("red", "blue"))
  }
})

test_that("custom outline groups do not reuse unrelated module-border colours (PF05)", {
  g <- tidygraph::mutate(deep_plot_fixture(), Category = rep(c("X", "Y", "Z"), length.out = 7))
  p <- ggNetView_multi_link(graph_obj_list = list(one = g), layout = "circle", comparisons = FALSE,
    node_fill = "Category", group_by = "Category", node_fill_values = c(X = "red", Y = "blue", Z = "green"),
    node_color_values = c(A = "black", B = "white"))$p
  expect_no_warning(built <- ggplot2::ggplot_build(p))
  ids <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomMarkCircle"), logical(1)))
  expect_equal(length(unique(built$data[[ids]]$colour)), 3L)
})

test_that("group normalization preserves node and edge metadata names (PF05 PF10 BF03)", {
  g <- tidygraph::mutate(deep_plot_fixture(), id = 501:507, scale_v = 101:107,
    xmind = 201:207, Group = rep(c("X", "Y"), length.out = 7))
  igraph::E(g)$scale_v <- 301:306
  igraph::E(g)$xmid <- 401:406
  p <- ggNetView_multi_link(graph_obj_list = list(one = g), layout = "circle",
    comparisons = FALSE, node_fill = "scale_v", edge_color = "scale_v")$p
  point <- Filter(function(l) inherits(l$geom, "GeomPoint"), p$layers)[[1]]$data
  reference <- get_graph_nodes(g)
  ids <- match(point$name, reference$name)
  expect_equal(point$id, reference$id[ids])
  expect_equal(point$scale_v, reference$scale_v[ids])
  expect_equal(point$xmind, reference$xmind[ids])
  expect_equal(point$Group, reference$Group[ids])
  edge <- Filter(function(l) is.data.frame(l$data) && "xmid" %in% names(l$data), p$layers)[[1]]$data
  expect_setequal(edge$scale_v, 301:306)
  expect_setequal(edge$xmid, 401:406)
})
