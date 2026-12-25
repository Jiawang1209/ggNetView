.deep_module_fixture <- function() {
  ig <- igraph::disjoint_union(igraph::make_full_graph(5), igraph::make_full_graph(4))
  igraph::V(ig)$name <- paste0("N", 1:9)
  igraph::V(ig)$Modularity <- rep(c("A", "B"), c(5, 4))
  igraph::V(ig)$Category <- rep(c("first", "second", "third"), 3)
  graph <- suppressMessages(build_graph_from_igraph(ig))
  set.seed(22)
  env <- as.data.frame(matrix(rnorm(40 * 6), 40, 6,
    dimnames = list(paste0("s", 1:40), paste0("E", 1:6))))
  env$E2 <- .4 * env$E1 + sqrt(1 - .4^2) * env$E2
  set.seed(4)
  otu <- matrix(runif(9 * 40, 1, 5), 9,
    dimnames = list(igraph::V(graph)$name, rownames(env)))
  list(graph_obj = graph, env = env, otu_mat = otu, env_select = list(E = 1:6),
    orientation = "top_right", layout = "circle", module_label = FALSE)
}
.deep_module_plot <- function(args, ...) suppressMessages(do.call(ggnetview_modularity_heatmaps, utils::modifyList(args, list(...), keep.null = TRUE)))
.deep_module_links <- function(p) {
  ls <- Filter(function(l) is.data.frame(l$data) && "sig_strength" %in% names(l$data), p$layers)
  do.call(rbind, lapply(ls, `[[`, "data"))
}
.deep_module_network_points <- function(p) {
  i <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint") &&
    is.data.frame(l$data) && "Degree" %in% names(l$data), logical(1)))
  built <- ggplot2::ggplot_build(p)
  built$data[[i]]
}
.deep_module_network_edges <- function(p) {
  Filter(function(l) is.data.frame(l$data) && "from_x" %in% names(l$data), p$layers)
}

test_that("S01 module heatmap orientation retains the same raw pair p value", {
  args <- .deep_module_fixture()
  expected <- stats::cor.test(args$env$E1, args$env$E2)$p.value
  for (orientation in c("top_right", "top_left", "bottom_right", "bottom_left")) {
    p <- .deep_module_plot(args, orientation = orientation)[[1]]
    tile <- Filter(function(l) inherits(l$geom, "GeomTile"), p$layers)[[1]]$data
    pair <- tile[(as.character(tile$ID) == "E1" & as.character(tile$Type) == "E2") |
      (as.character(tile$ID) == "E2" & as.character(tile$Type) == "E1"), ]
    expect_equal(nrow(pair), 1L)
    expect_equal(pair$Pvalue, expected, tolerance = 1e-12)
    expect_equal(pair$p_signif, "***")
  }
})

test_that("S02 overlapping module heatmap blocks retain one target per statistic", {
  args <- .deep_module_fixture()
  args$env_select <- list(East = 1:3, West = 1:3)
  args$orientation <- c("top_right", "bottom_left")
  p <- .deep_module_plot(args)
  links <- .deep_module_links(p[[1]])
  expect_equal(nrow(links), nrow(p[[3]]))
  expect_true(all(links$x_to[links$env_block == "East"] > 0))
  expect_true(all(links$x_to[links$env_block == "West"] < 0))
  expect_equal(anyDuplicated(links[c("ID", "Type", "env_block", "spec_block")]), 0L)
})

test_that("PF06 module heatmap node ranges control the final central network", {
  args <- .deep_module_fixture()
  p <- .deep_module_plot(args, node_size_range = c(2, 4))[[1]]
  expect_equal(range(.deep_module_network_points(p)$size), c(2, 4))
  p2 <- .deep_module_plot(args, node_size_range = c(10, 20))[[1]]
  expect_equal(range(.deep_module_network_points(p2)$size), c(10, 20))
  defaults <- .deep_module_plot(args)[[1]]
  expect_equal(unique(.deep_module_network_points(defaults)$size), 3)
  expect_equal(unique(.deep_module_network_points(defaults)$alpha), .9)
})

test_that("PF06 module heatmap honors show edges and final constant node styling", {
  args <- .deep_module_fixture()
  p <- .deep_module_plot(args, show_edges = FALSE, node_size = 7,
    node_alpha = .4, node_fill = "orange", node_shape = 22)[[1]]
  expect_length(.deep_module_network_edges(p), 0L)
  expect_null(p$labels$title)
  nodes <- .deep_module_network_points(p)
  expect_equal(unique(nodes$size), 7)
  expect_equal(unique(nodes$alpha), .4)
  expect_equal(unique(nodes$fill), "orange")
  expect_equal(unique(nodes$shape), 22)
})

test_that("PF06 module heatmap honors final edge styling and mapped categorical fills", {
  args <- .deep_module_fixture()
  p <- .deep_module_plot(args, edge_color = "purple", edge_alpha = .7,
    edge_width = 2, edge_linetype = 2, node_fill = "Category",
    node_fill_values = c(first = "red", second = "blue", third = "green"))[[1]]
  edges <- .deep_module_network_edges(p)
  expect_length(edges, 1L)
  i <- which(vapply(p$layers, function(l) is.data.frame(l$data) && "from_x" %in% names(l$data), logical(1)))
  edge <- ggplot2::ggplot_build(p)$data[[i]]
  expect_equal(unique(edge$colour), "purple")
  expect_equal(unique(edge$alpha), .7)
  expect_equal(unique(edge$linewidth), 2)
  expect_equal(unique(edge$linetype), 2)
  expect_setequal(.deep_module_network_points(p)$fill, c("red", "blue", "green"))
})

test_that("PF06 module heatmap forwards label grouping and isolates width scales", {
  args <- .deep_module_fixture()
  p <- .deep_module_plot(args, group_by = "Category", node_label = "top1",
    edge_width = "weight", edge_width_range = c(.3, .9))[[1]]
  labels <- Filter(function(l) is.data.frame(l$data) && "Category" %in% names(l$data) &&
    inherits(l$geom, "GeomText"), p$layers)
  expect_length(labels, 1L)
  expect_equal(nrow(labels[[1]]$data), 3L)
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("PF14 module representatives include Others only when requested", {
  args <- .deep_module_fixture()
  igraph::V(args$graph_obj)$Modularity <- c(rep("A", 5), rep("Others", 4))
  for (fun in list(ggNetView:::get_module_eigengene, ggNetView:::get_module_abundance)) {
    included <- fun(args$otu_mat, args$graph_obj, exclude_others = FALSE)
    excluded <- fun(args$otu_mat, args$graph_obj)
    expect_setequal(names(included), c("A", "Others"))
    expect_identical(names(excluded), "A")
    expect_equal(rownames(included), colnames(args$otu_mat))
  }
  expected <- colSums(args$otu_mat[igraph::V(args$graph_obj)$name[igraph::V(args$graph_obj)$Modularity == "Others"], , drop = FALSE])
  expect_equal(ggNetView:::get_module_abundance(args$otu_mat, args$graph_obj, exclude_others = FALSE)$Others, unname(expected))
})


test_that("module heatmap single quadrant does not reduce an absent half plane", {
  args <- .deep_module_fixture()
  expect_warning(.deep_module_plot(args, HeatmapLabelOrient = 45), NA)
})

test_that("PF06 nullable size range preserves the wrapper default network", {
  p <- .deep_module_plot(.deep_module_fixture(), node_size_range = NULL)[[1]]
  expect_equal(unique(.deep_module_network_points(p)$size), 3)
  expect_null(p$labels$title)
})

test_that("PF06 explicit grouping controls the final module label groups", {
  p <- .deep_module_plot(.deep_module_fixture(), group_by = "Category", module_label = TRUE)[[1]]
  labels <- Filter(function(l) inherits(l$geom, "GeomTextRepel"), p$layers)
  expect_length(labels, 1L)
  expect_equal(nrow(labels[[1]]$data), 3L)
  expect_setequal(as.character(labels[[1]]$data$Category), c("first", "second", "third"))
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("PF06 appearance options preserve historical module outline defaults", {
  polygon <- function(p) {
    index <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPolygon") &&
      !inherits(l$geom, "GeomMarkCircle"), logical(1)))
    expect_length(index, 1L)
    data <- ggplot2::ggplot_build(p)$data[[index]]
    expect_gt(nrow(data), 0L)
    fields <- c("x", "y", "group", "fill", "colour", "linewidth", "linetype", "alpha")
    stats::setNames(lapply(fields, function(field) {
      data[[grep(paste0("^", field, "($|_ggnewscale_)"), names(data), value = TRUE)[1L]]]
    }), fields)
  }
  args <- .deep_module_fixture()
  ig <- igraph::disjoint_union(igraph::make_full_graph(15), igraph::make_full_graph(12))
  igraph::V(ig)$name <- paste0("N", 1:27)
  igraph::V(ig)$Modularity <- rep(c("A", "B"), c(15, 12))
  args$graph_obj <- suppressMessages(build_graph_from_igraph(ig, use_existing_modules = TRUE))
  withr::local_seed(44)
  args$otu_mat <- matrix(runif(27 * nrow(args$env), 1, 5), 27,
    dimnames = list(igraph::V(ig)$name, rownames(args$env)))
  args$layout <- "fr"
  args$module_outline <- TRUE
  args$network_outline <- TRUE
  network_order <- function(p) {
    kinds <- vapply(p$layers, function(layer) {
      if ("from_x" %in% names(layer$data)) return("edges")
      if (inherits(layer$geom, "GeomMarkCircle")) return("network_outline")
      if (inherits(layer$geom, "GeomPolygon")) return("module_outline")
      if (inherits(layer$geom, "GeomPoint") && "Degree" %in% names(layer$data)) return("nodes")
      "other"
    }, character(1))
    unname(kinds[kinds != "other"])
  }
  for (method in c("mascarade", "spline", "kde")) {
    for (style in list(list(), list(module_outline_width = 2.5,
      module_outline_linetype = 3, module_outline_bandwidth = .8))) {
      baseline <- do.call(.deep_module_plot, c(list(args),
        list(module_outline_method = method), style))[[1]]
      reused <- do.call(.deep_module_plot, c(list(args),
        list(module_outline_method = method, node_jitter = FALSE), style))[[1]]
      expect_equal(polygon(reused), polygon(baseline), tolerance = 1e-12)
      expect_equal(network_order(reused), network_order(baseline))
      points <- Filter(function(layer) inherits(layer$geom, "GeomPoint") &&
        "Degree" %in% names(layer$data), reused$layers)[[1L]]
      fill_aesthetic <- grep("^fill($|_ggnewscale_)", names(points$mapping), value = TRUE)
      expect_false(any(fill_aesthetic %in% ggplot2::ggplot_build(reused)$plot$guides$aesthetics))
    }
  }
})

test_that("PF06 module fill legends stay hidden without hiding other attributes", {
  active_point_guide <- function(p, aesthetic) {
    point <- Filter(function(layer) inherits(layer$geom, "GeomPoint") &&
      "Degree" %in% names(layer$data), p$layers)[[1L]]
    keys <- grep(paste0("^", aesthetic, "($|_ggnewscale_)"), names(point$mapping), value = TRUE)
    any(keys %in% ggplot2::ggplot_build(p)$plot$guides$aesthetics)
  }
  args <- .deep_module_fixture()
  solid <- .deep_module_plot(args, node_shape = 16)[[1L]]
  expect_false(active_point_guide(solid, "colour"))
  border <- .deep_module_plot(args, node_color = "Category")[[1L]]
  expect_false(active_point_guide(border, "fill"))
  expect_true(active_point_guide(border, "colour"))
  category <- .deep_module_plot(args, node_shape = 16, node_fill = "Category")[[1L]]
  expect_true(active_point_guide(category, "colour"))
})

test_that("PF06 a standalone module palette remains a valid wrapper call", {
  p <- NULL
  expect_no_error(p <- .deep_module_plot(.deep_module_fixture(),
    node_fill_values = c(A = "red", B = "blue"))[[1L]])
  if (!is.null(p)) {
    nodes <- .deep_module_network_points(p)
    fill <- grep("^fill($|_ggnewscale_)", names(nodes), value = TRUE)
    expect_setequal(nodes[[fill]], c("red", "blue"))
  }
})
