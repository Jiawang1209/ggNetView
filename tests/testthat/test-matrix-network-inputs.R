.matrix_input_fixture <- function() {
  .ggnv_local_seed(612)
  matrix(sample.int(12, 6 * 18, replace = TRUE), nrow = 6,
         dimnames = list(LETTERS[1:6], paste0("s", 1:18)))
}

test_that("individual transforms follow aligned samples, named inputs and source labels", {
  x <- .matrix_input_fixture()
  a <- x[1:2, ]
  b <- x[3:4, 18:1]
  c3 <- x[5:6, 16:2]
  g <- suppressMessages(build_graph_from_multi_mat(a, b, soil = c3,
    transfrom.method = c(soil = "log10", mat2 = "none", mat1 = "log2")))
  info <- get_info_from_graph(g)
  v <- info$node_info
  expect_equal(v$matrix_source[match(LETTERS[1:6], v$name)], rep(c("mat1", "mat2", "soil"), each = 2))
  e <- info$edge_info
  transformed <- rbind(log2(a + 1), x[3:4, ], log10(x[5:6, ] + 1))[, 2:16]
  expect_equal(e$correlation, stats::cor(t(transformed))[cbind(e$from, e$to)])
  expect_equal(e$p_value, igraph::E(g)$p_value)
  expect_equal(e$p_adjusted, igraph::E(g)$p_adjusted)
  expect_no_error(ggplot2::ggplot_build(ggNetView(g, layout = "circle", node_fill = "matrix_source")))

  ann <- data.frame(name = LETTERS[4:1], Modularity = c("X", "Y", "Y", "X"),
                    matrix_source = "original", matrix_source_annotation = "also original")
  h <- suppressMessages(build_graph_from_double_mat_with_module(
    a, b, ann, FALSE, 15, 17, transfrom.method = c("none", "ln")))
  v <- igraph::as_data_frame(h, what = "vertices")
  expect_equal(as.character(v$Modularity), ann$Modularity[match(v$name, ann$name)])
  expect_equal(v$matrix_source, ifelse(v$name %in% rownames(a), "mat1", "mat2"))
  expect_true(all(v$matrix_source_annotation == "also original"))
  expect_true(all(v$matrix_source_annotation_1 == "original"))
  e <- igraph::as_data_frame(h)
  expected <- stats::cor(t(rbind(a, log(1 + x[3:4, ]))))
  expect_equal(e$correlation, expected[cbind(e$from, e$to)])
})

test_that("filtered graphs can be empty with intact node and edge schemas", {
  x <- .matrix_input_fixture()
  ann <- data.frame(name = rownames(x), Modularity = rep(letters[1:3], each = 2))
  for (build in list(build_graph_from_double_mat, build_graph_from_double_mat_with_module,
                     build_graph_from_multi_mat)) {
    g <- suppressMessages(build(x[1:3, ], x[4:6, ], node_annotation = ann, p.threshold = 0))
    expect_s3_class(g, "tbl_graph")
    expect_equal(igraph::vcount(g), 0L)
    expect_equal(igraph::ecount(g), 0L)
    info <- get_info_from_graph(g)
    expect_true(all(c("Modularity", "matrix_source", "Degree", "Strength") %in% names(info$node_info)))
    expect_identical(info$edge_info$corr_direction, character())
    expect_identical(info$edge_info$p_adjusted, numeric())
    expect_identical(info$edge_info$p_value, numeric())
  }
})

test_that("shared and per-matrix rarefaction preserve the caller's random stream", {
  x <- .matrix_input_fixture()
  x[, 1] <- 1L
  build <- function(transforms) suppressMessages(build_graph_from_double_mat(
    x[1:3, ], x[4:6, ], seed = 24, transfrom.method = transforms))
  set.seed(331)
  before <- .Random.seed
  first <- build("rrarefy")
  expect_identical(before, .Random.seed)
  expect_equal(igraph::as_data_frame(first), igraph::as_data_frame(build(rep("rrarefy", 2))))
  set.seed(24)
  left <- apply_transform_method(x[1:3, ], "rrarefy_relative")
  e <- igraph::as_data_frame(build(c("rrarefy_relative", "none")))
  expected <- stats::cor(t(rbind(left, x[4:6, ])))
  expect_equal(e$correlation, expected[cbind(e$from, e$to)])
})

test_that("old positional calls and logical matrices retain their behavior", {
  m <- .matrix_input_fixture() > 6
  pos <- suppressMessages(build_graph_from_double_mat(m[1:3, ], m[4:6, ], "Walktrap",
                                                     NULL, FALSE, Inf, 42))
  expect_equal(igraph::ecount(pos), 9L)
  expect_false("Others" %in% igraph::V(pos)$modularity3)
  e <- igraph::as_data_frame(pos)
  expect_equal(e$correlation, stats::cor(t(m))[cbind(e$from, e$to)])
  zero <- suppressMessages(build_graph_from_multi_mat(m[1:2, ], m[3:4, ], m[5:6, ], top_modules = 0))
  expect_true(all(igraph::V(zero)$modularity3 == "Others"))
  expect_setequal(igraph::V(zero)$matrix_source, c("mat1", "mat2", "mat3"))
})

test_that("different components can be clustered after strong correlation filtering", {
  x <- .matrix_input_fixture()
  y <- x[1:2, ]
  rownames(y) <- c("Y1", "Y2")
  g <- suppressMessages(build_graph_from_double_mat(x[1:2, ], y,
    r.threshold = .99, module.method = "Spinglass"))
  expect_equal(igraph::ecount(g), 2L)
  expect_length(unique(igraph::V(g)$modularity3), 2L)
})

test_that("invalid matrix options fail before inference", {
  x <- .matrix_input_fixture()
  build <- function(...) build_graph_from_double_mat(x[1:2, ], x[3:4, ], ...)
  expect_error(build(transfrom.method = c("none", "log2", "ln")), "transfrom.method")
  expect_error(build(transfrom.method = c(a = "scale", b = "none")), "transfrom.method")
  expect_error(build(transfrom.method = "invalid"), "transfrom.method")
  expect_error(build(r.threshold = -.1), "r.threshold")
  expect_error(build(p.threshold = 2), "p.threshold")
  expect_error(build(p.threshold = NA_real_), "p.threshold")
  expect_error(build(sparcc_R = 0), "sparcc_R")
  expect_error(build(edge_scope = "invalid"), "cross")
  expect_error(build(proc = "invalid"), "holm")
  expect_error(build(method = "invalid"), "WGCNA")
  expect_error(build_graph_from_double_mat_with_module(x[1:2, ], x[3:4, ]), "Modularity")
  expect_error(build_graph_from_multi_mat(x[1:2, ], x[3:4, ], third = x[1:2, ]), "Duplicated")
})

test_that("directed spin glass retains the original reciprocal graph for inference", {
  x <- .matrix_input_fixture()
  g <- suppressMessages(build_graph_from_multi_mat(x[1:2, ], x[3:4, ], x[5:6, ],
    module.method = "Spinglass", directed = TRUE, seed = 52))
  e <- igraph::as_data_frame(g)
  expect_equal(nrow(e), 24L)
  # Recreate the pre-module vertex order and compare co-membership by ID.
  reference <- igraph::graph_from_data_frame(e[c("from", "to", "weight")],
    directed = TRUE, vertices = data.frame(name = rownames(x)))
  reference <- igraph::simplify(reference)
  set.seed(52)
  expected <- igraph::membership(igraph::cluster_spinglass(reference))
  observed <- igraph::V(g)$modularity3[match(rownames(x), igraph::V(g)$name)]
  expect_identical(outer(observed, observed, "=="), unname(outer(expected, expected, "==")))
})

test_that("double directed graphs distinguish cross-matrix and within-matrix edges", {
  x <- .matrix_input_fixture()
  g <- suppressMessages(build_graph_from_double_mat(x[1:2, ], x[3:4, ], directed = TRUE,
    edge_scope = "all", proc = "bonferroni"))
  e <- igraph::as_data_frame(g)
  expect_setequal(paste0(e$from, e$to), c("AB", "BA", "CD", "DC", "AC", "AD", "BC", "BD"))
  expect_equal(e$p_adjusted, pmin(1, e$p_value * 6))
})
