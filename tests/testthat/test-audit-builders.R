audit_builder_mats <- function() {
  set.seed(732)
  a <- matrix(stats::rnorm(60), 3,
              dimnames = list(paste0("A", 1:3), paste0("S", 1:20)))
  b <- a
  rownames(b) <- paste0("B", 1:3)
  list(a = a, b = b)
}

audit_edge_values <- function(g, attr = "correlation") {
  ed <- igraph::as_data_frame(g, what = "edges")
  key <- vapply(seq_len(nrow(ed)), function(i) {
    paste(sort(c(ed$from[i], ed$to[i])), collapse = ":")
  }, character(1))
  sort(stats::setNames(ed[[attr]], key))
}

test_that("double builders align sample IDs before computing correlations", {
  x <- audit_builder_mats()
  annot <- data.frame(name = c(rownames(x$a), rownames(x$b)), Modularity = "known")
  for (builder in list(build_graph_from_double_mat, build_graph_from_double_mat_with_module)) {
    a <- suppressMessages(builder(x$a, x$b, node_annotation = annot))
    b <- suppressMessages(builder(x$a, x$b[, 20:1], node_annotation = annot))
    expect_equal(audit_edge_values(b), audit_edge_values(a), tolerance = 1e-12)
  }
})

test_that("double builders clearly reject ambiguous and mismatched sample IDs", {
  x <- audit_builder_mats()
  annot <- data.frame(name = c(rownames(x$a), rownames(x$b)), Modularity = "known")
  for (builder in list(build_graph_from_double_mat, build_graph_from_double_mat_with_module)) {
    duplicate <- x$b
    colnames(duplicate)[2] <- colnames(duplicate)[1]
    mismatch <- x$b
    colnames(mismatch)[2] <- "unknown"
    expect_error(builder(x$a, duplicate, node_annotation = annot), "[Dd]uplicate.*sample")
    expect_error(builder(x$a, mismatch, node_annotation = annot), "[Ss]ample.*match")
    # Old positional calls with no sample IDs remain valid.
    nameless <- x$b
    colnames(nameless) <- NULL
    expect_equal(audit_edge_values(suppressMessages(builder(x$a, nameless, node_annotation = annot))),
                 audit_edge_values(suppressMessages(builder(x$a, x$b, node_annotation = annot))))
  }
})

test_that("multi-matrix undirected correlations occur once without doubling", {
  x <- audit_builder_mats()
  g <- suppressMessages(build_graph_from_multi_mat(x$a, x$b))
  expected <- as.vector(stats::cor(t(x$a), t(x$b)))
  expect_equal(sort(igraph::E(g)$correlation), sort(expected), tolerance = 1e-12)
  expect_equal(igraph::ecount(g), 9L)
})

test_that("centered nonzero rows survive builder and grouped visualization", {
  a <- c(-3, -2, -1, 1, 2, 3)
  mat <- rbind(A = a, B = a * 2, C = a + 10, D = a * 2 + 10, zero = 0)
  colnames(mat) <- paste0("S", seq_along(a))
  args <- list(method = "cor", proc = "none", r.threshold = 0.8, p.threshold = 1)
  g <- suppressMessages(do.call(build_graph_from_mat, c(list(mat = mat), args)))
  expect_setequal(igraph::V(g)$name, c("A", "B", "C", "D"))
  p <- suppressMessages(do.call(ggNetView_multi, c(list(
    mat = mat, group_info = data.frame(Sample = colnames(mat), Group = "group"),
    layout = "circle"), args)))
  plotted_names <- unlist(lapply(p[[1]]$layers, function(layer) {
    if (is.data.frame(layer$data) && "name" %in% names(layer$data)) layer$data$name
  }), use.names = FALSE)
  expect_setequal(unique(plotted_names), c("A", "B", "C", "D"))
})

test_that("SparCC builder applies declared multiplicity adjustment", {
  set.seed(20)
  a <- matrix(stats::rpois(6 * 30, 5), 6,
              dimnames = list(paste0("F", 1:6), paste0("S", 1:30)))
  p <- sparcc_pvalue_rcpp(t(a), R = 20, seed = 3)
  q <- ggNetView:::.ggnv_adjust_p_matrix(p, "bonferroni")
  raw <- suppressMessages(build_graph_from_mat(a, method = "SPARCC", proc = "none",
    r.threshold = 0, p.threshold = 0.5, sparcc_R = 20, seed = 3))
  adjusted <- suppressMessages(build_graph_from_mat(a, method = "SPARCC", proc = "bonferroni",
    r.threshold = 0, p.threshold = 0.5, sparcc_R = 20, seed = 3))
  expect_equal(igraph::ecount(raw), sum(p[upper.tri(p)] <= 0.5, na.rm = TRUE))
  expect_equal(igraph::ecount(adjusted), sum(q[upper.tri(q)] <= 0.5, na.rm = TRUE))
  expect_lt(igraph::ecount(adjusted), igraph::ecount(raw))
})

test_that("adjacency export uses magnitude weights and explicit node activation", {
  ig <- igraph::graph_from_data_frame(data.frame(from = c("A", "B"),
    to = c("B", "C"), weight = c(0.1, 0.9)), directed = FALSE)
  g <- tidygraph::as_tbl_graph(ig)
  expected <- as.matrix(igraph::as_adjacency_matrix(ig, attr = "weight"))
  expect_equal(get_graph_adjacency(g), expected)
  expect_equal(get_graph_adjacency(tidygraph::activate(g, edges)), expected)
  ig <- igraph::delete_edge_attr(ig, "weight")
  expect_equal(get_graph_adjacency(tidygraph::as_tbl_graph(ig)),
               as.matrix(igraph::as_adjacency_matrix(ig)))
})

test_that("tied rank fusion keeps supported edges and leaves absent edges zero", {
  a <- matrix(1, 4, 4, dimnames = list(LETTERS[1:4], LETTERS[1:4]))
  diag(a) <- 0
  for (algorithm in c("borda", "rrf", "rra")) {
    g <- suppressMessages(build_graph_from_consensus(list(a, a),
      rank_fusion_algorithm = algorithm, threshold = 0.5))
    expect_equal(igraph::ecount(g), 6L)
    expect_equal(igraph::E(g)$correlation, rep(1, 6))
    empty <- suppressMessages(build_graph_from_consensus(list(a * 0, a * 0),
      rank_fusion_algorithm = algorithm))
    expect_equal(igraph::ecount(empty), 0L)
  }
})

test_that("igraph builder normalizes signed weights and retains valid edge metadata", {
  ig <- igraph::graph_from_data_frame(data.frame(from = c("A", "B", "A"),
    to = c("B", "C", "C"), weight = c(-0.8, 0.3, 0.6)), directed = FALSE)
  g <- suppressMessages(build_graph_from_igraph(ig))
  expect_equal(audit_edge_values(g), audit_edge_values(ig, "weight"))
  expect_equal(sort(igraph::E(g)$weight), c(0.3, 0.6, 0.8))
  expect_equal(sum(igraph::E(g)$corr_direction == "Negative"), 1L)
  igraph::E(ig)$weight <- abs(igraph::E(ig)$weight)
  igraph::E(ig)$correlation <- c(-0.7, 0.2, 0.5)
  igraph::E(ig)$corr_direction <- c("Negative", "Positive", "Positive")
  igraph::V(ig)$Modularity <- c("known", "known", "other")
  g <- suppressMessages(build_graph_from_igraph(ig))
  expect_equal(audit_edge_values(g), audit_edge_values(ig))
  expect_equal(sort(igraph::E(g)$corr_direction), sort(igraph::E(ig)$corr_direction))
  expect_equal(as.character(igraph::V(g)$Modularity),
               as.character(igraph::V(ig)$Modularity[match(igraph::V(g)$name, igraph::V(ig)$name)]))
})
