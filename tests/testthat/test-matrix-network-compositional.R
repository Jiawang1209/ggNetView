# Three strongly associated pairs, both within and across input blocks.
.matrix_counts <- function() {
  set.seed(20)
  x <- matrix(stats::rpois(180, 5), 3)[c(1, 1, 2, 3, 2, 3), ]
  dimnames(x) <- list(LETTERS[1:6], paste0("s", 1:60))
  x
}

# Compare by feature ID even if module sorting reversed an undirected edge.
.check_matrix_edges <- function(g, estimate, keep) {
  edges <- igraph::as_data_frame(g)
  i <- match(edges$from, rownames(estimate))
  j <- match(edges$to, rownames(estimate))
  idx <- pmin(i, j) + (pmax(i, j) - 1L) * nrow(estimate)
  expect_gt(sum(keep), 0)
  expect_equal(sort(idx), which(keep))
  expect_equal(edges$correlation, estimate[idx], tolerance = 1e-10)
  expect_equal(edges$weight, abs(estimate[idx]), tolerance = 1e-10)
  idx
}

test_that("SparCC adjusts the eligible unique pairs before either edge cutoff", {
  skip_if_not_installed("boot")
  x <- .matrix_counts()
  set.seed(3)
  r <- sparcc_matrix_rcpp(t(x))
  p <- sparcc_pvalue_rcpp(t(x), R = 16, seed = 3)
  build <- function(fun, ...) suppressMessages(fun(x[1:3, ], x[4:6, 60:1],
    method = "SPARCC", seed = 3, sparcc_R = 16, proc = "BH", ...))
  cross <- row(p) <= 3 & col(p) > 3
  check <- function(g, eligible, filtered = FALSE) {
    q <- matrix(NA_real_, 6, 6)
    q[eligible] <- stats::p.adjust(p[eligible], "BH")
    keep <- eligible
    if (filtered) keep <- keep & abs(r) >= .005 & !is.na(q) & q < .75
    idx <- .check_matrix_edges(g, r, keep)
    expect_equal(igraph::E(g)$p_value, p[idx])
    expect_equal(igraph::E(g)$p_adjusted, q[idx])
  }
  set.seed(19)
  before <- .Random.seed
  g <- build(build_graph_from_double_mat)
  expect_identical(.Random.seed, before)
  check(g, cross)
  set.seed(42)
  expect_equal(igraph::as_data_frame(build(build_graph_from_double_mat)), igraph::as_data_frame(g))
  ann <- data.frame(name = rownames(x), Modularity = rep(c("left", "right"), each = 3))
  check(build(build_graph_from_double_mat_with_module, node_annotation = ann,
              r.threshold = .005, p.threshold = .75), cross, TRUE)
  check(suppressMessages(build_graph_from_multi_mat(x[1:2, ], x[3:4, 60:1], third = x[5:6, ],
    method = "SPARCC", seed = 3, sparcc_R = 16, proc = "BH", edge_scope = "all")), upper.tri(p))
  expect_error(build_graph_from_double_mat(-x[1:3, ], x[4:6, ], method = "SPARCC"), "negative")
})

test_that("SPIEC-EASI returns signed StARS estimates without correlation cutoffs or p-values", {
  x <- .matrix_counts()
  for (method in c("mb", "glasso")) {
    set.seed(3)
    ref <- spieceasi_matrix_rcpp(t(x), method = method, verbose = FALSE,
      output = if (method == "mb") "beta" else "partial_correlation",
      lambda.min.ratio = 1e-2, nlambda = 20, pulsar.params = list(rep.num = 50))
    # Neither cutoff applies to the StARS-selected edge set.
    check <- function(fun, eligible, ...) {
      before <- .Random.seed
      g <- suppressMessages(fun(..., method = "SpiecEasi", SpiecEasi.method = method,
        seed = 3, r.threshold = 1, p.threshold = 0))
      expect_identical(.Random.seed, before)
      .check_matrix_edges(g, ref, eligible & ref != 0)
      expect_equal(igraph::E(g)$p_value, rep(NA_real_, igraph::ecount(g)))
      expect_equal(igraph::E(g)$p_adjusted, rep(NA_real_, igraph::ecount(g)))
    }
    set.seed(42)
    if (method == "mb") {
      check(build_graph_from_double_mat, row(ref) <= 3 & col(ref) > 3,
            x[1:3, ], x[4:6, 60:1])
    } else {
      ann <- data.frame(name = rownames(x), Modularity = "known")
      check(build_graph_from_double_mat_with_module, upper.tri(ref),
            x[1:3, ], x[4:6, 60:1], node_annotation = ann, edge_scope = "all")
      block <- rep(1:3, each = 2)
      check(build_graph_from_multi_mat, upper.tri(ref) & outer(block, block, "!="),
            x[1:2, ], x[3:4, 60:1], x[5:6, ])
    }
  }
  expect_error(build_graph_from_multi_mat(x[1:3, ], -x[4:6, ], method = "SpiecEasi"), "negative")
})
