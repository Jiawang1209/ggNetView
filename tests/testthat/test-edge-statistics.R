.edge_stats_data <- function() {
  .ggnv_local_seed(221)
  x <- matrix(stats::rnorm(180), 6, dimnames = list(LETTERS[1:6], paste0("s", 1:30)))
  x[5, ] <- x[3, ] * 0.8 + 0.3 * x[5, ]
  x[4, ] <- -x[1, ] + x[4, ] * 0.4
  x
}

test_that("opt-in evidence stays aligned through module sorting and isolate removal", {
  x <- .edge_stats_data()
  for (method in c("WGCNA", "cor", if (requireNamespace("Hmisc", quietly = TRUE)) "Hmisc")) {
    build <- function(...) suppressMessages(build_graph_from_mat(
      x, method = method, proc = "BH", r.threshold = 0.55, p.threshold = 0.05, ...
    ))
    original <- get_info_from_graph(build())
    expect_identical(names(original), c("node_info", "edge_info"))
    expect_identical(names(original$edge_info),
                     c("from", "to", "weight", "correlation", "corr_direction"))
    graph <- build(keep_stats = TRUE)
    details <- get_info_from_graph(graph)
    e <- details$edge_info
    expect_equal(details$node_info, original$node_info)
    expect_equal(e[names(original$edge_info)], original$edge_info)
    expect_gt(nrow(e), 0)
    expect_lt(nrow(e), 15)
    expect_identical(e$n_obs, rep(30L, nrow(e)))
    expect_equal(details$settings$tested_pairs, 15)
    expect_setequal(details$settings$isolates, setdiff(rownames(x), details$node_info$name))
    expect_equal(details$settings$proc, "BH")
    ij <- utils::combn(rownames(x), 2)
    p <- apply(ij, 2, function(pair) stats::cor.test(x[pair[1], ], x[pair[2], ])$p.value)
    k <- match(paste0(pmin(e$from, e$to), pmax(e$from, e$to)), paste0(ij[1, ], ij[2, ]))
    # Hmisc derives its two-sided P values by subtracting from 1.
    # For very small tails compare its adjustment with its own raw matrix.
    expect_lt(max(abs(e$p_value - p[k])), 1e-14)
    if (method == "Hmisc") p <- Hmisc::rcorr(t(x))$P[t(ij)]
    expect_equal(e$p_value, p[k], tolerance = 1e-12)
    expect_equal(e$p_adjusted, stats::p.adjust(p, "BH")[k], tolerance = 1e-12)
    expect_no_error(ggplot2::ggplot_build(ggNetView(graph, layout = "circle", edge_color = "p_adjusted")))
  }
})

test_that("matrix scopes count sample pairs after alignment, before duplicating arcs", {
  x <- .edge_stats_data()
  x[1, 1:5] <- NA
  x[5, 3:7] <- NA
  for (method in c("cor", "WGCNA", if (requireNamespace("Hmisc", quietly = TRUE)) "Hmisc")) {
    a <- suppressMessages(build_graph_from_double_mat(
      x[1:2, ], x[3:6, 30:1], method = method, keep_stats = TRUE))
    b <- suppressMessages(build_graph_from_multi_mat(
      x[1:2, ], x[3:4, 30:1], fungi = x[5:6, 2:30], method = method,
      edge_scope = "all", directed = TRUE, keep_stats = TRUE))
    for (g in list(a, b)) {
      info <- get_info_from_graph(g)
      e <- info$edge_info
      is_multi <- igraph::is_directed(g)
      n <- if (is_multi) 29L else 30L
      expect_identical(info$settings$sample_size, n)
      expect_equal(info$settings$tested_pairs, if (is_multi) 15 else 8)
      expect_equal(nrow(e), if (is_multi) 30 else 8)
      y <- x[, (31L - n):30]
      expect_identical(e$n_obs, as.integer(tcrossprod(!is.na(y))[cbind(e$from, e$to)]))
    }
  }
})

test_that("empty outputs and supplied memberships have a stable statistics schema", {
  x <- .edge_stats_data()
  ann <- data.frame(name = rownames(x), Modularity = c("A", "B"))
  for (g in suppressMessages(list(
    build_graph_from_mat(x, p.threshold = 0, keep_stats = TRUE),
    build_graph_from_double_mat_with_module(x[1:3, ], x[4:6, ], ann,
                                            p.threshold = 0, keep_stats = TRUE)
  ))) {
    info <- get_info_from_graph(g)
    expect_identical(info$edge_info$p_value, numeric())
    expect_identical(info$edge_info$p_adjusted, numeric())
    expect_identical(info$edge_info$n_obs, integer())
    expect_identical(info$edge_info$corr_direction, character())
    expect_setequal(info$settings$isolates, rownames(x))
  }
  expect_error(build_graph_from_mat(x, keep_stats = NA), "keep_stats")
  expect_error(build_graph_from_double_mat(x[1:3, ], x[4:6, ], keep_stats = 1), "keep_stats")
})

test_that("SparCC and SPIEC-EASI record statistics with the appropriate meaning", {
  skip_if_not_installed("boot")
  .ggnv_local_seed(20)
  x <- matrix(stats::rpois(180, 5), 3)[c(1, 1, 2, 3, 2, 3), ]
  dimnames(x) <- list(LETTERS[1:6], paste0("s", 1:60))
  g <- suppressMessages(build_graph_from_mat(x, keep_stats = TRUE, method = "SPARCC",
                         r.threshold = 0, p.threshold = 1, sparcc_R = 9, proc = "BH", seed = 10))
  p <- sparcc_pvalue_rcpp(t(x), R = 9, seed = 10)
  dimnames(p) <- list(rownames(x), rownames(x))
  e <- get_info_from_graph(g)$edge_info
  ix <- cbind(e$from, e$to)
  expect_gt(nrow(e), 0)
  expect_equal(e$p_value, p[ix])
  expect_equal(e$p_adjusted, .ggnv_adjust_p_matrix(p, "BH")[ix])
  g <- suppressMessages(build_graph_from_mat(x, keep_stats = TRUE, method = "SpiecEasi",
                                               r.threshold = 1, p.threshold = 0, seed = 3))
  info <- get_info_from_graph(g)
  expect_equal(info$settings$tested_pairs, 0)
  expect_null(info$settings$proc)
  expect_null(info$settings$p.threshold)
  expect_true(all(is.na(info$edge_info$p_value) & is.na(info$edge_info$p_adjusted)))
  expect_true(all(info$edge_info$n_obs == 60))
})

test_that("differential statistics can also be retrieved from the filtered graph", {
  x <- .edge_stats_data()
  group <- data.frame(Sample = colnames(x), Group = rep(c("A", "B"), each = 15L))
  result <- suppressMessages(get_differential_network(
    x, group, permutations = 49, bootstrap = 15, proc = "none", p.threshold = 1))
  e <- get_info_from_graph(result$graph)$edge_info
  expect_equal(nrow(e), sum(result$edge_info$significant, na.rm = TRUE))
  expect_gt(nrow(e), 0)
  expect_equal(e$delta, e$r2 - e$r1)
  expect_equal(e$weight, abs(e$delta))
  expect_true(all(c("ci_high", "ci_low", "change", "valid_permutations") %in% names(e)))
})
