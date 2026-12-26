.matrix_stat_cases <- function() {
  .ggnv_local_seed(17)
  x <- matrix(rnorm(96), 6, dimnames = list(LETTERS[1:6], paste0("s", 1:16)))
  x[3, ] <- -x[1, ] + 0.55 * x[3, ]
  x[4, ] <- x[2, ] + x[4, ]
  x[5, ] <- x[1, ] + x[5, ]
  x[6, ] <- -x[2, ] + x[6, ]
  a <- x[1:2, ]
  b <- x[3:4, 16:1]
  ann <- data.frame(name = LETTERS[1:4], Modularity = c("M1", "M2", "M1", "M2"))
  list(
    double = list(x = x[1:4, ], build = function(...) build_graph_from_double_mat(a, b, ...)),
    supplied = list(x = x[1:4, ], build = function(...)
      build_graph_from_double_mat_with_module(a, b, node_annotation = ann, ...)),
    multi = list(x = x, build = function(...) build_graph_from_multi_mat(a, b, x[5:6, ], ...))
  )
}

# Enumerate unordered pairs independently of the graph's vertex and edge order.
# Each source matrix has two features, irrespective of supplied module labels.
.matrix_stat_reference <- function(r, p, scope = "cross", proc = "holm") {
  ids <- rownames(r)
  pairs <- t(utils::combn(ids, 2))
  if (scope == "cross") {
    block <- stats::setNames(ceiling(seq_along(ids) / 2), ids)
    pairs <- pairs[block[pairs[, 1]] != block[pairs[, 2]], , drop = FALSE]
  }
  data.frame(pair = paste0(pairs[, 1], pairs[, 2]), r = r[pairs],
             raw = p[pairs], adjusted = stats::p.adjust(p[pairs], method = proc))
}

.expect_matrix_stats <- function(graph, ref) {
  e <- igraph::as_data_frame(suppressMessages(graph), what = "edges")
  key <- paste0(pmin(e$from, e$to), pmax(e$from, e$to))
  expect_equal(sort(key), sort(ref$pair))
  ref <- ref[match(key, ref$pair), ]
  expect_equal(e$correlation, ref$r)
  expect_equal(e$weight, abs(ref$r))
  expect_equal(e$corr_direction, ifelse(ref$r > 0, "Positive", "Negative"))
  expect_equal(e$p_value, ref$raw)
  expect_equal(e$p_adjusted, ref$adjusted)
}

test_that("matrix builders adjust the selected pair family before filtering", {
  for (case in .matrix_stat_cases()) {
    z <- psych::corr.test(t(case$x), adjust = "none")
    cross <- .matrix_stat_reference(z$r, z$p)
    .expect_matrix_stats(case$build(), cross)
    .expect_matrix_stats(case$build(edge_scope = "cross", r.threshold = NULL,
                                    p.threshold = NULL), cross)
    all_pairs <- .matrix_stat_reference(z$r, z$p, "all", "BH")
    .expect_matrix_stats(case$build(edge_scope = "all", proc = "BH"), all_pairs)

    # The strongly negative A-C survives equality on |r| but not on adjusted p.
    r_cut <- abs(cross$r[cross$pair == "AC"])
    p_cut <- cross$adjusted[cross$pair == "AC"]
    .expect_matrix_stats(case$build(r.threshold = r_cut), cross[abs(cross$r) >= r_cut, ])
    .expect_matrix_stats(case$build(p.threshold = p_cut), cross[cross$adjusted < p_cut, ])
    .expect_matrix_stats(case$build(edge_scope = "all", proc = "BH",
      r.threshold = 0.6, p.threshold = 0.01),
      all_pairs[abs(all_pairs$r) >= 0.6 & all_pairs$adjusted < 0.01, ])
  }
})

test_that("reciprocal multi-matrix arcs share a single adjusted test", {
  case <- .matrix_stat_cases()$multi
  z <- psych::corr.test(t(case$x), adjust = "none")
  ref <- .matrix_stat_reference(z$r, z$p, proc = "bonferroni")
  g <- suppressMessages(case$build(directed = TRUE, module.method = "Walktrap",
                                   proc = "bonferroni"))
  expect_true(igraph::is_directed(g))
  expect_true(igraph::is_simple(g))
  .expect_matrix_stats(g, rbind(ref, ref))
})

test_that("rank correlations and raw p-values match psych and WGCNA", {
  for (case in .matrix_stat_cases()) {
    z <- psych::corr.test(t(case$x), method = "kendall", adjust = "none")
    .expect_matrix_stats(case$build(method = "cor", cor.method = "kendall", proc = "none"),
                         .matrix_stat_reference(z$r, z$p, proc = "none"))
    w <- WGCNA::corAndPvalue(t(case$x), method = "spearman")
    .expect_matrix_stats(case$build(method = "WGCNA", cor.method = "spearman"),
                         .matrix_stat_reference(w$cor, w$p))
  }
})

test_that("Hmisc computes Spearman edge statistics and rejects Kendall", {
  skip_if_not_installed("Hmisc")
  for (case in .matrix_stat_cases()) {
    h <- Hmisc::rcorr(t(case$x), type = "spearman")
    .expect_matrix_stats(case$build(method = "Hmisc", cor.method = "spearman"),
                         .matrix_stat_reference(h$r, h$P))
    expect_error(case$build(method = "Hmisc", cor.method = "kendall"),
                 "[Kk]endall|pearson.*spearman")
  }
})
