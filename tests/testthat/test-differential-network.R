differential_data <- function() {
  m <- rbind(X = c(1:4, 10:14), Y = c(1:4, 2.5, 2.4, 2.3, 2.2, 2.1),
             Z = c(3, 2, 1, 2, 3, 2, 3, 4, 1))
  colnames(m) <- paste0("s", seq_len(ncol(m)))
  list(mat = m, group_info = data.frame(Sample = colnames(m),
                                        Group = rep(c("A", "B"), c(4, 5))))
}

test_that("exact differential tests enumerate full label assignments including ties", {
  z <- differential_data()
  set.seed(11)
  before <- .Random.seed
  d <- get_differential_network(z$mat, z$group_info, cor.method = "spearman",
                                proc = "BH", permutations = 126, bootstrap = 39)
  expect_identical(.Random.seed, before)
  expect_equal(d$settings$permutation_type, "exact")
  expect_equal(d$settings$permutations, choose(9, 4))
  e <- d$edge_info
  expect_equal(nrow(e), 3L)
  expect_equal(e$r1[1], 1)
  expect_equal(e$r2[1], -1)
  expect_equal(e$delta[1], -2)
  expect_equal(e$valid_permutations, rep(126, 3))
  expect_true(all(e$valid_bootstrap <= 39))
  expect_true(all(e$ci_low <= e$ci_high))
  expected_p <- vapply(seq_len(nrow(e)), function(i) {
    m <- z$mat[c(e$from[i], e$to[i]), ]
    get_r <- function(idx) stats::cor(m[1, idx], m[2, idx], method = "spearman")
    r <- utils::combn(9, 4, function(ix) abs(get_r(ix) - get_r(-ix)))
    mean(r >= abs(e$delta[i]) - 1e-12)
  }, numeric(1))
  expect_equal(e$p_value, expected_p)
  expect_equal(e$p_adjusted, stats::p.adjust(expected_p, method = "BH"))
  expect_equal(e$significant, e$p_adjusted < 0.05)
  expect_true(e$significant[1])
  expect_true(igraph::graph_attr(d$graph, "ggnv_differential"))
  expect_s3_class(d$graph, "tbl_graph")
  expect_setequal(igraph::V(d$graph)$name, rownames(z$mat))
  expect_equal(igraph::ecount(d$graph), sum(e$significant))
  expect_equal(igraph::E(d$graph)$weight, abs(e$delta[e$significant]))
  expect_equal(igraph::E(d$graph)$change, "Decrease")
  expect_equal(get_info_from_graph(d$graph)$edge_info$delta, -2)
})

test_that("Monte Carlo draws use a plus-one correction and remain stable by sample ID", {
  z <- differential_data()
  take <- function(m, g, groups = c("A", "B")) {
    get_differential_network(m, g, groups, proc = "none", permutations = 21,
                             bootstrap = 31, seed = 781)
  }
  x <- take(z$mat, z$group_info)
  perm <- take(z$mat[, 9:1], z$group_info[9:1, ])
  expect_identical(x$edge_info, perm$edge_info)
  expect_identical(x$settings$permutation_type, "monte_carlo")
  expect_identical(x$sample_counts, c(A = 4L, B = 5L))
  expect_equal(x$edge_info$p_value, x$edge_info$p_adjusted)
  expect_true(all(x$edge_info$p_value >= 1 / 22))
  set.seed(781)
  deltas <- replicate(21, {
    idx <- sample.int(9, 4)
    get_r <- function(i) stats::cor(z$mat[1, i], z$mat[2, i])
    abs(get_r(idx) - get_r(-idx))
  })
  expect_equal(x$edge_info$p_value[1], (1 + sum(deltas >= 2 - 1e-12)) / 22)
  b <- take(z$mat, z$group_info, c("B", "A"))
  expect_equal(b$edge_info$delta, -x$edge_info$delta)
  expect_equal(b$edge_info$p_value, x$edge_info$p_value)
  expect_equal(b$edge_info$ci_low, -x$edge_info$ci_high)
  expect_equal(b$edge_info$ci_high, -x$edge_info$ci_low)
  # The two-feature case has a single unordered pair.
  pair <- take(as.data.frame(z$mat[1:2, ]), z$group_info)
  expect_equal(pair$edge_info$ci_low, x$edge_info$ci_low[1])
})

test_that("constant observations and undefined draws do not create false discoveries", {
  z <- differential_data()
  z$mat[2, ] <- c(0, 0, 0, 1, 0, 0, 0, 1, 0)
  z$mat[3, ] <- 1
  x <- get_differential_network(z$mat, z$group_info, permutations = 126,
                                bootstrap = 59, transfrom.method = "scale")
  e <- x$edge_info
  expect_true(all(is.na(e$p_value[-1])))
  expect_true(all(is.na(e$significant[-1])))
  expect_true(e$valid_bootstrap[1] < 59)
  expect_true(e$valid_permutations[1] < 126)
  null <- suppressWarnings(utils::combn(9, 4, function(idx) {
    get_r <- function(i) stats::cor(z$mat[1, i], z$mat[2, i])
    abs(get_r(idx) - get_r(-idx))
  }))
  expect_equal(e$valid_permutations[1], sum(is.finite(null)))
  expect_equal(e$p_value[1], mean(null >= abs(e$delta[1]) - 1e-12, na.rm = TRUE))
  expect_equal(e$p_adjusted[1], min(1, 3 * e$p_value[1]))
  blank <- get_differential_network(z$mat[2:3, ], z$group_info)
  expect_true(is.na(blank$edge_info$p_adjusted))
  expect_equal(igraph::ecount(blank$graph), 0)
  expect_silent(ggplot2::ggplot_build(ggnetview_differential(blank)))
})

test_that("selection by group, empty hits and exploratory plots preserve the input graph", {
  data(otu_sample, package = "ggNetView")
  data(otu_rare_relative, package = "ggNetView")
  d <- get_differential_network(otu_rare_relative[1:8, ], otu_sample,
                                groups = c("WT", "KO"), p.threshold = 0,
                                cor.method = "spearman", permutations = 19, bootstrap = 29)
  expect_equal(d$sample_counts, c(WT = 6L, KO = 6L))
  expect_equal(igraph::ecount(d$graph), 0L)
  expect_equal(igraph::vcount(d$graph), 8L)
  expect_equal(nrow(d$edge_info), choose(8, 2))
  expect_equal(nrow(ggnetview_differential(d, "interval", top_n = 3)$data), 3L)
  for (type in c("scatter", "interval", "network")) {
    p <- ggnetview_differential(d, type, top_n = 4)
    expect_true(inherits(p, "ggplot"))
    expect_no_error(ggplot2::ggplot_build(p))
  }
  shown <- ggnetview_differential(d, "network", top_n = 4, significant_only = FALSE,
                                  return_layout = TRUE, node_label = "ALL")
  expect_equal(igraph::ecount(shown$layout_data$graph_obj), 4L)
  expect_equal(igraph::vcount(shown$layout_data$graph_obj), 8L)
  expect_equal(igraph::ecount(d$graph), 0L)
  expect_match(shown$plot$labels$title, "Exploratory")
  expect_no_error(ggplot2::ggplot_build(shown$plot))
  ref <- shown$layout_data$graph_ly_final[, c("name", "x", "y")]
  fixed <- ggnetview_differential(d, "network", layout_reference = ref,
                                  return_layout = TRUE)
  xy <- fixed$layout_data$graph_ly_final
  expect_equal(xy$x, ref$x[match(xy$name, ref$name)])
  expect_equal(xy$y, ref$y[match(xy$name, ref$name)])
  expect_error(ggnetview_differential(d, top_n = 0), "top_n")
  expect_error(ggnetview_differential(d, "scatter", edge_alpha = 0.4), "network")
})

test_that("differential network diagnoses invalid inputs before testing", {
  z <- differential_data()
  m <- z$mat
  g <- z$group_info
  expect_error(get_differential_network(m, g, groups = c("A", "A")), "distinct")
  expect_error(get_differential_network(m, g, groups = c("A", "missing")), "distinct")
  expect_error(get_differential_network(m, g[3:9, ]), "three")
  expect_error(get_differential_network(m, rbind(g, g[1, ])), "unique")
  expect_error(get_differential_network(m, g[1]), "Sample and Group")
  expect_error(get_differential_network(m[, -1], g), "missing")
  expect_error(get_differential_network(m[c(1, 1), ], g), "unique")
  expect_error(get_differential_network(m[, c(1:9, 9)], g), "unique")
  expect_error(get_differential_network(replace(m, 1L, NA), g), "finite")
  expect_error(get_differential_network(m, g, permutations = 0L), "permutations")
  expect_error(get_differential_network(m, g, bootstrap = 1), "bootstrap")
  expect_error(get_differential_network(m, g, bootstrap = 1e8), "storage")
  expect_error(get_differential_network(m, g, conf.level = 1.2), "conf.level")
  expect_error(get_differential_network(m, g, p.threshold = -1), "p.threshold")
  expect_error(ggnetview_differential(get_differential_network(m, g), "interval"), "bootstrap")
})
