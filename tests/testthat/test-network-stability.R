.stability_matrix <- function() {
  .ggnv_local_seed(27)
  mat <- matrix(rnorm(8 * 24), nrow = 8, dimnames = list(LETTERS[1:8], paste0("S", 1:24)))
  mat[2, ] <- -mat[1, ] + 0.2 * mat[2, ]
  mat[4, ] <- mat[1, ] + 0.6 * mat[4, ]
  mat[6, ] <- mat[3, ] + 0.4 * mat[6, ]
  mat
}

test_that("a sensitivity scan matches independently built graphs at each cutoff", {
  mat <- .stability_matrix()
  thresholds <- c(0.65, 0.1, 0.8)
  for (method in c("cor", "WGCNA")) {
    opt <- list(mat = mat, method = method, cor.method = "spearman", proc = "BH",
                p.threshold = 0.4, module.method = "Walktrap")
    a <- do.call(get_network_sensitivity, c(opt, list(r.threshold = thresholds)))
    expect_equal(a$summary$r.threshold, thresholds)
    expect_equal(nrow(a$edge_info), choose(nrow(mat), 2L))
    expect_equal(sum(a$edge_info$n_selected), sum(a$summary$edges))
    for (k in seq_along(thresholds)) {
      g <- suppressMessages(do.call(build_graph_from_mat, c(opt, list(r.threshold = thresholds[k]))))
      m <- a$node_info[a$node_info$r.threshold == thresholds[k], ]
      ids <- igraph::V(g)$name
      expect_equal(a$summary$nodes[k], igraph::vcount(g))
      expect_equal(a$summary$edges[k], igraph::ecount(g))
      expect_equal(a$summary$components[k], igraph::components(g)$no)
      expect_equal(m$Degree[match(ids, m$name)], unname(igraph::degree(g)))
      expect_equal(m$rank[match(ids, m$name)], unname(rank(-igraph::degree(g), ties.method = "min")))
      expect_equal(m$Modularity[match(ids, m$name)], as.integer(igraph::V(g)$modularity))
    }
  }
})

test_that("the full test family precedes both filters and boundaries match the builder", {
  mat <- .stability_matrix()
  a <- get_network_sensitivity(mat, r.threshold = 0, proc = "BH", p.threshold = 1)
  e <- a$edge_info
  w <- WGCNA::corAndPvalue(t(mat))
  p <- w$p[cbind(e$from, e$to)]
  expect_equal(e$p_value, unname(p))
  expect_equal(e$p_adjusted, p.adjust(unname(p), "BH"))
  i <- which.min(e$p_adjusted)
  r <- abs(e$correlation[i])
  b <- get_network_sensitivity(mat, r.threshold = r, p.threshold = e$p_adjusted[i], proc = "BH")
  expect_equal(b$edge_info$n_selected[i], 0L)
  c <- get_network_sensitivity(mat, r.threshold = r, p.threshold = 1, proc = "BH")
  expect_equal(c$edge_info$n_selected[i], 1L)
})

test_that("spin-glass communities do not depend on earlier cutoffs in a scan", {
  set.seed(192)
  m <- matrix(rnorm(2 * 12 * 24), 12)[, 25:48]
  dimnames(m) <- list(LETTERS[1:12], letters[1:24])
  scan <- function(thresholds) get_network_sensitivity(
    m, r.threshold = thresholds, module.method = "Spinglass",
    p.threshold = 1, proc = "none", seed = 1115
  )
  before <- .Random.seed
  alone <- scan(.05)
  expect_no_warning(both <- scan(c(low = 0, high = .05)))
  expect_identical(.Random.seed, before)
  expect_equal(both$summary$modules[2], alone$summary$modules)
  expect_identical(both$node_info$Modularity[both$node_info$r.threshold == .05],
                   alone$node_info$Modularity)
})

test_that("resampling rebuilds each graph and compares membership only within a draw", {
  mat <- .stability_matrix()
  set.seed(209)
  before <- .Random.seed
  a <- get_network_stability(mat, bootstrap = 6, r.threshold = 0.25, proc = "BH", seed = 44)
  expect_identical(.Random.seed, before)
  expect_identical(a, get_network_stability(mat, bootstrap = 6, r.threshold = 0.25,
                                           proc = "BH", seed = 44))
  expect_false(any(apply(a$sample_index, 2L, anyDuplicated) > 0))
  expect_equal(nrow(a$sample_index), floor(0.8 * ncol(mat)))
  e <- a$edge_info
  selected <- comparable <- same <- positive <- numeric(nrow(e))
  for (k in seq_len(6L)) {
    g <- suppressMessages(build_graph_from_mat(mat[, a$sample_index[, k]],
                                                r.threshold = 0.25, proc = "BH"))
    nodes <- get_graph_nodes(g)
    mods <- setNames(nodes$modularity, nodes$name)
    both <- e$from %in% names(mods) & e$to %in% names(mods)
    comparable <- comparable + both
    same <- same + (both & unname(mods[e$from] == mods[e$to]))
    edges <- igraph::as_data_frame(g, what = "edges")
    idx <- match(paste0(pmin(edges$from, edges$to), pmax(edges$from, edges$to)),
                 paste0(e$from, e$to))
    selected[idx] <- selected[idx] + 1
    positive[idx] <- positive[idx] + (edges$correlation > 0)
    expect_equal(a$summary$edges[k], nrow(edges))
  }
  expect_equal(e$n_selected, selected)
  expect_equal(e$n_comparable, comparable)
  expect_equal(e$n_same_module, same)
  expect_equal(e$module_frequency[comparable > 0], (same / comparable)[comparable > 0])
  expect_equal(e$n_positive, positive)
  expect_equal(e$selection_frequency, selected / 6)
  expect_equal(e$sign_consistency[selected > 0],
               (pmax(positive, selected - positive) / selected)[selected > 0])
})

test_that("bootstrap tracks missing estimates, constant features and isolates", {
  mat <- rbind(a = 1:8, b = 8:1, c = rep(0, 8), d = rep(2, 8), e = c(1, rep(0, 7)))
  colnames(mat) <- paste0("s", 1:8)
  b <- get_network_stability(mat, bootstrap = 20, replace = TRUE, seed = 8)
  expect_equal(nrow(b$sample_index), ncol(mat))
  expect_true(any(apply(b$sample_index, 2L, anyDuplicated) > 0))
  e <- b$edge_info
  ok <- apply(b$sample_index, 2L, function(idx) length(unique(idx)) >= 3L)
  rare <- apply(b$sample_index, 2L, function(idx) 1L %in% idx)
  expect_equal(e$n_valid[e$from == "a" & e$to == "e"], sum(ok & rare))
  expect_equal(e$n_valid[1], sum(ok))
  expect_true(all(is.na(e$selection_frequency[e$n_valid == 0])))
  expect_true(all(is.na(e$module_frequency[e$n_comparable == 0])))
  expect_true(all(is.na(e$sign_consistency[e$n_selected == 0])))
  expect_equal(b$node_info$n_present[b$node_info$name == "c"], 0)
  expect_true(is.na(b$node_info$rank_lower[b$node_info$name == "c"]))
  fixture <- get_network_stability(mat, p.threshold = 0, bootstrap = 1, fraction = 1)
  expect_equal(fixture$summary$nodes, 0L)
  expect_equal(fixture$summary$components, 0L)
  expect_true(is.na(fixture$summary$highest_nodes))
  expect_true(all(fixture$node_info$Degree == 0))
  expect_true(all(is.na(fixture$node_info$rank)))
  expect_no_warning(ggplot2::ggplot_build(ggnetview_stability(fixture)))
  expect_error(ggnetview_stability(fixture, "rank"), "retained nodes")
})

test_that("stability accepts data frames and supports Hmisc when installed", {
  skip_if_not_installed("Hmisc")
  mat <- as.data.frame(.stability_matrix())
  a <- get_network_sensitivity(mat, method = "Hmisc", cor.method = "spearman")
  e <- a$edge_info
  reference <- Hmisc::rcorr(t(mat), type = "spearman")
  expect_equal(e$correlation, unname(reference$r[cbind(e$from, e$to)]))
  expect_equal(e$p_adjusted, p.adjust(unname(reference$P[cbind(e$from, e$to)]), "holm"))
  expect_error(get_network_sensitivity(mat, method = "Hmisc", cor.method = "kendall"), "Spearman")
})

test_that("sensitivity and stability produce editable plots and validate arguments", {
  mat <- .stability_matrix()
  a <- get_network_sensitivity(mat, r.threshold = c(0.25, 0.4, 0.8), proc = "BH")
  b <- get_network_stability(mat, bootstrap = 3)
  for (x in list(a, b)) {
    for (metric in c("edges", "nodes", "rank", "modules", "components")) {
      p <- ggnetview_stability(x, metric = metric, top_n = 3) + ggplot2::labs(title = "Check")
      expect_true(inherits(p, "ggplot"))
      expect_no_warning(ggplot2::ggplot_build(p))
    }
  }
  expect_error(ggnetview_stability(mat), "get_network")
  expect_error(ggnetview_stability(a, top_n = 0), "top_n")
  expect_error(get_network_stability(mat, bootstrap = 0), "bootstrap")
  expect_error(get_network_stability(mat, fraction = 0.02), "fraction")
  expect_error(get_network_stability(mat, replace = NA), "replace")
  expect_error(get_network_stability(mat, r.threshold = c(0.1, 0.2)), "one")
  expect_error(get_network_sensitivity(mat, r.threshold = c(0.2, 0.2)), "distinct")
  expect_error(get_network_sensitivity(mat, p.threshold = -1), "p.threshold")
  expect_error(get_network_stability(mat, seed = NA_integer_), "seed")
  expect_error(get_network_sensitivity(unname(mat)), "names")
  expect_error(get_network_stability(mat[c(1, 1), ]), "unique")
  expect_error(get_network_stability(mat[, c(1, 1, 2, 3)]), "unique")
  mat[1, 1] <- NA
  expect_error(get_network_sensitivity(mat), "finite")
})

test_that("ranking once per draw reproduces WGCNA on tied real abundances", {
  data("otu_rare_relative", package = "ggNetView", envir = environment())
  x <- as.matrix(otu_rare_relative[1:12, , drop = FALSE])
  # Repeated sample observations, ties, perfect positive and negative pairs.
  x <- rbind(x, copy = x[1, ], inverse = -x[1, ])
  x <- x[, c(seq_len(ncol(x)), 3, 3, 4), drop = FALSE]
  colnames(x) <- make.unique(colnames(x))
  ref <- WGCNA::corAndPvalue(t(x), method = "spearman")
  scan <- get_network_sensitivity(x, r.threshold = c(0.3, 0.7),
                                  cor.method = "spearman", proc = "BH")
  e <- scan$edge_info
  idx <- cbind(e$from, e$to)
  expect_identical(e$correlation, unname(ref$cor[idx]))
  expect_identical(e$p_value, unname(ref$p[idx]))
  expect_identical(e$p_adjusted, p.adjust(unname(ref$p[idx]), method = "BH"))
})
