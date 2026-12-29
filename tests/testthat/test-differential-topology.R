.topology_groups <- function() {
  m <- rbind(a = c(3, 16, 15, 18, 14, 11, 13), b = c(2, 10, 13, 8, 4, 19, 10),
             c = c(18, 2, 18, 14, 4, 17, 15), d = c(18, 14, 11, 4, 12, 6, 16),
             e = c(4, 12, 4, 12, 3, 17, 13), f = c(13, 5, 4, 15, 8, 12, 2))
  colnames(m) <- paste0("s", 1:7)
  list(m = m, g = data.frame(Sample = colnames(m), Group = rep(c("A", "B"), c(3, 4))))
}

test_that("exact topology tests rebuild graphs and count usable assignments per metric", {
  z <- .topology_groups()
  z$g$Group[7] <- "Other"
  x <- get_differential_topology(z$m, z$g, groups = c("A", "B"), r.threshold = .96,
                                 p.threshold = 1, proc = "none", permutations = 21,
                                 topology.bootstrap = 0)
  expect_identical(x$settings$permutation_type, "exact")
  expect_equal(x$settings$permutations, choose(6, 3))
  expect_equal(x$group_info$Sample, colnames(z$m)[1:6])
  # A cutoff alone determines these graphs. Two assignments have an empty
  # network on one side, so counts remain valid but mean degree does not.
  metrics <- function(i) {
    adj <- abs(stats::cor(t(z$m[, i]))) >= .96
    diag(adj) <- FALSE
    n <- sum(rowSums(adj) > 0)
    c(Node = n, Edge = sum(adj) / 2, Degree = sum(adj) / n)
  }
  null <- utils::combn(6, 3, function(i) metrics(setdiff(1:6, i)) - metrics(i))
  tab <- x$topology
  k <- match(c("Node", "Edge", "Degree"), tab$Topology)
  expect_equal(tab$difference[k], unname(null[, 1]))
  expect_equal(tab$valid_permutations[k], c(20, 20, 18))
  expected <- rowMeans(abs(null) >= abs(null[, 1]) - 1e-12, na.rm = TRUE)
  expect_equal(tab$p_value[k], unname(expected))
  expect_equal(tab$p_adjusted, stats::p.adjust(tab$p_value, "BH", n = 24))
  expect_true(is.na(tab$p_value[tab$Topology == "Stability"]))
})

test_that("group topology matches the public API and reversing unequal groups preserves P", {
  z <- .topology_groups()
  run <- function(m, g, groups = NULL) get_differential_topology(
    m, g, groups, r.threshold = .85, p.threshold = 1, proc = "none", permutations = 5,
    topology.bootstrap = 1, topology.proc = "none", topology.p.threshold = .5, seed = 381
  )
  set.seed(427)
  before <- .Random.seed
  a <- run(z$m, z$g)
  expect_identical(.Random.seed, before)
  expect_identical(a$settings$permutation_type, "monte_carlo")
  expect_identical(a$groups, c("A", "B"))
  expect_equal(a$sample_counts, c(A = 3, B = 4))
  tab <- a$topology
  expect_equal(nrow(tab), 24)
  for (k in 1:2) {
    mat <- z$m[, z$g$Group == a$groups[k]]
    graph <- suppressMessages(build_graph_from_mat(
      mat, r.threshold = .85, p.threshold = 1, proc = "none", seed = 381
    ))
    ref <- get_network_topology(graph, mat = mat, r.threshold = .85, p.threshold = 1,
                                proc = "none", bootstrap = 1, seed = 381)$topology
    expect_identical(tab$Topology, ref$Topology)
    expect_equal(tab[[paste0("group", k)]], ref$Target_network, tolerance = 1e-10)
  }
  expect_equal(tab$difference, tab$group2 - tab$group1)
  expect_equal(tab$p_adjusted, tab$p_value)
  expect_equal(tab$significant, tab$p_adjusted < .5)
  b <- run(z$m[, 7:1], z$g[c(2:7, 1), ], c("B", "A"))$topology
  expect_equal(b$difference, -tab$difference)
  expect_equal(b$p_value, tab$p_value)
  expect_equal(b$valid_permutations, tab$valid_permutations)
  edges <- function(i) {
    r <- stats::cor(t(z$m[, i]))
    sum(abs(r[upper.tri(r)]) >= .85)
  }
  set.seed(381)
  d <- replicate(5, {
    i <- sample.int(7, 3)
    abs(edges(i) - edges(-i))
  })
  expect_equal(tab$p_value[tab$Topology == "Edge"], (1 + sum(d >= 4)) / 6)
})

test_that("empty topology and invalid comparisons do not produce spurious tests", {
  z <- .topology_groups()
  tab <- get_differential_topology(z$m, z$g, p.threshold = 0, permutations = 2,
                                   topology.bootstrap = 1)$topology
  # The legacy information centrality is a sum, also zero on an empty graph.
  defined <- tab$Topology %in% c("Node", "Edge", "Network_info.centrality")
  expect_equal(tab$group1[defined], c(0, 0, 0))
  expect_equal(tab$p_value[defined], c(1, 1, 1))
  expect_true(all(is.na(tab$p_value[!defined])))
  expect_true(all(is.na(tab$significant[!defined])))
  expect_error(get_differential_topology(z$m, z$g, c("B", "B")), "distinct")
  expect_error(get_differential_topology(z$m, z$g[-1, ]), "three")
  expect_error(get_differential_topology(z$m, z$g, permutations = 0), "permutations")
  expect_error(get_differential_topology(z$m, z$g, topology.bootstrap = -1), "bootstrap")
  expect_error(get_differential_topology(z$m, z$g, topology.p.threshold = 2), "threshold")
})

test_that("changing abundance units preserves the exact cohesion test", {
  m <- rbind(a = 1:6, b = 2:7, c = 3:8, d = 2 * (6:1))
  colnames(m) <- paste0("s", 1:6)
  meta <- data.frame(Sample = colnames(m), Group = rep(c("A", "B"), each = 3))
  compare <- function(x) {
    tab <- get_differential_topology(
      x, meta, cor.method = "spearman", permutations = 20,
      topology.bootstrap = 0, topology.proc = "none"
    )$topology
    tab$p_value[tab$Topology %in% c("Cohension_Positive", "Cohension_Negative")]
  }
  # With fixed within-group ranks, only the two extreme assignments
  # attain the observed absolute difference in mean abundance.
  expected <- rep(2 / choose(6, 3), 2)
  expect_equal(compare(m), expected)
  expect_equal(compare(m * 1e-15), expected)
})
