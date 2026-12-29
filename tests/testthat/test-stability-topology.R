.topology_draw_matrix <- function() {
  x <- rep(1:9, each = 2)
  y <- rep(c(1, 5, 7, 3, 4, 2), 3)
  m <- rbind(a = x, b = 10 - x, c = y, d = x + y, e = 2 * y + x,
             f = 9 - y, g = 1 + seq_along(x)^2 %% 10)
  colnames(m) <- paste0("s", seq_along(x))
  m
}

test_that("topology replays the public builder and all target metrics for each draw", {
  mat <- .topology_draw_matrix()
  # Tied ranks and degrees, mixed signs, an isolate and non-default communities.
  args <- list(method = "WGCNA", cor.method = "spearman", module.method = "Walktrap",
               transfrom.method = "log2", proc = "BH", r.threshold = 0.38,
               p.threshold = 0.25, seed = 81)
  set.seed(171)
  before <- .Random.seed
  x <- do.call(get_network_stability, c(args, list(
    mat = mat, bootstrap = 3, replace = TRUE, topology = TRUE,
    topology.bootstrap = 2, conf.level = 0.8
  )))
  expect_identical(.Random.seed, before)
  expect_true(any(apply(x$sample_index, 2, anyDuplicated) > 0L))
  tab <- x$topology
  draws <- x$topology_draws
  expect_identical(names(tab), c("Topology", "Target_network", "mean", "sd",
                                 "lower", "upper", "n_valid"))
  expect_equal(nrow(tab), 24L)
  expect_identical(names(draws), c("replicate", tab$Topology))
  expect_identical(draws$replicate, x$summary$replicate)
  expect_equal(draws$Node, x$summary$nodes)
  expect_equal(draws$Edge, x$summary$edges)
  expect_equal(draws$Stability, (draws$Robustness_weight + draws$Robustness_unweight) / 2)
  for (k in 0:ncol(x$sample_index)) {
    m <- if (k == 0L) mat else mat[, x$sample_index[, k], drop = FALSE]
    colnames(m) <- make.unique(colnames(m))
    g <- suppressMessages(do.call(build_graph_from_mat, c(list(mat = m), args)))
    ref <- do.call(get_network_topology, c(list(graph_obj = g, mat = m, bootstrap = 2),
                                         args[names(args) != "module.method"]))$topology
    observed <- if (k == 0L) tab$Target_network else unlist(draws[k, -1], use.names = FALSE)
    expect_identical(tab$Topology, ref$Topology)
    expect_equal(observed, ref$Target_network, tolerance = 1e-10)
  }
  sampled <- as.matrix(draws[-1])
  expect_equal(tab$n_valid, unname(colSums(is.finite(sampled))))
  expect_equal(tab$mean, unname(colMeans(sampled)))
  expect_equal(tab$sd, unname(apply(sampled, 2, sd)))
  for (p in c(0.1, 0.9)) {
    bound <- if (p < 0.5) tab$lower else tab$upper
    expect_equal(bound, unname(apply(sampled, 2, quantile, probs = p, names = FALSE)))
  }
})

test_that("topology is opt-in and inner simulations leave the original sampling stream intact", {
  mat <- .topology_draw_matrix()
  run <- function(...) get_network_stability(
    mat, method = "cor", r.threshold = 0.4, p.threshold = 0.5, proc = "BH",
    bootstrap = 3, seed = 53, ...
  )
  old <- run()
  expect_identical(names(old), c("summary", "reference", "node_info", "edge_info",
                                 "sample_index", "settings"))
  expect_identical(old, run(topology = FALSE))
  full <- run(topology = TRUE, topology.bootstrap = 2)
  static <- run(topology = TRUE, topology.bootstrap = 0)
  for (obj in list(full, static)) {
    for (field in setdiff(names(old), "settings")) expect_identical(old[[field]], obj[[field]])
    expect_identical(old$settings, obj$settings[names(old$settings)])
  }
  removal <- c("Robustness_weight", "Robustness_unweight", "Stability")
  expect_true(all(is.na(static$topology_draws[removal])))
  expect_true(all(is.finite(as.matrix(full$topology_draws[removal]))))
  expect_true(all(is.finite(static$topology_draws$Cohension_Positive)))
  expect_equal(static$topology_draws$Modularity, full$topology_draws$Modularity)
  expect_identical(full, run(topology = TRUE, topology.bootstrap = 2))
})

test_that("empty and single draws retain counts and omit undefined precision", {
  mat <- .topology_draw_matrix()
  expect_no_warning(out <- get_network_stability(
    mat, bootstrap = 1, topology = TRUE, topology.bootstrap = 1, p.threshold = 0
  ))
  tab <- out$topology
  counts <- tab$Topology %in% c("Node", "Edge")
  expect_equal(tab$Target_network[counts], c(0, 0))
  expect_equal(tab$mean[counts], c(0, 0))
  expect_equal(tab$n_valid[counts], c(1, 1))
  expect_true(all(is.na(tab[, c("sd", "lower", "upper")])))
  expect_true(all(is.na(tab$mean[tab$n_valid == 0L])))
  expect_false(any(is.infinite(as.matrix(out$topology_draws))))
  expect_equal(tab$n_valid[tab$Topology == "Stability"], 0L)
})

test_that("Hmisc fits preserve the graph-only topology and supply signed cohesion", {
  skip_if_not_installed("Hmisc")
  mat <- .topology_draw_matrix()
  args <- list(mat = mat, method = "Hmisc", r.threshold = 0.4, p.threshold = 0.4,
               cor.method = "spearman", proc = "BH")
  g <- suppressMessages(do.call(build_graph_from_mat, args))
  ref <- get_network_topology(graph_obj = g, bootstrap = 0)$topology
  tab <- do.call(get_network_stability, c(args, list(
    topology = TRUE, bootstrap = 1, topology.bootstrap = 0
  )))$topology
  static <- is.finite(ref$Target_network)
  expect_equal(tab$Target_network[static], ref$Target_network[static])
  expect_gt(tab$Target_network[tab$Topology == "Cohension_Positive"], 0)
  expect_lt(tab$Target_network[tab$Topology == "Cohension_Negative"], 0)
})

test_that("topology controls reject ambiguous or invalid values", {
  m <- .topology_draw_matrix()
  expect_error(get_network_stability(m, topology = NA), "topology")
  expect_error(get_network_stability(m, topology = 1), "topology")
  for (b in list(-1, 1.5, Inf, NA, c(1, 2))) {
    expect_error(get_network_stability(m, topology = TRUE, topology.bootstrap = b),
                 "topology.bootstrap")
  }
  for (level in list(0, 1, NA, c(0.8, 0.9))) {
    expect_error(get_network_stability(m, topology = TRUE, conf.level = level), "conf.level")
  }
})

test_that("feature and sample IDs remain data when calculating cohesion", {
  m <- .topology_draw_matrix()
  run <- function(x) get_network_stability(
    x, bootstrap = 2, topology = TRUE, topology.bootstrap = 1,
    r.threshold = .35, p.threshold = .5, proc = "none"
  )
  original <- run(m)
  # These are valid identifiers even when they have special meanings to
  # rownames_to_column() and tibble's name repair.
  rownames(m)[1:4] <- c("ASV", "..1", "...", "ASV_to")
  colnames(m)[1:4] <- c("ASV", "..1", "...", "Groups")
  renamed <- run(m)
  expect_equal(renamed$topology, original$topology)
  expect_equal(renamed$topology_draws, original$topology_draws)
  expect_identical(renamed$node_info$name, rownames(m))
  g <- suppressMessages(build_graph_from_mat(
    m, r.threshold = .35, p.threshold = .5, proc = "none"
  ))
  for (fn in list(get_network_topology, get_network_topology_parallel)) {
    static <- fn(g, mat = m, r.threshold = .35, p.threshold = .5,
                 proc = "none", bootstrap = 1)
    expect_equal(static$topology$Target_network, original$topology$Target_network,
                 tolerance = 1e-10)
  }
})

test_that("rarefaction and removal simulations use the original RNG order", {
  set.seed(12)
  mat <- matrix(sample(0:23, 16 * 12, replace = TRUE), 16,
                dimnames = list(paste0("f", 1:16), paste0("s", 1:12)))
  mat[1, 2] <- 1
  opt <- list(mat = mat, r.threshold = .25, p.threshold = 1, proc = "none",
              cor.method = "spearman", transfrom.method = "rrarefy_relative", seed = 21)
  before <- .Random.seed
  legacy <- do.call(get_network_stability, c(opt, list(bootstrap = 2)))
  st <- do.call(get_network_stability, c(opt, list(
    topology = TRUE, bootstrap = 2, topology.bootstrap = 2
  )))
  expect_identical(.Random.seed, before)
  expect_identical(st$sample_index, legacy$sample_index)
  expect_identical(st$edge_info, legacy$edge_info)
  graph <- suppressMessages(do.call(build_graph_from_mat, opt))
  ref <- do.call(get_network_topology, c(opt, list(graph_obj = graph, bootstrap = 2)))
  expect_equal(st$topology$Target_network, ref$topology$Target_network, tolerance = 1e-10)
})
