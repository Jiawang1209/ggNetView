.multi_contrast_data <- function() {
  mat <- rbind(x = 1:9, y = c(3, 9, 2, 4, 8, 7, 6, 5, 1), z = c(7, 3, 2, 6, 1, 8, 5, 4, 9))
  colnames(mat) <- paste0("s", 1:9)
  meta <- data.frame(Sample = colnames(mat), Group = rep(c("A", "B", "C"), 3),
                     Subject = rep(c("one", "two", "three"), each = 3))
  list(mat = mat, meta = meta)
}

test_that("paired overall and pairwise tests enumerate only permissible assignments", {
  z <- .multi_contrast_data()
  fit <- get_differential_network(z$mat, z$meta, comparisons = "all", block = "Subject",
                                  paired = TRUE, permutations = 216, p.threshold = .85)
  expect_identical(fit$settings$permutation_type, "exact")
  expect_equal(fit$overall$valid_permutations, rep(6^3, 3))
  expect_equal(fit$pairwise[[1]]$edge_info$valid_permutations, rep(2^3, 3))
  # Independent enumeration of the six label arrangements per subject.
  p <- rbind(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3),
             c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  null <- apply(expand.grid(1:6, 1:6, 1:6), 1, function(idx) {
    pos <- p[idx, ] + c(0, 3, 6)
    diff(range(apply(pos, 2, function(j) stats::cor(z$mat[1, j], z$mat[2, j]))))
  })
  expect_equal(fit$overall$statistic[1], unname(null[1]))
  expect_equal(fit$overall$p_value[1], mean(null >= null[1] - 1e-12))
  combined <- do.call(rbind, lapply(fit$pairwise, function(d) d$edge_info))
  expect_equal(combined$p_adjusted, stats::p.adjust(combined$p_value, "BH"))
  expect_equal(combined$significant, combined$p_adjusted < .85)
  for (pair in fit$pairwise) {
    expect_equal(igraph::ecount(pair$graph), sum(pair$edge_info$significant))
    expect_s3_class(ggnetview_differential(pair), "ggplot")
  }
})

test_that("selecting contrasts does not change raw tests or seeded sampling", {
  z <- .multi_contrast_data()
  set.seed(902)
  before <- .Random.seed
  run <- function(m, g, groups, comparisons) {
    get_differential_network(m, g, groups, comparisons = comparisons,
                             permutations = 23, bootstrap = 20, seed = 71,
                             block = "Subject", paired = TRUE)
  }
  all <- run(z$mat, z$meta, c("A", "B", "C"), "all")
  rev <- run(z$mat[, 9:1], z$meta[9:1, ], c("C", "B", "A"), list(c("C", "A")))
  expect_identical(.Random.seed, before)
  expect_identical(all$settings$permutation_type, "monte_carlo")
  expect_equal(all$overall, rev$overall)
  expect_identical(rev$comparisons, data.frame(group1 = "C", group2 = "A"))
  a <- all$pairwise[[2]]$edge_info
  b <- rev$pairwise[[1]]$edge_info
  expect_equal(a$delta, -b$delta)
  expect_equal(a$p_value, b$p_value)
  expect_equal(a$ci_low, -b$ci_high)
  global <- get_differential_network(z$mat[1:2, ], z$meta, comparisons = "overall",
                                     permutations = 1680)
  expect_identical(global$settings$permutation_type, "exact")
  expect_equal(global$overall$valid_permutations, 1680)
  expect_length(global$pairwise, 0)
  expect_equal(nrow(global$estimates), 3)
})

test_that("paired bootstrap draws subjects and blocks preserve label multiplicities", {
  z <- .multi_contrast_data()
  x <- z$mat[, c(1, 2, 3, 4, 3, 4, 1, 2)]
  colnames(x) <- paste0("s", 1:8)
  g <- data.frame(Sample = colnames(x), Group = rep(c("A", "B"), each = 4),
                  Subject = c(1, 2, 3, 4, 3, 4, 1, 2), Site = rep(c("a", "a", "b", "b"), 2))
  fit <- get_differential_network(x, g, paired = TRUE, block = "Subject",
                                  bootstrap = 39, permutations = 99)
  expect_equal(fit$settings$permutations, 16)
  expect_true(all(abs(fit$edge_info$ci_low) < 1e-12))
  expect_true(all(abs(fit$edge_info$ci_high) < 1e-12))
  blocked <- get_differential_network(x, g, block = "Site", permutations = 36)
  expect_identical(blocked$settings$permutation_type, "exact")
  expect_equal(blocked$settings$permutations, choose(4, 2)^2)
  expect_equal(blocked$group_info$Site, g$Site)
  expect_error(get_differential_network(x, g, block = "Site", bootstrap = 10), "bootstrap")
  expect_error(get_differential_network(x, g, block = "Site", paired = TRUE), "exactly one")
})

test_that("topology refits each restricted pair and keeps unavailable metrics in the family", {
  z <- .multi_contrast_data()
  run <- function(groups) get_differential_topology(
    z$mat, z$meta, groups = groups, paired = TRUE, block = "Subject",
    permutations = 8, proc = "none", p.threshold = 1, r.threshold = .7, topology.bootstrap = 0
  )
  fit <- run(c("A", "B", "C"))
  pair <- run(c("A", "C"))
  expect_equal(nrow(fit$overall), 24)
  expect_equal(nrow(fit$estimates), 72)
  expect_identical(fit$settings$permutation_type, "monte_carlo")
  expect_identical(pair$settings$permutation_type, "exact")
  expect_equal(fit$pairwise[[2]]$topology$difference, pair$topology$difference)
  expect_equal(fit$pairwise[[2]]$topology$p_value, pair$topology$p_value)
  expect_equal(pair$topology$valid_permutations[pair$topology$Topology == "Edge"], 8)
  expect_true(is.na(fit$overall$p_value[fit$overall$Topology == "Stability"]))
  tab <- do.call(rbind, lapply(fit$pairwise, function(d) d$topology))
  expect_equal(tab$p_adjusted, stats::p.adjust(tab$p_value, method = "BH", n = 72))
  expect_s3_class(ggnetview_differential(fit$pairwise[[2]], topology = "Edge"), "ggplot")
})

test_that("ambiguous groups and confounded designs fail before permutation", {
  z <- .multi_contrast_data()
  run <- function(g = z$meta, ...) get_differential_network(
    z$mat, g, groups = c("A", "B", "C"), permutations = 1, ...
  )
  expect_error(get_differential_network(z$mat, z$meta), "comparisons")
  expect_error(run(paired = TRUE), "block")
  expect_error(run(block = "missing"), "block")
  expect_error(run(transform(z$meta, Subject = Group), block = "Subject"), "confounded")
  expect_error(run(transform(z$meta, Subject = NA), block = "Subject"), "nonmissing")
  expect_error(run(comparisons = "other"), "comparisons")
  expect_error(run(comparisons = list(c("A", "B"), c("B", "A"))), "reversed")
  expect_error(run(comparisons = list(c("A", "not_selected"))), "distinct")
  expect_error(run(comparisons = "overall", bootstrap = 3), "pairwise")
  # A and C are connected through B. Only the global test can include
  # both without asking for an impossible direct A-C contrast.
  z$meta$Site <- c(1, 1, 2, 1, 2, 2, 1, 1, 2)
  expect_error(run(block = "Site"), "share a block")
  expect_equal(nrow(run(block = "Site", comparisons = "overall")$overall), 3)
})
