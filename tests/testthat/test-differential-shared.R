test_that("edge and topology tests keep their policies when no permutation is usable", {
  # Build constant resampled groups for the active RNG kind. Mixing them
  # gives the two observed groups a perfect positive correlation.
  .ggnv_local_seed(1)
  draw <- sample.int(6, 3)
  x <- rep(1, 6)
  x[draw] <- 2
  labels <- rep("A", 6)
  labels[c(draw[1:2], which(x == 1)[1])] <- "B"
  m <- rbind(a = x, b = 10 * x)
  colnames(m) <- paste0("s", 1:6)
  g <- data.frame(Sample = colnames(m), Group = labels)
  edge <- get_differential_network(m, g, permutations = 1, seed = 1)
  topo <- get_differential_topology(m, g, permutations = 1, seed = 1, topology.bootstrap = 0)
  degree <- subset(topo$topology, Topology == "Degree")
  expect_identical(edge$settings$permutation_type, "monte_carlo")
  expect_identical(edge$group_info, topo$group_info)
  expect_identical(edge$sample_counts, topo$sample_counts)
  expect_identical(edge$edge_info$valid_permutations, 0)
  expect_identical(edge$edge_info$p_value, 1)
  expect_identical(degree$valid_permutations, 0L)
  expect_true(is.na(degree$p_value))
  expect_true(is.na(degree$significant))
})
