test_that("MB symmetrization applies the sign of a tied maximum only once", {
  beta <- Matrix::Matrix(rbind(
    c(0, -.5, .4, -.6),
    c(-.5, 0, -.1, .3),
    c(-.4, .2, 0, 0),
    c(.2, .3, 0, 0)
  ), sparse = TRUE)
  expected <- rbind(
    c(0, -.5, -.4, -.6),
    c(-.5, 0, .2, .3),
    c(-.4, .2, 0, 0),
    c(-.6, .3, 0, 0)
  )
  expect_equal(as.matrix(symBeta_local(beta)), expected)
  expect_equal(as.matrix(symBeta_local(Matrix::t(beta))), expected)
  expect_equal(as.matrix(symBeta_local(beta, "ave")),
               (as.matrix(beta) + t(as.matrix(beta))) / 2)
  expect_equal(as.matrix(symBeta_local(Matrix::Matrix(0, 3, 3, sparse = TRUE))),
               matrix(0, 3, 3))
})

test_that("MB retains negative associations through the public matrix and graph APIs", {
  x <- cbind(t1 = 1:60, t2 = 60:1)
  rownames(x) <- paste0("s", 1:60)
  beta <- spieceasi_matrix_rcpp(x, method = "mb", output = "beta",
    pulsar.select = FALSE, verbose = FALSE, lambda = c(1, .5))
  expect_lt(beta[1, 2], 0)
  expect_equal(beta[1, 2], beta[2, 1])
  g <- suppressMessages(build_graph_from_mat(t(x), method = "SpiecEasi", seed = 1115))
  expect_lt(igraph::E(g)$correlation, 0)
  expect_equal(as.character(igraph::E(g)$corr_direction), "Negative")
  expect_equal(igraph::E(g)$weight, abs(igraph::E(g)$correlation))
})

test_that("SparCC removes both directions of one pair when maxima tie", {
  # Reconstruct the first Dirichlet draw and its log-ratio variances in R.
  # The first two maxima in column-major order are (3,1) and (3,2).
  set.seed(5)
  x <- matrix(stats::rpois(32, 5), 8, 4)
  draws <- matrix(stats::rgamma(length(x), t(x) + 1), 8, 4, byrow = TRUE)
  variation <- outer(1:4, 1:4, Vectorize(function(i, j) {
    stats::var(log(draws[, i] / draws[, j]))
  }))
  M <- matrix(1, 4, 4) + diag(2, 4)
  estimate <- function(work, M) {
    v <- pmax(solve(M, rowSums(work)), 1e-4)
    r <- stats::cov2cor((outer(v, v, "+") - variation) / 2)
    pmax(pmin(r, 1), -1)
  }
  first <- abs(estimate(variation, M))
  diag(first) <- 0
  expect_equal(which(first == 1)[1:2], c(3L, 7L))
  pair <- c(3, 1)
  work <- variation
  work[pair, pair] <- 0
  M[pair, pair] <- M[pair, pair] - 1
  set.seed(5)
  x <- matrix(stats::rpois(32, 5), 8, 4)
  actual <- sparcc_matrix_rcpp(x, iter = 1, inner_iter = 1)
  expect_equal(unname(actual), estimate(work, M), tolerance = 1e-9)
})
