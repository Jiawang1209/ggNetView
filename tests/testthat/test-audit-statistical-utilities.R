# References use vegan's actual permutation statistics, not a second RNG run
# inside the implementation or an approximation from a one-sided p-value.
audit_stat_data <- function() {
  list(spec = data.frame(a = c(1, 7, 3, 9, 4, 2), b = c(8, 1, 5, 2, 6, 3)),
       env = data.frame(x = c(2, 3, 7, 1, 6, 4), y = c(3, 8, 2, 4, 1, 9)),
       ctrl = data.frame(z = c(5, 2, 9, 1, 3, 7)))
}

test_that("Mantel unnamed and partially named blocks select their actual columns", {
  x <- audit_stat_data()
  named <- mantel_between_blocks(x$spec, x$env,
    spec_select = list(spec1 = 1, second = 2),
    env_select = list(env1 = 1, last = 2), permutations = 19, seed = 41)
  unnamed <- mantel_between_blocks(x$spec, x$env,
    spec_select = list(1, 2), env_select = list(1, 2), permutations = 19, seed = 41)
  expect_equal(unnamed$Correlation, named$Correlation)
  expect_equal(unnamed$Pvalue, named$Pvalue)
  expect_equal(unique(unnamed$ID), c("spec1", "spec2"))
  expect_equal(unique(unnamed$Type), c("env1", "env2"))
  partial <- mantel_between_blocks(x$spec, x$env,
    spec_select = list(1, second = 2), env_select = list(1, last = 2),
    permutations = 19, seed = 41)
  expect_equal(partial, named)
})

test_that("partial Mantel uses complete control data without omission", {
  x <- audit_stat_data()
  result <- mantel_between_blocks(x$spec, x$env, test_type = "mantel.partial",
    env_ctrl = x$ctrl, na_omit = FALSE, permutations = 19, seed = 50)
  set.seed(51)
  ref <- vegan::mantel.partial(vegan::vegdist(x$spec, "euclidean"),
    vegan::vegdist(x$env[1], "euclidean"), vegan::vegdist(x$ctrl, "euclidean"),
    permutations = 19)
  expect_equal(result$Correlation[1], unname(ref$statistic))
  expect_equal(result$Pvalue[1], ref$signif)
  expect_equal(result, mantel_between_blocks(x$spec, x$env,
    test_type = "mantel.partial", env_ctrl = x$ctrl, permutations = 19, seed = 50))
})

test_that("partial Mantel rejects unmatched control sample counts before distance construction", {
  x <- audit_stat_data()
  for (omit in c(FALSE, TRUE)) {
    expect_error(mantel_between_blocks(x$spec, x$env,
      test_type = "mantel.partial", env_ctrl = x$ctrl[-1, , drop = FALSE],
      na_omit = omit, permutations = 19), "env_ctrl.*same number of rows")
  }
})

test_that("pairwise Mantel alternatives use exact permutation tails including ties", {
  x <- audit_stat_data()
  # Fixed schedule includes the identity twice to exercise equality in both tails.
  schedule <- rbind(1:6, 1:6, 6:1, c(3, 1, 6, 2, 5, 4), c(2, 5, 1, 6, 4, 3))
  for (method in c("pearson", "spearman", "kendall")) {
    ref <- vegan::mantel(dist(x$spec$a), dist(x$env$x),
      method = method, permutations = schedule)
    eps <- sqrt(.Machine$double.eps)
    expected <- c(
      two.sided = (1 + sum(abs(ref$perm) >= abs(ref$statistic) - eps)) / (nrow(schedule) + 1),
      less = (1 + sum(ref$perm <= ref$statistic + eps)) / (nrow(schedule) + 1),
      greater = ref$signif)
    for (alt in names(expected)) {
      got <- mantel_pairwise(x$spec[1], x$env[1], method = method,
        alternative = alt, permutations = schedule)
      expect_equal(got$Correlation, unname(ref$statistic))
      expect_equal(got$Pvalue, unname(expected[alt]), info = paste(method, alt))
    }
    omitted <- mantel_pairwise(x$spec[1], x$env[1], method = method, permutations = schedule)
    expect_equal(omitted$Pvalue, unname(expected["two.sided"]))
  }
  expect_true(is.na(mantel_pairwise(x$spec[1], x$env[1], permutations = 0)$Pvalue))
})

test_that("Mantel keeps existing greater-only wrappers and caller random stream", {
  x <- audit_stat_data()
  set.seed(912)
  before <- .Random.seed
  kinds <- RNGkind()
  pair <- mantel_pairwise(x$spec[1], x$env[1], alternative = "greater",
    permutations = 19, seed = 83)
  expect_identical(.Random.seed, before)
  expect_identical(RNGkind(), kinds)
  set.seed(84)
  ref <- vegan::mantel(dist(x$spec$a), dist(x$env$x), permutations = 19)
  expect_equal(pair$Pvalue, ref$signif)
  set.seed(912)
  block <- mantel_block_vs_col(x$spec, x$env, permutations = 19, seed = 83)
  expect_identical(.Random.seed, before)
  set.seed(84)
  ref <- vegan::mantel(vegan::vegdist(x$spec, "bray"),
    vegan::vegdist(x$env[1], "euclidean"), permutations = 19)
  expect_equal(block$Pvalue[1], ref$signif)
})

test_that("press matrices align matching labels before treating the diagonal", {
  C <- matrix(c(1, .8, -.2, .8, 1, .3, -.2, .3, 1), 3,
    dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  expected <- press_perturbation(cor_mat = C, source = "a")
  reordered <- press_perturbation(cor_mat = C[, c(3, 1, 2)], source = "a")
  expect_equal(reordered, expected)
})

test_that("press matrices reject duplicate, unmatched or incomplete node labels", {
  C <- matrix(c(1, .8, .8, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
  for (labels in list(c("a", "a"), c("a", "c"), c("a", ""), c("a", NA))) {
    bad <- C
    colnames(bad) <- labels
    expect_error(press_perturbation(cor_mat = bad), "names|labels")
    bad <- C
    rownames(bad) <- labels
    expect_error(press_perturbation(cor_mat = bad), "names|labels")
  }
})

test_that("SparCC one-replicate p-values retain a square matrix", {
  x <- matrix(((seq_len(80) * 17) %% 43) + 1, 20, 4,
    dimnames = list(NULL, letters[1:4]))
  got <- sparcc_pvalue_rcpp(x, iter = 2, inner_iter = 2, R = 1, seed = 902)
  expect_equal(dim(got), c(4L, 4L))
  expect_equal(dimnames(got), list(letters[1:4], letters[1:4]))
  expect_equal(diag(got), rep(0, 4), ignore_attr = TRUE)
  expect_equal(got, t(got))
  expect_true(all(is.nan(got[upper.tri(got)])))
})

test_that("SparCC default bootstrap math and serial or parallel RNG are preserved", {
  x <- matrix(((seq_len(80) * 17) %% 43) + 1, 20, 4,
    dimnames = list(NULL, letters[1:4]))
  # The old fixture excluded unrelated pairs on tied maxima. Recomputed
  # independently in R using a symmetric mask and the retained degrees.
  # test-usage-inference.R also checks the first tied step analytically.
  expected <- matrix(c(0, .1, .1, 0, .1, 0, .1, 0, .1, .1, 0, .7, 0, 0, .7, 0), 4,
    dimnames = list(letters[1:4], letters[1:4]))
  # With exclusions disabled, retain the exact pre-fix bootstrap result.
  no_exclusions <- matrix(c(0, .1, .1, .3, .1, 0, .1, .1, .1, .1, 0, .1, .3, .1, .1, 0), 4,
    dimnames = list(letters[1:4], letters[1:4]))
  set.seed(394)
  before <- .Random.seed
  kinds <- RNGkind()
  expect_equal(sparcc_pvalue_rcpp(x, seed = 902), expected)
  expect_equal(sparcc_pvalue_rcpp(x, seed = 902, th = 1), no_exclusions)
  expect_identical(.Random.seed, before)
  expect_identical(RNGkind(), kinds)
  if (.Platform$OS.type != "windows") {
    first <- sparcc_pvalue_rcpp(x, iter = 2, inner_iter = 2, R = 2, ncpus = 2, seed = 902)
    expect_identical(.Random.seed, before)
    expect_identical(RNGkind(), kinds)
    expect_equal(first, sparcc_pvalue_rcpp(x, iter = 2, inner_iter = 2,
      R = 2, ncpus = 2, seed = 902))
    expect_identical(.Random.seed, before)
  }
})
