test_that("membership tests use shared IDs while profiles use complete modules", {
  # A has two extra nodes, including an entire module. Absent members and
  # unused factor levels must not enter the overlap-test background.
  g <- igraph::make_empty_graph(6, directed = FALSE)
  g <- igraph::add_edges(g, c(1, 2, 2, 3, 2, 5, 3, 4))
  igraph::V(g)$name <- paste0("id_", 1:6)
  igraph::V(g)$Modularity <- factor(c("A", "A", "A", "B", "A", "C"),
                                     levels = c("unused", "B", "A", "C"))
  h <- igraph::add_vertices(igraph::make_ring(3), 2L)
  igraph::V(h)$name <- c("id_3", "id_2", "id_1", "id_4", "new")
  igraph::V(h)$Modularity <- c("X", "X", "X", "Y", "Z")
  result <- get_module_preservation(list(source = g, target = h))
  d <- result$overlap
  both <- d[d$modA == "A" & d$modB == "X", ]
  expect_equal(nrow(d), 4L)
  expect_equal(both$sizeA, 3L)
  expect_equal(both$full_size_a, 4L)
  expect_equal(both$overlap_coef, 1)
  expect_equal(both$retention_a, 3 / 4)
  expect_equal(both$density_a, 0.5)
  expect_equal(both$delta_density, 0.5)
  expect_equal(both$hubs_a, 1)
  expect_equal(both$hubs_b, 3)
  expect_equal(both$hub_retention, 1)
  expect_true(is.na(d$hub_retention[d$modA == "B"][1]))
  expect_true(is.na(d$density_b[d$modB == "Y"][1]))
  expect_equal(both$pvalue, 1 / 4)
  expect_equal(d$FDR, stats::p.adjust(d$pvalue, method = "BH"))
  expect_equal(result$summary$preserved, 2)
  expect_equal(result$summary$disappeared, 1)
  expect_equal(result$summary$emerged, 1)
  restricted <- get_module_preservation(list(A = g, B = h), alpha = 0.05)
  expect_false(any(restricted$overlap$matched))
  expect_equal(restricted$summary$unmatched, 4L)
  igraph::V(g)$key <- igraph::V(g)$name == "id_5"
  igraph::V(h)$key <- igraph::V(h)$name == "id_1"
  custom <- get_module_preservation(list(A = g, B = h), hub_col = "key")
  expect_equal(custom$overlap$hub_retention[custom$overlap$modA == "A"], c(0, 0))
})

test_that("split, merge and many-to-many events are counted only once", {
  make <- function(module) {
    g <- igraph::make_ring(8)
    igraph::V(g)$name <- as.character(1:8)
    igraph::V(g)$community <- module
    g
  }
  graphs <- list(a = make(rep("full", 8)), b = make(rep(c("L", "R"), each = 4)),
                 c = make(rep(c("L", "R"), 4)))
  res <- get_module_preservation(graphs, module_col = "community", comparisons = "adjacent")
  expect_equal(res$summary$split, c(1L, 0L))
  expect_equal(res$summary$reorganized, c(0L, 1L))
  expect_identical(res$module_info$status, rep(c("split", "reorganized"), c(3L, 4L)))
  ref <- get_module_preservation(graphs, module_col = "community", reference = "b")
  expect_equal(ref$summary$merged, c(1L, 0L))
  expect_equal(ref$summary$group_a, c("b", "b"))
  strict <- get_module_preservation(graphs, module_col = "community", min_shared = 3L)
  expect_equal(strict$summary$unmatched, c(0L, 0L, 4L))
  expect_error(get_module_preservation(graphs, module_col = "community", min_shared = 0), "min_shared")
  expect_error(get_module_preservation(graphs, min_overlap = 2), "min_overlap")
  expect_error(get_module_preservation(graphs, alpha = -1), "alpha")
  expect_error(get_module_preservation(graphs, module_col = "community", hub_col = "name"), "hub_col")
})

test_that("empty networks, directed edges, and Others have explicit behavior", {
  g <- igraph::make_ring(3L, directed = TRUE)
  igraph::V(g)$name <- letters[1:3]
  igraph::V(g)$Modularity <- "Others"
  blank <- igraph::make_empty_graph(directed = TRUE)
  graphs <- list(a = g, b = g, c = blank)
  expect_equal(nrow(get_module_preservation(graphs)$module_info), 0L)
  d <- get_module_preservation(graphs, include_others = TRUE)
  expect_equal(d$summary$disappeared, c(0L, 1L, 1L))
  expect_equal(d$overlap$density_a, 0.5)
  expect_equal(d$overlap$hub_retention, 1)
  expect_equal(nrow(get_module_preservation(list(x = blank, y = blank))$overlap), 0L)
})
