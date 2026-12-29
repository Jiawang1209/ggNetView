.perturb_example <- function() {
  ig <- igraph::make_star(7, mode = "undirected")
  igraph::V(ig)$name <- letters[1:7]
  igraph::V(ig)$Family <- c("A", "B", "B", "C", "C", NA, "Unassigned")
  igraph::V(ig)$abundance <- c(5, 1, 1, 2, 2, 3, 3)
  igraph::E(ig)$weight <- seq_len(6)
  tidygraph::as_tbl_graph(ig)
}

test_that("one group is one deletion and fixed sets agree with legacy APIs", {
  g <- .perturb_example()
  a <- get_network_perturbation(g, "group", group_by = "Family", target = "all", return_graph = TRUE)
  b <- get_network_perturbation(g, "manual", target = c("b", "c"), return_graph = TRUE)
  m <- get_network_perturbation(g, "module", module_col = "Family", target = "B")
  expect_identical(names(a$graph), c("A","B","C"))
  expect_equal(a$curve$value[a$curve$target == "B"], m$curve$value)
  expect_equal(b$curve$value, m$curve$value)
  expect_identical(b$removed_nodes$name, c("b","c"))
  expect_equal(nrow(b$removed_edges), 2)
  expect_equal(igraph::vcount(b$graph), 5)
  expect_equal(get_graph_nodes(b$graph)$Degree, c(4, rep(1,4)))
  expect_equal(get_graph_nodes(b$graph)$Strength, c(18,3:6))
  expect_equal(igraph::vcount(a$graph$A), 6)
  expect_equal(igraph::vcount(g), 7)
  expect_equal(nrow(a$topology), 24)
  expect_true(all(is.na(a$topology$relative_loss[a$topology$before == 0])))
  z <- get_network_perturbation(g, "manual", target="a", keep_isolates=FALSE, return_graph=TRUE)
  expect_equal(igraph::vcount(z$graph), 0)
  expect_equal(z$topology$after, rep(0,8))
  expect_equal(sum(z$removed_nodes$reason == "isolated"), 6)
})

test_that("network lists track absent targets, preserving identifiers and order", {
  g <- .perturb_example()
  h <- tidygraph::mutate(g, Family = ifelse(Family == "B","D", Family))
  a <- get_network_perturbation(graph_obj_list=list("A|B"=g, Z=h),strategy="group",
                               group_by="Family", target="all",return_graph=TRUE)
  expect_identical(names(a$graph),c("A|B","Z"))
  expect_null(a$graph$Z$B)
  d <- subset(a$topology, network == "Z" & target == "B")
  expect_equal(nrow(d),8)
  expect_true(all(is.na(d$after) & d$status == "absent"))
  expect_no_error(ggplot2::ggplot_build(ggnetview_perturbation_heatmap(a)))
  expect_error(get_network_perturbation(graph_obj_list=list(g,g)), "named")
  expect_error(get_network_perturbation(g, "group", group_by="bad"), "bad")
  expect_error(get_network_perturbation(g, "manual", target="bad"), "No nodes")
  expect_error(get_network_perturbation(g, "group", group_by="Family",target="bad"), "No nodes")
})

test_that("matched removal preserves strata, handles deterministic nulls and restores RNG", {
  g <- .perturb_example()
  set.seed(999)
  run <- function(model) get_network_perturbation(g, "group", group_by="Family",
    target="A", null_model=model, abundance_col="abundance", bootstrap=49, seed=27)
  rng <- .Random.seed
  deg <- run("degree")
  expect_identical(.Random.seed, rng)
  d <- subset(deg$topology, metric=="LCC_fraction")
  expect_equal(d$null_mean, d$loss)
  expect_equal(d$null_sd,0)
  expect_true(is.na(d$SES))
  expect_equal(d$p_value,1)
  random <- run("random")
  expect_identical(random$topology,run("random")$topology)
  expect_gt(subset(random$topology,metric=="LCC_fraction")$SES,0)
  expect_true(all(random$topology$FDR >= random$topology$p_value,na.rm=TRUE))
  expect_true(all(run("abundance")$topology$n_null >= 0))
  expect_error(get_network_perturbation(g, "manual", target="a", null_model="abundance"),
               "abundance_col")
})

test_that("isomorphic nulls and mixed annotations remain interpretable", {
  ring <- igraph::make_ring(9)
  igraph::V(ring)$name <- letters[1:9]
  igraph::V(ring)$modularity <- 1:9
  a <- tidygraph::as_tbl_graph(ring)
  b <- tidygraph::mutate(a, modularity = factor(modularity))
  x <- get_network_perturbation(graph_obj_list = list(A = a, B = b),
       strategy = "manual", target = "a", null_model = "degree",
       bootstrap = 29, seed = 1, return_graph = TRUE)
  d <- subset(x$topology, metric %in% c("Natural_connectivity", "Efficiency"))
  expect_true(all(d$null_sd == 0 & d$p_value == 1 & is.na(d$SES)))
  expect_identical(x$removed_nodes$modularity, c("1","1"))
  run <- function() get_network_perturbation(a, "targeted", centrality = "eigenvector",
    fractions = 1/3, return_graph = TRUE, seed = 2, plot = FALSE)
  set.seed(422)
  old <- .Random.seed
  one <- run()
  expect_identical(old, .Random.seed)
  set.seed(311)
  expect_identical(one$removed_nodes, run()$removed_nodes)
})
