.audit_plot_runtime <- function() {
  ref <- dget(testthat::test_path("fixtures", "released-plot-runtime.R"))
  current <- vapply(names(ref$versions), function(p) as.character(utils::packageVersion(p)), character(1))
  testthat::skip_if(!identical(ref$platform, R.version$platform) ||
                     !identical(ref$R, as.character(getRversion())) ||
                     !identical(ref$versions, current),
                   "Captured plot regression data targets a different R/dependency runtime")
}

test_that("released signatures keep their order and defaults with documented additions", {
  released <- readRDS(testthat::test_path("fixtures", "released-formals.rds"))
  expect_setequal(getNamespaceExports("ggNetView"), c(
    names(released), "ggnetview_density", "get_network_stability",
    "get_network_sensitivity", "get_differential_network",
    "ggnetview_differential", "ggnetview_stability", "get_differential_topology",
    "get_network_overlap", "get_network_rewiring", "get_module_preservation",
    "get_node_role_transition", "ggnetview_role_transition", "get_node_robustness",
    "get_network_critical_point", "ggnetview_perturbation_heatmap"
  ))
  attack <- released$get_network_perturbation
  expect_identical(attack$strategy, quote(c("random", "targeted", "module", "manual")))
  attack["graph_obj"] <- list(NULL)
  attack$strategy <- quote(c("random", "targeted", "module", "manual", "group"))
  released$get_network_perturbation <- as.pairlist(c(attack, alist(
    graph_obj_list = NULL, group_by = NULL, null_model = c("none", "random", "degree", "abundance"),
    abundance_col = NULL, match_bins = 5L, adaptive = FALSE, return_graph = FALSE,
    keep_isolates = TRUE, update_centrality = TRUE, recompute_modules = FALSE,
    exclude = c("Unassigned", "Unclassified", "Unknown", "Others")
  )))
  for (nm in c("ggNetView", "ggNetView_multi_link")) {
    expect_identical(released[[nm]]$module_outline_method, quote(c("spline", "kde")))
    released[[nm]]$module_outline_method <- quote(c("spline", "kde", "mascarade"))
    released[[nm]] <- as.pairlist(c(released[[nm]], alist(
      module_strength = 0, prevent_overlap = FALSE, overlap_padding = 0.1,
      overlap_span_mm = NULL, iterations = NULL, gravity = 1, scaling_ratio = 2,
      linlog = FALSE, strong_gravity = FALSE,
      node_order = NULL, center_module = NULL, core_by = NULL
    )))
  }
  expect_identical(released$ggNetView$module_label_layout,
                   quote(c("two_column", "two_column_follow", "label_circle")))
  released$ggNetView$module_label_layout <-
    quote(c("two_column", "two_column_follow", "label_circle", "above"))
  released$ggNetView <- as.pairlist(c(released$ggNetView, alist(
    node_label_size_range = c(2.5, 6), node_label_family = "", node_label_check_overlap = FALSE
  )))
  # All original arguments (including ... and the positional seed) stay put.
  matrix_options <- alist(transfrom.method = "none", r.threshold = NULL,
                          p.threshold = NULL, method = "cor", cor.method = "pearson",
                          proc = "holm", SpiecEasi.method = "mb", sparcc_R = 20,
                          edge_scope = "cross")
  for (nm in c("build_graph_from_double_mat", "build_graph_from_double_mat_with_module",
               "build_graph_from_multi_mat")) {
    released[[nm]] <- as.pairlist(c(released[[nm]], matrix_options))
  }
  for (nm in c("ggNetView", "ggNetView_multi_link")) {
    released[[nm]] <- as.pairlist(c(released[[nm]], alist(layout_reference = NULL)))
  }
  for (nm in c("build_graph_from_mat", "build_graph_from_double_mat",
               "build_graph_from_double_mat_with_module", "build_graph_from_multi_mat")) {
    released[[nm]] <- as.pairlist(c(released[[nm]], alist(keep_stats = FALSE)))
  }
  for (nm in names(released)) {
    value <- getExportedValue("ggNetView", nm)
    signature <- if (is.function(value)) formals(value) else class(value)
    expect_identical(signature, released[[nm]], info = nm)
  }
})

test_that("unaffected network plots retain released layers coordinates and outlines", {
  .audit_plot_runtime()
  released <- readRDS(testthat::test_path("fixtures", "released-plots.rds"))
  data(ppi_example, package = "ggNetView")
  g <- suppressMessages(build_graph_from_df(ppi_example$ppi, ppi_example$annotation))
  for (ly in c("fr", "gephi", "circle", "WGCNA", "circular_modules_equal_gephi_layout")) {
    for (outline in c(FALSE, TRUE)) {
      key <- paste(ly, outline)
      args <- list(graph_obj = g, layout = ly, module_outline = outline,
                   module_label = TRUE, return_layout = TRUE, seed = 1115)
      p <- suppressWarnings(do.call(ggNetView, args))
      expect_equal(p$layout_data$graph_ly_final[c("name", "x", "y")],
                   released[[key]]$coords, tolerance = 1e-10, info = key)
      built <- suppressWarnings(ggplot2::ggplot_build(p$plot))
      expect_equal(built$data, released[[key]]$layers, tolerance = 1e-10, info = key)
    }
  }
})

test_that("previously working annotated dendrogram keeps its layers", {
  .audit_plot_runtime()
  released <- readRDS(testthat::test_path("fixtures", "released-plots.rds"))
  g <- build_graph_from_enrichGO(data.frame(ONTOLOGY = c("BP", "BP", "CC"),
    ID = c("GO:1", "GO:2", "GO:3"), Count = c(5, 3, 2)))
  g <- tidygraph::mutate(g, name = node, modularity3 = "1",
                        Modularity = factor("1"), Degree = tidygraph::centrality_degree())
  p <- ggNetView(g, layout = "dendrogram")
  expect_equal(ggplot2::ggplot_build(p)$data, released[["existing-go"]]$layers,
               tolerance = 1e-10)
})

test_that("previously working pie plots retain released seeded coordinates and layers", {
  .audit_plot_runtime()
  released <- readRDS(testthat::test_path("fixtures", "released-plots.rds"))
  ig <- igraph::make_ring(4)
  igraph::V(ig)$modularity <- factor(rep("1", 4))
  igraph::V(ig)$modularity2 <- factor(rep("1", 4))
  igraph::V(ig)$modularity3 <- rep("1", 4)
  igraph::V(ig)$Modularity <- factor(rep("1", 4))
  igraph::V(ig)$Degree <- igraph::degree(ig)
  igraph::V(ig)$name <- LETTERS[1:4]
  igraph::V(ig)$X <- c(1, 2, 3, 4)
  igraph::V(ig)$Y <- c(4, 3, 2, 1)
  g <- tidygraph::as_tbl_graph(ig)
  for (ly in c("fr", "nicely", "randomly", "circle")) {
    p <- ggNetView(g, layout = ly, group_by = "pie", seed = 123)
    expect_equal(ggplot2::ggplot_build(p)$data,
                 released[[paste("existing-pie", ly)]]$layers,
                 tolerance = 1e-10, info = ly)
  }
})


test_that("legacy pie metadata before the identifier is not a component", {
  .audit_plot_runtime()
  released <- readRDS(testthat::test_path("fixtures", "released-plots.rds"))
  ref <- released[["existing-pie-metadata"]]
  p <- ggNetView(ref$graph, layout = "circle", group_by = "pie", seed = 123)
  expect_equal(ggplot2::ggplot_build(p)$data, ref$layers, tolerance = 1e-10)
})

test_that("previously working pie preparation does not require Modularity", {
  .audit_plot_runtime()
  released <- readRDS(testthat::test_path("fixtures", "released-plots.rds"))
  for (ly in c("fr", "nicely", "randomly")) {
    ref <- released[[paste("minimal-pie", ly)]]
    p <- ggNetView(ref$graph, layout = ly, group_by = "pie", seed = 123)
    expect_equal(ggplot2::ggplot_build(p)$data, ref$layers, tolerance = 1e-10, info = ly)
  }
})
