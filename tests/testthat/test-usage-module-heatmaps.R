test_that("module heatmaps accept any documented module column on a plain tbl_graph", {
  set.seed(2026)
  samples <- paste0("s", 1:16)
  ids <- paste0("otu", 1:10)
  modules <- rep(c("A", "B"), c(4, 6))
  edges <- data.frame(from = ids, to = c(ids[-1], ids[1]), weight = seq_along(ids))
  otu <- matrix(runif(160), 10, dimnames = list(ids, samples))
  env <- data.frame(temp = rnorm(16), pH = rnorm(16), salts = rnorm(16),
                    row.names = samples)
  for (column in c("Modularity", "modularity3", "modularity2")) {
    nodes <- data.frame(name = ids, label = rev(ids))
    nodes[[column]] <- if (column == "modularity2") {
      factor(modules, levels = c("B", "A"), ordered = TRUE)
    } else modules
    graph <- tidygraph::tbl_graph(nodes, edges, directed = FALSE)
    original <- igraph::vertex_attr(graph)
    for (kind in c("block_vs_col", "col_vs_col")) {
      res <- suppressMessages(ggnetview_modularity_heatmaps(
        graph, env, otu, env_select = list(E = 1:3), orientation = "top_right",
        relation_method = "mantel", mantel_kind = kind, permutations = 9L
      ))
      expect_equal(nrow(res[[3]]), 6L)
      expect_setequal(as.character(res[[3]]$ID), unique(modules))
      expect_true(all(is.finite(res[[3]]$Correlation)))
      expect_s3_class(ggplot2::ggplotGrob(res[[1]]), "gtable")
      layer <- Filter(function(l) inherits(l$geom, "GeomPoint") &&
        "Degree" %in% names(l$data), res[[1]]$layers)[[1]]
      shown <- layer$data[match(ids, layer$data$name), ]
      expect_equal(as.character(shown$Modularity), modules)
      expect_equal(shown$label, rev(ids))
      expect_equal(unname(shown$Degree), rep(2, length(ids)))
      expect_identical(igraph::vertex_attr(graph), original)
    }
  }
})
