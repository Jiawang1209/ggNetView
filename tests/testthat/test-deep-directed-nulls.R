deep_directed_dense_graph <- function() {
  arcs <- expand.grid(from = LETTERS[1:3], to = LETTERS[1:3], stringsAsFactors = FALSE)
  arcs <- arcs[arcs$from != arcs$to, ]
  arcs$weight <- 1
  suppressWarnings(suppressMessages(build_graph_from_df(arcs,
    directed = TRUE, module.method = "Walktrap")))
}

test_that("serial directed topology nulls retain graph capacity (N05)", {
  z <- suppressWarnings(get_network_topology(deep_directed_dense_graph(), bootstrap = 1)$topology)
  expect_equal(z$Random_nerwork[z$Topology == "Node"], 3)
  expect_equal(z$Random_nerwork[z$Topology == "Edge"], 6)
  expect_equal(z$Random_nerwork[z$Topology == "Density"], 1)
  expect_equal(z$Target_network[z$Topology == "Density"], 1)
})

test_that("parallel API directed nulls retain graph capacity (N05)", {
  z <- suppressWarnings(get_network_topology_parallel(deep_directed_dense_graph(), bootstrap = 1)$topology)
  expect_equal(z$Random_nerwork[z$Topology == "Node"], 3)
  expect_equal(z$Random_nerwork[z$Topology == "Edge"], 6)
  expect_equal(z$Random_nerwork[z$Topology == "Density"], 1)
  expect_equal(z$Target_network[z$Topology == "Density"], 1)
})
