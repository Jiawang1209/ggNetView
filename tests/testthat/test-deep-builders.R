deep_builder_fixture <- function() {
  ed <- data.frame(from = c("A", "B", "A"), to = c("B", "C", "C"),
    weight = c(.8, -.4, .3), channel = c("x", "y", "z"))
  ann <- data.frame(name = LETTERS[1:3], Modularity = c("M1", "M1", "M2"))
  a <- matrix(c(0, .8, .3, .8, 0, -.4, .3, -.4, 0), 3,
    dimnames = list(LETTERS[1:3], LETTERS[1:3]))
  list(edge = ed, annotation = ann, adjacency = a)
}
deep_builder_pairs <- function(g, attr = "correlation") {
  e <- igraph::as_data_frame(g, what = "edges")
  keys <- vapply(seq_len(nrow(e)), function(i) paste(sort(c(e$from[i], e$to[i])), collapse = ":"), "")
  out <- stats::setNames(e[[attr]], keys)
  out[order(names(out))]
}

test_that("BF01 module builder accepts unweighted edges with supplied modules", {
  x <- deep_builder_fixture()
  g <- suppressMessages(build_graph_from_module(x$edge[1:2], x$annotation))
  expect_equal(igraph::ecount(g), 3L)
  expect_equal(igraph::E(g)$weight, rep(1, 3))
  expect_equal(igraph::E(g)$correlation, rep(1, 3))
  expect_equal(as.character(igraph::V(g)$Modularity),
    x$annotation$Modularity[match(igraph::V(g)$name, x$annotation$name)])
})

test_that("BF02 adjacency module builder retains asymmetric directed associations", {
  x <- deep_builder_fixture()
  a <- x$adjacency
  a[lower.tri(a)] <- 0
  g <- suppressMessages(build_graph_from_adj_mat_module(a, x$annotation, directed = TRUE))
  expect_true(igraph::is_directed(g))
  e <- igraph::as_data_frame(g, what = "edges")
  expect_setequal(paste(e$from, e$to), c("A B", "A C", "B C"))
  expect_equal(unname(deep_builder_pairs(g)), c(.8, .3, -.4))
  expect_false(igraph::is_directed(suppressMessages(build_graph_from_adj_mat_module(x$adjacency, x$annotation))))
})

test_that("BF03 node edge builder preserves attributes and combines duplicate weights", {
  x <- deep_builder_fixture()
  edge <- rbind(x$edge, transform(x$edge[1, ], weight = .2, channel = "later"))
  g <- suppressMessages(build_graph_from_node_edge(x$annotation[1], edge))
  expect_equal(deep_builder_pairs(g, "channel"), c("A:B" = "x", "A:C" = "z", "B:C" = "y"))
  expect_equal(deep_builder_pairs(g), c("A:B" = 1, "A:C" = .3, "B:C" = -.4))
})

test_that("BF04 node utilities ignore active edge table", {
  x <- deep_builder_fixture()
  g <- suppressMessages(build_graph_from_module(x$edge, x$annotation))
  ge <- tidygraph::activate(g, edges)
  expect_equal(get_graph_nodes(ge), get_graph_nodes(g))
  ordered <- order_graph(ge, c("M2", "M1", "Others"))
  expect_equal(levels(get_graph_nodes(ordered)$Modularity), c("M2", "M1", "Others"))
  sg <- suppressMessages(get_subgraph(ge, "M1"))
  expect_setequal(igraph::V(sg$sub_graph_select)$name, c("A", "B"))
  expect_equal(tidygraph::active(ge), "edges")
})

test_that("BF05 absent methods never vote in threshold or topk consensus", {
  x <- deep_builder_fixture()
  z <- x$adjacency * 0
  one <- z; one[1, 2] <- one[2, 1] <- .9
  for (binarize in c("threshold", "topk")) {
    args <- list(binarize = binarize, binarize_topk = 1)
    for (method in c("majority_vote", "intersection")) {
      g <- suppressMessages(do.call(build_graph_from_consensus, c(list(adj_list = list(one, z, z), method = method), args)))
      expect_equal(igraph::ecount(g), 0L, info = paste(method, binarize))
    }
    g <- suppressMessages(do.call(build_graph_from_consensus, c(list(adj_list = list(one, z, z), method = "majority_vote", min_methods = 1), args)))
    expect_equal(igraph::E(g)$correlation, .9)
  }
})

test_that("BF06 optional annotations preserve generated schema and annotation values", {
  x <- deep_builder_fixture()
  ann <- transform(x$annotation, Degree = c(91, 92, 93), Modularity_annotation = "existing", trait = "ok")
  mat <- rbind(A = 1:10, B = 1:10 + .1, C = 10:1)
  colnames(mat) <- paste0("S", seq_len(ncol(mat)))
  builders <- list(
    function() build_graph_from_adj_mat(x$adjacency, node_annotation = ann),
    function() build_graph_from_mat(mat, method = "cor", p.threshold = 1, node_annotation = ann),
    function() build_graph_from_igraph(igraph::graph_from_data_frame(x$edge, directed = FALSE), node_annotation = ann),
    function() build_graph_from_wgcna(x$edge[1:3], module = data.frame(ID = LETTERS[1:3], Module = c("red", "red", "blue")), node_annotation = ann))
  for (builder in builders) {
    nodes <- get_graph_nodes(suppressMessages(builder()))
    expect_true(all(c("Modularity", "Degree", "trait", "Modularity_annotation", "Degree_annotation") %in% names(nodes)))
    expect_true(is.factor(nodes$Modularity))
    expect_equal(nodes$Degree_annotation, ann$Degree[match(nodes$name, ann$name)])
    annotation_cols <- grep("^Modularity_annotation", names(nodes), value = TRUE)
    expect_equal(length(annotation_cols), 2L)
    expect_true(any(vapply(nodes[annotation_cols], function(v) identical(as.character(v), ann$Modularity[match(nodes$name, ann$name)]), logical(1))))
    expect_true(any(vapply(nodes[annotation_cols], function(v) all(v == "existing"), logical(1))))
  }
})

test_that("BF07 STRING factor scores use values rather than factor codes", {
  d <- data.frame(node1 = c("A", "B", "A"), node2 = c("B", "C", "C"), combined_score = factor(c(".8", ".4", ".3")))
  g <- suppressMessages(build_graph_from_stringdb(d, score_threshold = .7))
  expect_equal(igraph::ecount(g), 1L)
  expect_equal(igraph::E(g)$correlation, .8)
  expect_setequal(igraph::V(g)$name, c("A", "B"))
})

test_that("BF08 signed builders supply consistent direction metadata", {
  x <- deep_builder_fixture()
  graphs <- list(
    suppressMessages(build_graph_from_df(x$edge)),
    suppressMessages(build_graph_from_module(x$edge, x$annotation)),
    suppressMessages(build_graph_from_node_edge(x$annotation[1], x$edge)),
    suppressMessages(build_graph_from_stringdb(data.frame(node1 = x$edge$from, node2 = x$edge$to, combined_score = x$edge$weight))))
  for (g in graphs) {
    expect_equal(igraph::E(g)$corr_direction, ifelse(igraph::E(g)$correlation > 0, "Positive", "Negative"))
    expect_equal(igraph::E(g)$weight, abs(igraph::E(g)$correlation))
  }
})

test_that("BF09 empty builder graphs support info and subgraph extraction", {
  z <- deep_builder_fixture()$adjacency * 0
  g <- suppressMessages(build_graph_from_consensus(list(z, z)))
  info <- get_info_from_graph(g)
  expect_equal(nrow(info$node_info), 0L)
  expect_equal(nrow(info$edge_info), 0L)
  sg <- suppressMessages(get_subgraph(g, "missing"))
  expect_identical(sg$sub_graph_all, list())
  expect_identical(sg$stat_module, data.frame(Module = character(), Number = integer()))
  expect_equal(igraph::vcount(sg$sub_graph_select), 0L)
})

test_that("BF10 named TOM is aligned without relabeling association identity", {
  a <- abs(deep_builder_fixture()$adjacency); diag(a) <- 1
  mat <- matrix(1, 2, 3, dimnames = list(NULL, c("C", "B", "A")))
  edges <- trans_TOM_in_WGCNA(a, mat)
  g <- igraph::graph_from_data_frame(edges, directed = FALSE)
  expect_equal(deep_builder_pairs(g, "weight"), c("A:B" = .8, "A:C" = .3, "B:C" = .4))
  dimnames(a) <- NULL
  legacy <- trans_TOM_in_WGCNA(a, mat)
  expect_identical(legacy$from, c("C", "C", "B"))
  expect_equal(legacy$weight, c(.8, .3, .4))
})

test_that("BF10 inconsistent TOM feature sets fail before identity can be lost", {
  a <- abs(deep_builder_fixture()$adjacency)
  mat <- matrix(1, 2, 3, dimnames = list(NULL, c("A", "B", "unknown")))
  expect_error(trans_TOM_in_WGCNA(a, mat), "[Ff]eature|[Nn]ame|[Ii][Dd]")
})

test_that("BF11 topk consensus includes every nonzero tie at the cutoff", {
  a <- matrix(1, 3, 3, dimnames = list(LETTERS[1:3], LETTERS[1:3])); diag(a) <- 0
  g <- suppressMessages(build_graph_from_consensus(list(a, a), method = "intersection", binarize = "topk", binarize_topk = 1))
  expect_equal(igraph::ecount(g), 3L)
})

test_that("BF12 WGCNA and cor use strict p value cutoffs at equality", {
  mat <- rbind(A = 1:12, B = 1:12)
  colnames(mat) <- paste0("S", seq_len(ncol(mat)))
  skip_if_not_installed("WGCNA")
  g <- suppressMessages(build_graph_from_mat(mat, method = "WGCNA", r.threshold = 0, p.threshold = 0, proc = "none"))
  expect_equal(igraph::ecount(g), 0L)
  mat[2, 12] <- 15
  cutoff <- psych::corr.test(t(mat), adjust = "none")$p[1, 2]
  g <- suppressMessages(build_graph_from_mat(mat, method = "cor", r.threshold = 0, p.threshold = cutoff, proc = "none"))
  expect_equal(igraph::ecount(g), 0L)
})

test_that("B27 WGCNA defaults explain required modules without inferring assignments", {
  edge <- deep_builder_fixture()$edge[1:3]
  expect_error(build_graph_from_wgcna(edge), "`module`.*ID.*Module")
  expect_error(build_graph_from_wgcna(edge, module = data.frame(ID = LETTERS[1:3])), "`module`.*ID.*Module")
  module <- data.frame(ID = LETTERS[1:4], Module = c("red", "red", "blue", "grey"))
  g <- suppressMessages(build_graph_from_wgcna(edge, module = module))
  expect_setequal(igraph::V(g)$name, LETTERS[1:4])
  expect_equal(as.character(igraph::V(g)$Modularity), module$Module[match(igraph::V(g)$name, module$ID)])
})

test_that("PF12 order_graph records explicit order and synchronizes module fields", {
  x <- deep_builder_fixture()
  g <- suppressMessages(build_graph_from_module(x$edge, x$annotation))
  g <- tidygraph::mutate(g, modularity = Modularity)
  ordered <- order_graph(g, c("M2", "M1", "Others"))
  expect_true(isTRUE(igraph::graph_attr(ordered, ".modularity_user_ordered")))
  nodes <- get_graph_nodes(ordered)
  expect_identical(nodes$Modularity, nodes$modularity2)
  expect_identical(nodes$Modularity, nodes$modularity)
  expect_identical(as.character(nodes$Modularity), nodes$modularity3)
  expect_equal(levels(nodes$Modularity), c("M2", "M1", "Others"))
})

test_that("B27 numeric long-format TOM edge matrices remain accepted", {
  edge <- matrix(c(1, 2, .8, 2, 3, .4), ncol = 3, byrow = TRUE,
    dimnames = list(NULL, c("from", "to", "weight")))
  module <- data.frame(ID = as.character(1:3), Module = c("red", "red", "blue"))
  g <- suppressMessages(build_graph_from_wgcna(edge, module = module))
  expect_setequal(igraph::V(g)$name, as.character(1:3))
  expect_equal(sort(igraph::E(g)$weight), c(.4, .8))
})

test_that("B27 character-ID TOM edge matrices retain numeric weight values", {
  module <- data.frame(ID = c("A", "B", "C"), Module = "M1")
  edges <- data.frame(from = c("A", "B"), to = c("B", "C"), weight = c("0.8", "0.4"))
  factors <- edges
  factors$weight <- factor(factors$weight)
  for (input in list(edges, as.matrix(edges), factors)) {
    g <- NULL
    expect_no_error(g <- suppressMessages(build_graph_from_wgcna(input, module)))
    if (!is.null(g)) {
      nodes <- tidygraph::as_tibble(tidygraph::activate(g, nodes))
      expect_equal(unname(nodes$Strength[match(module$ID, nodes$name)]), c(.8, 1.2, .4))
      expect_equal(sort(as.numeric(as.character(igraph::E(g)$weight))), c(.4, .8))
      if (!is.factor(input[, "weight"])) expect_type(igraph::E(g)$weight, "character")
    }
  }
})

test_that("BF03 node edge builder preserves explicit global aggregation policies", {
  old <- igraph::igraph_opt("edge.attr.comb")
  on.exit(igraph::igraph_options(edge.attr.comb = old), add = TRUE)
  edge <- data.frame(from = c("A", "A", "B"), to = c("B", "B", "C"),
    weight = c(1, 3, 2), score = c(10, 20, 3), tag = c("first", "later", "bc"))
  node <- data.frame(name = LETTERS[1:3])
  igraph::igraph_options(edge.attr.comb = list(weight = "mean", score = "max", "ignore"))
  g <- suppressMessages(build_graph_from_node_edge(node, edge))
  expect_equal(deep_builder_pairs(g), c("A:B" = 2, "B:C" = 2))
  expect_equal(deep_builder_pairs(g, "score"), c("A:B" = 20, "B:C" = 3))
  expect_equal(deep_builder_pairs(g, "tag"), c("A:B" = "first", "B:C" = "bc"))
})

test_that("BF03 node edge weights retain the global unnamed combination policy", {
  old <- igraph::igraph_opt("edge.attr.comb")
  on.exit(igraph::igraph_options(edge.attr.comb = old), add = TRUE)
  edge <- data.frame(from = c("A", "A", "B"), to = c("B", "B", "C"),
    weight = c(1, 3, 2), score = c(10, 20, 3))
  for (policy in list(list("mean"), "mean")) {
    igraph::igraph_options(edge.attr.comb = policy)
    g <- suppressMessages(build_graph_from_node_edge(data.frame(name = LETTERS[1:3]), edge))
    expect_equal(deep_builder_pairs(g), c("A:B" = 2, "B:C" = 2))
    expect_equal(deep_builder_pairs(g, "score"), c("A:B" = 10, "B:C" = 3))
  }
})
