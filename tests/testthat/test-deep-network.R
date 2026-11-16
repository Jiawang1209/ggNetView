# Regression cases for the confirmed N01--N09 network audit findings.
deep_network_graph <- function(directed = FALSE) {
  if (directed) return(suppressMessages(build_graph_from_df(
    data.frame(from = c('A', 'B'), to = c('B', 'C'), weight = 1),
    directed = TRUE, module.method = 'Walktrap')))
  suppressMessages(build_graph_from_df(data.frame(
    from = c('A', 'B', 'A', 'C', 'D', 'B'),
    to = c('B', 'C', 'C', 'D', 'E', 'D'),
    weight = c(.01, .01, 1, .01, .01, 1))))
}
deep_network_mat <- function() {
  .ggnv_local_seed(51)
  matrix(rexp(5 * 12), 5, 12,
         dimnames = list(LETTERS[1:5], paste0('s', 1:12)))
}
deep_network_nodes <- function(g) tidygraph::as_tibble(tidygraph::activate(g, 'nodes'))

test_that('N01 IVI NULL explicitly means unweighted on weighted graphs', {
  skip_if_not_installed('influential')
  g <- deep_network_graph()
  unweighted <- influential::ivi(tidygraph::as.igraph(g), weights = NA,
                                  scale = 'none', ncores = 1)
  expect_equal(deep_network_nodes(get_node_ivi(g, scale = 'none'))$IVI,
               as.numeric(unweighted))
  weighted <- influential::ivi(tidygraph::as.igraph(g), weights = igraph::E(g)$weight,
                                scale = 'none', ncores = 1)
  expect_equal(deep_network_nodes(get_node_ivi(g, weights = 'weight', scale = 'none'))$IVI,
               as.numeric(weighted))
})

test_that('N02 sample parallelism preserves seeded serial estimates and RNG state', {
  # Multisession must see the current source package, never a user installation.
  # The isolated validation script installs it and enables this integration case.
  skip_if(Sys.getenv('GGNV_NETWORK_WORKER_TEST') != 'true',
          'run network-worker-integration.R for current-source multisession validation')
  g <- deep_network_graph(); m <- deep_network_mat()
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = 2)
  worker <- future::value(future::future(list(
    path = find.package('ggNetView'), body = deparse(body(ggNetView::get_network_topology)),
    sample_body = deparse(body(ggNetView::get_sample_subgraph_topology_parallel)))))
  expect_equal(worker$body, deparse(body(get_network_topology)))
  expect_equal(worker$sample_body, deparse(body(get_sample_subgraph_topology_parallel)))
  cat('\nVerified current-source worker package:', worker$path, '\n')
  future::plan(future::sequential)
  args <- list(graph_obj = g, mat = m, method = 'cor', r.threshold = 0,
               p.threshold = 1, bootstrap = 2, seed = 11)
  set.seed(42)
  kind <- RNGkind(); rng <- .Random.seed
  a <- do.call(get_sample_subgraph_topology, args)
  b <- do.call(get_sample_subgraph_topology_parallel,
               c(args, list(parallel = TRUE, n_workers = 2)))
  expect_true(all(a$sample_stat$Status == 'OK'))
  expect_true(all(b$sample_stat$Status == 'OK'))
  rownames(a$topology) <- rownames(b$topology) <- NULL
  rownames(a$Robustness) <- rownames(b$Robustness) <- NULL
  expect_equal(b$topology, a$topology)
  expect_equal(b$Robustness, a$Robustness)
  expect_identical(RNGkind(), kind)
  expect_identical(.Random.seed, rng)
})

test_that('N03 directed influence and press propagate downstream from sources', {
  g <- deep_network_graph(TRUE)
  a <- deep_network_nodes(get_node_influence(g, 'A', drop_source = FALSE))
  expect_equal(a$Influence[match(c('A', 'B', 'C'), a$name)], c(1, .5, .25))
  b <- press_perturbation(g, source = 'A')
  expect_equal(b$response$net_response[match(c('A', 'B', 'C'), b$response$name)], rep(1, 3))
  expect_equal(b$self_regulation, -1)
  # Explicit matrices already use responding rows / pressed columns.
  C <- matrix(c(0, 1, 0, 0, 0, 1, 0, 0, 0), 3,
              dimnames = list(c('A', 'B', 'C'), c('A', 'B', 'C')))
  expect_equal(press_perturbation(cor_mat = C)$net_effect, b$net_effect)
  u <- deep_network_graph()
  W <- as.matrix(igraph::as_adjacency_matrix(u, attr = 'weight', sparse = FALSE))
  Wn <- sweep(W, 2, colSums(W), '/')
  source_vector <- as.numeric(colnames(W) == 'A')
  expect_equal(deep_network_nodes(get_node_influence(u, 'A', drop_source = FALSE))$Influence,
               as.numeric(solve(diag(5) - .5 * Wn, source_vector)))
  expect_equal(press_perturbation(u)$net_effect,
               press_perturbation(cor_mat = W)$net_effect)
})

test_that('N04 directed natural connectivity uses an explicit order invariant projection', {
  g <- deep_network_graph(TRUE)
  h <- tidygraph::as_tbl_graph(igraph::permute(tidygraph::as.igraph(g), c(3, 2, 1)))
  value <- function(x) {
    z <- get_network_perturbation(x, strategy = 'manual', target = 'B', plot = FALSE)$curve
    z$value[z$metric == 'Natural_connectivity' & z$fraction == 0]
  }
  projection <- tidygraph::as_tbl_graph(igraph::as_undirected(tidygraph::as.igraph(g), mode = 'collapse'))
  expect_equal(value(g), value(h))
  expect_equal(value(g), value(projection))
  expect_equal(value(g), log(mean(exp(c(-sqrt(2), 0, sqrt(2))))))
})

test_that('N05 directed topology projects only undirected community metrics', {
  g <- deep_network_graph(TRUE)
  projection <- igraph::as_undirected(tidygraph::as.igraph(g), mode = 'collapse')
  expected_modularity <- igraph::modularity(projection,
    igraph::membership(igraph::cluster_fast_greedy(projection)))
  for (f in list(get_network_topology, get_network_topology_parallel)) {
    z <- suppressWarnings(f(g, bootstrap = 0)$topology)
    expect_equal(z$Target_network[z$Topology == 'Modularity'], expected_modularity)
    expect_equal(z$Target_network[z$Topology == 'Density'], igraph::edge_density(g))
    expect_equal(z$Target_network[z$Topology == 'Betweenness'],
                 mean(igraph::betweenness(g, weights = NA)))
  }
})

test_that('N06 zero bootstrap performs no random draws in either parallel mode', {
  g <- deep_network_graph(); m <- deep_network_mat()
  for (f in list(get_network_topology, get_network_topology_parallel)) {
    args <- list(graph_obj = g, mat = m, method = 'cor', r.threshold = 0,
                 p.threshold = 1, bootstrap = 0)
    if (identical(f, get_network_topology_parallel)) args <- c(args, list(parallel = TRUE, n_workers = 1))
    # Trace sample_gnm to prove zero draws, including a hidden 1:0 loop.
    calls <- 0L
    trace('sample_gnm', tracer = function() calls <<- calls + 1L,
          where = asNamespace('igraph'), print = FALSE)
    z <- tryCatch(do.call(f, args), finally = untrace('sample_gnm', where = asNamespace('igraph')))
    expect_equal(calls, 0L)
    expect_true(all(is.na(z$topology$Random_nerwork)))
    expect_true(all(is.na(z$Robustness$remain.mean)))
  }
})

test_that('N07 no retained correlations preserves static topology with undefined metrics NA', {
  g <- deep_network_graph(); m <- deep_network_mat()
  for (f in list(get_network_topology, get_network_topology_parallel)) {
    z <- f(g, mat = m, method = 'cor', r.threshold = 1, p.threshold = .05, bootstrap = 1)
    expect_equal(z$topology$Target_network[z$topology$Topology == 'Node'], 5)
    expect_equal(z$topology$Target_network[z$topology$Topology == 'Edge'], 6)
    undefined <- c('Cohension_Positive', 'Cohension_Negative',
                   'Robustness_weight', 'Robustness_unweight', 'Stability')
    expect_true(all(is.na(z$topology$Target_network[z$topology$Topology %in% undefined])))
    expect_true(all(is.na(z$Robustness$remain.mean)))
  }
})

test_that('N08 ZiPi attaches scores by authoritative IDs and preserves display names', {
  A <- matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), 3, 3,
              dimnames = list(c('A', 'B', 'C'), c('A', 'B', 'C')))
  x <- data.frame(name = c('displayA', 'displayB', 'displayC'), module = c(1, 1, 2),
                  degree = c(1, 2, 1), row.names = c('A', 'B', 'C'))
  z <- ggnetview_zipi(x, A, 'module', 'degree', na.rm = TRUE)$data
  expect_equal(nrow(z), 3L)
  expect_equal(z$name, x$name)
  expect_equal(z$within_module_connectivities, c(0, 0, 0))
  expect_equal(z$among_module_connectivities, c(0, .5, 0))
  reordered <- x[c(3, 1, 2), ]
  y <- ggnetview_zipi(reordered, A, 'module', 'degree')$data
  expect_equal(y$among_module_connectivities, c(0, 0, .5))
})

test_that('N09 sequential parallel wrapper protects and restores globals size', {
  g <- deep_network_graph()
  old_plan <- future::plan(); on.exit(future::plan(old_plan), add = TRUE)
  for (size in list(1024, NULL)) {
    rlang::local_options(future.globals.maxSize = size)
    plan_before <- class(future::plan())
    z <- get_network_topology_parallel(g, bootstrap = 1, parallel = FALSE)
    expect_true(is.list(z$topology) || is.data.frame(z$topology))
    expect_identical(getOption('future.globals.maxSize'), size)
    expect_equal(class(future::plan()), plan_before)
    expect_error(get_network_topology_parallel(g, bootstrap = -1, parallel = FALSE))
    expect_identical(getOption('future.globals.maxSize'), size)
    expect_equal(class(future::plan()), plan_before)
  }
})
