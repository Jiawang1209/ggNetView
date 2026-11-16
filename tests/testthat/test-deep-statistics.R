# Regression references for the confirmed November statistics audit.
.deep_stats_data <- function() {
  set.seed(516)
  spec <- as.data.frame(matrix(rpois(160, 10), 40, 4,
    dimnames = list(paste0('s', 1:40), paste0('S', 1:4))))
  env <- as.data.frame(matrix(rnorm(240), 40, 6,
    dimnames = list(rownames(spec), paste0('E', 1:6))))
  list(spec = spec, env = env)
}
.deep_segments <- function(plot) {
  dplyr::bind_rows(lapply(plot$layers, function(l) {
    if (inherits(l$geom, 'GeomSegment')) l$data else NULL
  }))
}
.deep_heatmap_args <- function() {
  d <- .deep_stats_data()
  c(d, list(env_select = list(A = 1:3, B = 4:6),
    spec_select = list(C = 1:2, D = 3:4),
    orientation = c('top_right', 'bottom_left'), spec_relation = FALSE))
}

test_that('S01 every heatmap orientation uses raw unique-pair p-values', {
  a <- .deep_heatmap_args()
  a$env_select <- list(A = 1:6)
  a$spec_select <- list(C = 1:2)
  for (fun in list(gglink_heatmaps, gglink_heatmaps_2)) {
    for (ori in c('top_right', 'bottom_right', 'top_left', 'bottom_left')) {
      a$orientation <- ori
      z <- suppressWarnings(suppressMessages(do.call(fun, a)))
      tiles <- z[[1]]$layers[[2]]$data
      for (i in seq_len(nrow(tiles))) {
        id <- as.character(tiles$ID[i]); ty <- as.character(tiles$Type[i])
        if (id != ty) expect_equal(tiles$Pvalue[i],
          cor.test(a$env[[id]], a$env[[ty]])$p.value, tolerance = 1e-12)
      }
    }
  }
})

test_that('S02 overlapping selectors keep exactly one link per block endpoint', {
  for (fun in list(gglink_heatmaps, gglink_heatmaps_2)) {
    for (overlap in c('env', 'spec', 'both')) {
      a <- .deep_heatmap_args()
      if (overlap %in% c('env', 'both')) a$env_select <- list(A = 1:3, B = 1:3)
      if (overlap %in% c('spec', 'both')) a$spec_select <- list(C = 1:2, D = 1:2)
      z <- suppressWarnings(suppressMessages(do.call(fun, a)))
      links <- .deep_segments(z[[1]])
      expect_equal(nrow(links), nrow(z[[3]]))
      for (key in c('spec_block', 'env_block')) expect_true(key %in% names(links))
      if (all(c('spec_block','env_block') %in% names(links))) {
        expect_false(anyDuplicated(links[c('ID','Type','spec_block','env_block')]) > 0L)
        # Each endpoint has one location within a block, including shared names.
        expect_equal(nrow(unique(links[c('ID','spec_block','x','y')])), 4L)
        expect_equal(nrow(unique(links[c('Type','env_block','x_to','y_to')])), 6L)
        expect_true(all(links$x_to[links$env_block == 'A'] > 0))
        expect_true(all(links$y_to[links$env_block == 'A'] > 0))
        expect_true(all(links$x_to[links$env_block == 'B'] < 0))
        expect_true(all(links$y_to[links$env_block == 'B'] < 0))
      }
    }
  }
})

test_that('S03 triple aligns explicitly named samples and rejects unequal sets', {
  en <- data.frame(Sample = paste0('s', 1:40), E1 = 1:40, E2 = sin(1:40), E3 = cos(1:40))
  ex <- data.frame(Sample = en$Sample, S1 = 1:40, S2 = sin(1:40))
  edge <- data.frame(from = c('S1','S2'), to = c('E1','E2'))
  node <- data.frame(node = c('E1','E2','E3','S1','S2'))
  plot <- function(x) suppressMessages(gglink_heatmap_triple(en,x,edge,node))
  a <- .deep_segments(plot(ex)); b <- .deep_segments(plot(ex[40:1,]))
  expect_equal(b$Value, a$Value, tolerance = 1e-12)
  expect_equal(b$Value[b$Sample == 'E1' & b$Experiment == 'S1'], 1)
  bad <- ex; bad$Sample[1] <- 'absent'
  expect_error(plot(bad), 'sample|Sample')
  bad <- ex; bad$Sample[1] <- bad$Sample[2]
  expect_error(plot(bad), 'duplicat|unique')
  bad <- ex; bad$Sample[1] <- NA
  expect_error(plot(bad), 'sample|Sample|missing')
})

test_that('S04 count wrappers reject nonfinite negatives and insufficient dimensions', {
  x <- as.matrix(.deep_stats_data()$spec)
  calls <- list(
    function(x) sparcc_matrix_rcpp(x, iter=1, inner_iter=1),
    function(x) sparcc_pvalue_rcpp(x, iter=1, inner_iter=1, R=1),
    function(x) spieceasi_matrix_rcpp(x, output='adjacency', pulsar.select=FALSE, verbose=FALSE, nlambda=5))
  for (fun in calls) {
    for (v in c(NA_real_, NaN, Inf, -Inf, -1)) {
      bad <- x; bad[1,1] <- v
      expect_error(fun(bad), 'finite|negative|nonnegative|missing')
    }
    expect_error(fun(x[1,,drop=FALSE]), 'samples|rows|dimensions')
    expect_error(fun(x[,FALSE,drop=FALSE]), 'taxa|columns|dimensions')
    # Fractional positive normalized abundances remain accepted.
    expect_true(is.matrix(fun(x / rowSums(x))))
  }
})

test_that('S05 materially asymmetric backend precision has an explicit diagnostic', {
  # Deliberately invalid estimates must be rejected even after a backend
  # upgrade stops producing the original asymmetric real-data fit.
  asymmetric <- Matrix::Matrix(matrix(c(2, .6, .3, 3), 2), sparse = TRUE)
  fit <- list(est = list(path = list(1L), icov = list(asymmetric), cov = list(asymmetric)))
  for (extract in list(ggNetView:::get_opt_icov_local, ggNetView:::get_opt_cov_local,
    function(fit) ggNetView:::precision_to_partial_corr(fit$est$icov[[1L]]))) {
    expect_error(extract(fit), 'asymmetr|converg')
  }
  theta <- matrix(c(2, .3, .3, 3), 2)
  expect_equal(ggNetView:::precision_to_partial_corr(theta),
    matrix(c(1, -.3/sqrt(6), -.3/sqrt(6), 1), 2))
  expect_error(ggNetView:::precision_to_partial_corr(diag(c(-1,2))), 'diagonal|positive')
})

test_that('S06 module exclusion is optional and NA has no named membership', {
  g <- tidygraph::as_tbl_graph(igraph::make_ring(4))
  g <- dplyr::mutate(g, name=c('a','b','c','d'), Modularity=c('M1','Others','M2',NA))
  expect_equal(ggNetView:::get_module_members(g, exclude_others=FALSE),
    list(M1='a',Others='b',M2='c'))
  expect_equal(ggNetView:::get_module_members(g), list(M1='a',M2='c'))
})

test_that('S07 unsupported B-StARS cannot silently execute StARS', {
  x <- as.matrix(.deep_stats_data()$spec)
  expect_error(ggNetView:::spieceasi_fit_rcpp(x, sel.criterion='bstars',
    stars.params=list(rep.num=2), verbose=FALSE, nlambda=3), 'bstars.*support|B-StARS.*support')
})

test_that('S08 invalid distance methods fail before Mantel data work', {
  d <- .deep_stats_data()
  expect_error(mantel_block_vs_col(d$spec,d$env,env_dist_method='not-a-distance',
    permutations=9), 'env_dist_method|distance|method')
  # A defined distance gives the same actual vegan statistic and permutations.
  p <- permute::shuffleSet(40, nset=9)
  z <- mantel_block_vs_col(d$spec,d$env[1], permutations=p)
  ref <- vegan::mantel(vegan::vegdist(d$spec,method='bray'),
    vegan::vegdist(d$env[1],method='euclidean'),permutations=p)
  expect_equal(z$Correlation, unname(ref$statistic))
  expect_equal(z$Pvalue, ref$signif)
})

test_that('S10 constant correlation variables get an actionable RMT diagnostic', {
  set.seed(14); x <- matrix(rnorm(60*80),60,80, dimnames=list(paste0('v',1:60),paste0('s',1:80)))
  rownames(x) <- paste0('v',1:60); x[1,] <- 1
  expect_error(suppressWarnings(ggNetView_RMT(x,method='cor',verbose=FALSE)),
    'constant|undefined|non-finite.*correlation')
})

test_that('S11 RMT tested thresholds contain only scored thresholds', {
  set.seed(14); x <- matrix(rnorm(60*80),60,80, dimnames=list(paste0('v',1:60),paste0('s',1:80)))
  z <- suppressWarnings(ggNetView_RMT(x,method='cor',nr_thresholds=6,min.mat.dim=40,verbose=FALSE))
  expect_equal(z$tested_thresholds, z$scores$threshold)
  expect_equal(length(z$tested_thresholds), nrow(z$scores))
})

test_that('S07 an explicit lambda path reaches huge without partial argument matching', {
  x <- as.matrix(.deep_stats_data()$spec)
  args <- list(data=x,pulsar.select=FALSE,verbose=FALSE,lambda=c(1,.5))
  got <- do.call(ggNetView:::spieceasi_fit_rcpp,args)
  exact <- do.call(ggNetView:::spieceasi_fit_rcpp,c(args,list(lambda.log=TRUE)))
  backend <- huge::huge(t(ggNetView:::spieceasi_norm_cpp(x)),method='glasso',
    lambda=c(1,.5),cov.output=TRUE,verbose=FALSE,lambda.min.ratio=1e-3)
  expect_equal(got$lambda, backend$lambda)
  expect_equal(got,exact)
  # Exercise the exported wrapper's ... forwarding as well as the direct fit.
  expect_equal(spieceasi_matrix_rcpp(x,output='precision',pulsar.select=FALSE,
    verbose=FALSE,lambda=c(1,.5)),
    spieceasi_matrix_rcpp(x,output='precision',pulsar.select=FALSE,
      verbose=FALSE,lambda.log=TRUE,lambda=c(1,.5)))
})

test_that('S08 per-column undefined distances retain the existing NA policy', {
  d <- .deep_stats_data()
  # CLR distance is undefined in a column containing zeros without a pseudocount.
  en <- data.frame(zero=rep(0,40))
  z <- suppressWarnings(mantel_block_vs_col(d$spec,en,
    env_dist_method='aitchison',permutations=9))
  expect_true(is.na(z$Correlation))
  expect_true(is.na(z$Pvalue))
})

test_that('S02 selected Mantel block links stay in their selected quadrant', {
  a <- .deep_heatmap_args()
  a$env_select <- list(A=1:3,B=1:3)
  a$spec_select <- list(C=1:2,D=1:2)
  for (collapse in c(FALSE,TRUE)) {
    z <- suppressWarnings(suppressMessages(do.call(gglink_heatmaps,c(a,list(
      relation_method='mantel',spec_collapse=collapse,permutations=9,
      mantel.seed=4,comparisons_groups=list(c('B','D')))))))
    links <- .deep_segments(z[[1]])
    expect_equal(nrow(links),3L)
    expect_true(all(links$env_block=='B'))
    expect_true(all(links$spec_block=='D'))
    expect_true(all(links$x_to < 0 & links$y_to < 0))
    expect_equal(nrow(unique(links[c('x','y')])),1L)
  }
})

test_that('S03 no-ID backend callers retain legacy positional correlation', {
  d <- .deep_stats_data()
  en <- unname(as.matrix(d$env[1:3])); colnames(en)<-paste0('E',1:3)
  ex <- unname(as.matrix(d$spec[1:2])); colnames(ex)<-paste0('S',1:2)
  ex <- ex[nrow(ex):1,,drop=FALSE]
  z <- ggNetView:::cor_test2(en,ex)[[3]]
  expect_equal(z$Value[z$Sample=='E1' & z$Experiment=='S1'],cor(en[,1],ex[,1]))
})

test_that('S07 named and factor StARS selectors preserve ordinary seeded fits', {
  x <- as.matrix(.deep_stats_data()$spec)
  fit <- function(criterion) {
    set.seed(87)
    ggNetView:::spieceasi_fit_rcpp(x,sel.criterion=criterion,
      verbose=FALSE,nlambda=3,stars.params=list(rep.num=2))
  }
  expected <- fit('stars')
  expect_identical(fit(c(kind='stars')),expected)
  expect_identical(fit(factor('stars')),expected)
  expect_error(fit(c('stars','bstars')), 'supported')
  expect_error(fit(c(kind='bstars')), 'bstars.*support|B-StARS.*support')
  expect_error(fit(factor('bstars')), 'bstars.*support|B-StARS.*support')
})
