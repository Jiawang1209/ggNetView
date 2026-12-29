#' Scan absolute correlation thresholds on a single network
#'
#' Fit all unordered feature pairs once and vary only the absolute correlation
#' cutoff. P-values are adjusted before filtering, as in [build_graph_from_mat()].
#' Each graph removes isolates and recomputes communities from absolute weights.
#' Raw membership labels are local to each fit. Equal labels in different fits
#' do not establish that the modules have the same members.
#'
#' @param mat Numeric matrix or data frame with features in rows and samples
#'   in columns. Both dimensions need unique, non-empty names. Values must be
#'   finite. Estimating correlations needs at least three samples (five for
#'   `Hmisc`).
#' @param r.threshold Distinct absolute correlation cutoffs in `[0, 1]`.
#'   The summary preserves the requested order.
#' @param method Correlation backend, one of `"WGCNA"`, `"cor"` or `"Hmisc"`.
#'   With `"Hmisc"`, use Pearson or Spearman correlation.
#' @inheritParams build_graph_from_mat
#' @returns A list with `summary` (one row per cutoff), `node_info` (one row
#'   per feature and cutoff), `edge_info` (one row per unordered input pair)
#'   and `settings`. The node table retains isolates with zero degree and
#'   missing rank and membership. Ties receive the smallest rank. The edge
#'   table records the full estimates and how many cutoffs select the pair.
#'   Constant features have undefined correlations. Zero correlations never
#'   form edges, even at a cutoff of zero.
#' @seealso [get_network_stability()], [ggnetview_stability()]
#' @md
#' @export
#' @examples
#' data(otu_rare_relative)
#' scan <- get_network_sensitivity(
#'   mat = otu_rare_relative[1:30, ], r.threshold = c(0.5, 0.6, 0.7),
#'   cor.method = "spearman", proc = "BH"
#' )
#' scan$summary
#' ggnetview_stability(scan)
get_network_sensitivity <- function(mat, transfrom.method = "none",
                                    r.threshold = seq(0.3, 0.8, by = 0.1),
                                    p.threshold = 0.05, method = "WGCNA",
                                    cor.method = "pearson", proc = "holm",
                                    module.method = "Fast_greedy", seed = 1115) {
  design <- .ggnv_stability_input(mat, transfrom.method, r.threshold, p.threshold,
                                  method, cor.method, proc, module.method, seed)
  .ggnv_local_seed(seed)
  pairs <- .ggnv_stability_pairs(design$mat, design)
  # Each cutoff should match a standalone fit, including the random
  # stream after any rarefaction and before spin-glass clustering.
  if (design$settings$module.method == "Spinglass") {
    cluster_state <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  edges <- .ggnv_stability_edges(design, pairs)
  edges$n_selected <- 0L
  summaries <- nodes <- vector("list", length(r.threshold))
  for (k in seq_along(r.threshold)) {
    if (k > 1L && design$settings$module.method == "Spinglass") {
      assign(".Random.seed", cluster_state, envir = globalenv())
    }
    cutoff <- unname(r.threshold[k])
    fit <- .ggnv_stability_fit(design, pairs, cutoff)
    summaries[[k]] <- fit$summary
    nodes[[k]] <- data.frame(r.threshold = cutoff, fit$nodes)
    edges$n_selected <- edges$n_selected + fit$selected
  }
  structure(list(summary = do.call(rbind, summaries), node_info = do.call(rbind, nodes),
                 edge_info = edges, settings = design$settings),
            class = c("ggnetview_sensitivity", "list"))
}

#' Estimate network stability by resampling independent samples
#'
#' Rebuild a correlation network on each draw of sample columns. Use the
#' same input and filters as for [build_graph_from_mat()]. The full graph
#' supplies reference degrees, ranks, modules and correlations. Every draw
#' repeats the transformation, estimation, P-value adjustment, filtering
#' and community detection. For a scan on fixed samples, see
#' [get_network_sensitivity()]. For node removal, see [get_network_perturbation()].
#'
#' @inheritParams get_network_sensitivity
#' @param r.threshold One absolute correlation cutoff in `[0, 1]`.
#' @param bootstrap Positive integer giving the number of draws.
#' @param replace If `FALSE` (default), subsample without replacement.
#'   Use `TRUE` for an ordinary sample bootstrap.
#' @param fraction Proportion of columns to draw, rounded down. Defaults to
#'   0.8 for subsampling and 1 with replacement.
#' @param topology Compute the [get_network_topology()] target statistics on
#'   the full network and every draw. Off by default to preserve cost and
#'   the original result structure.
#' @param topology.bootstrap Nonnegative integer. Inner node-removal simulations
#'   per removal fraction and weighting, as in the `bootstrap` argument of
#'   [get_network_topology()]. Zero skips these simulations and returns missing
#'   robustness and `Stability` values. Independent of the outer draw count.
#' @param conf.level Central fraction of finite topology values to report.
#'   These are empirical resampling ranges, not confidence intervals for
#'   population parameters.
#' @details
#' The graph and transformed abundances from each fit supply its topology.
#' Computation follows [get_network_topology()], including Fast-greedy
#' modularity and the original `Stability` indicator (mean of both robustness
#' scores). The inner simulations start from the specified seed, or from
#' the state immediately after rarefaction when used.
#' Random graph comparisons are omitted. Computing all metrics, especially
#' repeated node deletion, can be expensive for large networks.
#'
#' This procedure assumes independent columns. Repeated measurements or
#' blocked designs require resampling at the independent experimental unit.
#' Selection frequencies describe this analysis pipeline and do not test
#' an association. In particular, the filter on bootstrap draws treats
#' repeated columns as draws of the same observation.
#'
#' The pair tables require storage quadratic in the number of features.
#' No per-draw pair tables are retained. Select the features of interest
#' before fitting large networks.
#'
#' @returns A list with the following elements.
#' * `summary`: size, connectivity, module and hub statistics per draw.
#'   Empty graphs have zero nodes, edges, components and modules.
#' * `reference`: the same summary on all samples.
#' * `edge_info`: full-sample statistics for all input pairs. The fraction
#'   `selection_frequency = n_selected / n_valid` uses draws with a finite
#'   correlation and adjusted P-value. A constant feature or fewer than
#'   three distinct sample IDs gives no valid estimate. `sign_consistency`
#'   is the proportion of selected draws with the more frequent sign.
#'   `module_frequency = n_same_module / n_comparable` uses draws where
#'   both endpoints remain in the network. Membership is compared within
#'   each draw, independently of module numbering. A zero denominator gives
#'   `NA` for each of these fractions.
#' * `node_info`: reference degree, rank and module, presence frequency over
#'   all draws and median degree (absent nodes contribute zero). Degree
#'   ranks are conditional on presence. `rank_lower`, `rank_median` and
#'   `rank_upper` are the empirical 2.5th, 50th and 97.5th percentiles.
#'   Ties receive the smallest rank.
#' * `sample_index`: original column indices, one column per draw.
#' * `settings`: correlation, filtering and sampling arguments.
#' * With `topology = TRUE`, `topology` reports `Topology`, `Target_network`,
#'   `mean`, `sd`, `lower`, `upper` and `n_valid`. Summaries use only finite
#'   draws per metric. With fewer than two valid draws the spread and
#'   interval are missing. `topology_draws` has one row per replicate,
#'   aligned with `sample_index` and `summary`.
#' @seealso [get_differential_topology()], [ggnetview_stability()]
#' @md
#' @export
#' @examples
#' data(otu_rare_relative)
#' stable <- get_network_stability(
#'   mat = otu_rare_relative[1:30, ], r.threshold = 0.6,
#'   cor.method = "spearman", proc = "BH", bootstrap = 5, seed = 1115
#' )
#' head(stable$edge_info)
#' ggnetview_stability(stable)
get_network_stability <- function(mat, transfrom.method = "none",
                                  r.threshold = 0.7, p.threshold = 0.05,
                                  method = "WGCNA", cor.method = "pearson",
                                  proc = "holm", module.method = "Fast_greedy",
                                  bootstrap = 100, replace = FALSE,
                                  fraction = if (replace) 1 else 0.8,
                                  seed = 1115, topology = FALSE,
                                  topology.bootstrap = 100, conf.level = 0.95) {
  design <- .ggnv_stability_input(mat, transfrom.method, r.threshold, p.threshold,
                                  method, cor.method, proc, module.method, seed)
  if (!is.logical(topology) || length(topology) != 1L || is.na(topology)) {
    stop("`topology` must be TRUE or FALSE.", call. = FALSE)
  }
  .ggnv_check_topology_bootstrap(topology.bootstrap)
  if (!is.numeric(conf.level) || length(conf.level) != 1L || !is.finite(conf.level) ||
      conf.level <= 0 || conf.level >= 1) {
    stop("`conf.level` must be a number between zero and one.", call. = FALSE)
  }
  if (length(r.threshold) != 1L) {
    stop("Use one `r.threshold`, or get_network_sensitivity() for a scan.", call. = FALSE)
  }
  if (!is.numeric(bootstrap) || length(bootstrap) != 1L || !is.finite(bootstrap) ||
      bootstrap < 1 || bootstrap != floor(bootstrap) || bootstrap > .Machine$integer.max) {
    stop("`bootstrap` must be a positive integer.", call. = FALSE)
  }
  if (!is.logical(replace) || length(replace) != 1L || is.na(replace)) {
    stop("`replace` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(fraction) || length(fraction) != 1L || !is.finite(fraction) ||
      fraction <= 0 || fraction > 1) {
    stop("`fraction` must lie in (0, 1].", call. = FALSE)
  }
  n <- ncol(design$mat)
  size <- floor(n * fraction)
  if (size < design$min_samples) {
    stop("`fraction` must draw at least ", design$min_samples, " samples.", call. = FALSE)
  }

  .ggnv_local_seed(seed)
  reference <- .ggnv_stability_pairs(design$mat, design, keep_data = topology)
  full <- .ggnv_stability_fit(design, reference, r.threshold)
  if (topology) {
    target <- .ggnv_fit_topology(design, reference, full, topology.bootstrap)
    draws <- matrix(NA_real_, bootstrap, length(target), dimnames = list(NULL, names(target)))
  }
  edges <- .ggnv_stability_edges(design, reference)
  edges$selected <- full$selected
  # Draw all indices before fitting, so random transformations or clustering
  # in one replicate cannot change the columns selected for the next.
  indices <- vapply(seq_len(bootstrap), function(b) sample.int(n, size, replace),
                    integer(size))
  valid <- selected <- positive <- comparable <- together <- integer(nrow(edges))
  degree <- matrix(0L, nrow(design$mat), bootstrap)
  ranks <- matrix(NA_real_, nrow(design$mat), bootstrap)
  summaries <- vector("list", bootstrap)
  for (b in seq_len(bootstrap)) {
    draw <- design$mat[, indices[, b], drop = FALSE]
    pairs <- .ggnv_stability_pairs(draw, design, keep_data = topology)
    fit <- .ggnv_stability_fit(design, pairs, r.threshold)
    if (topology) draws[b, ] <- .ggnv_fit_topology(design, pairs, fit, topology.bootstrap)
    summaries[[b]] <- data.frame(replicate = b, fit$summary)
    valid <- valid + pairs$valid
    selected <- selected + fit$selected
    positive <- positive + (fit$selected & pairs$r > 0)
    degree[, b] <- fit$nodes$Degree
    ranks[, b] <- fit$nodes$rank
    a <- fit$nodes$Modularity[design$i]
    z <- fit$nodes$Modularity[design$j]
    both <- !is.na(a) & !is.na(z)
    comparable <- comparable + both
    together <- together + (both & a == z)
  }

  ratio <- function(num, den) num / base::replace(den, den == 0L, NA_integer_)
  edges$n_valid <- valid
  edges$n_selected <- selected
  edges$selection_frequency <- ratio(selected, valid)
  edges$n_positive <- positive
  edges$sign_consistency <- ratio(pmax(positive, selected - positive), selected)
  edges$n_comparable <- comparable
  edges$n_same_module <- together
  edges$module_frequency <- ratio(together, comparable)
  nodes <- full$nodes
  nodes$n_present <- rowSums(degree > 0)
  nodes$presence_frequency <- nodes$n_present / bootstrap
  nodes$degree_median <- apply(degree, 1L, stats::median)
  q <- apply(ranks, 1L, stats::quantile, probs = c(0.025, 0.5, 0.975),
             na.rm = TRUE, names = FALSE)
  nodes$rank_lower <- q[1L, ]
  nodes$rank_median <- q[2L, ]
  nodes$rank_upper <- q[3L, ]
  settings <- c(design$settings, list(bootstrap = bootstrap, fraction = fraction,
                                      replace = replace, sample_size = size))
  out <- list(summary = do.call(rbind, summaries), reference = full$summary,
              node_info = nodes, edge_info = edges, sample_index = indices,
              settings = settings)
  if (topology) {
    out$topology <- .ggnv_topology_summary(target, draws, conf.level)
    out$topology_draws <- data.frame(replicate = seq_len(bootstrap), draws)
    out$settings$topology <- TRUE
    out$settings$topology.bootstrap <- topology.bootstrap
    out$settings$conf.level <- conf.level
  }
  structure(out, class = c("ggnetview_stability", "list"))
}

.ggnv_stability_input <- function(mat, transfrom.method, r.threshold, p.threshold,
                                  method, cor.method, proc, module.method, seed) {
  method <- match.arg(method, c("WGCNA", "cor", "Hmisc"))
  cor.method <- match.arg(cor.method, c("pearson", "kendall", "spearman"))
  proc <- match.arg(proc, stats::p.adjust.methods)
  module.method <- match.arg(module.method, c("Fast_greedy", "Walktrap",
                                              "Edge_betweenness", "Spinglass"))
  transfrom.method <- match.arg(transfrom.method, c("none", "scale", "center", "log2",
                                                    "log10", "ln", "rrarefy", "rrarefy_relative"))
  if (method == "Hmisc" && !requireNamespace("Hmisc", quietly = TRUE)) {
    stop("The Hmisc backend requires the Hmisc package.", call. = FALSE)
  }
  if (method == "Hmisc" && cor.method == "kendall") {
    stop("`Hmisc` supports Pearson and Spearman correlations only.", call. = FALSE)
  }
  if (is.data.frame(mat)) mat <- as.matrix(mat)
  if (!is.matrix(mat) || !is.numeric(mat) || any(!is.finite(mat))) {
    stop("`mat` must be a finite numeric matrix or data frame.", call. = FALSE)
  }
  min_samples <- if (method == "Hmisc") 5L else 3L
  if (nrow(mat) < 2L || ncol(mat) < min_samples) {
    stop("`mat` needs at least two features and ", min_samples, " samples.", call. = FALSE)
  }
  for (ids in list(rownames(mat), colnames(mat))) {
    if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
      stop("`mat` needs unique, non-empty feature and sample names.", call. = FALSE)
    }
  }
  if (transfrom.method %in% c("rrarefy", "rrarefy_relative") &&
      (any(mat < 0) || any(mat != floor(mat)) || any(colSums(mat) == 0))) {
    stop("Rarefaction requires nonnegative integer counts and positive sample totals.", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      abs(seed) > .Machine$integer.max || seed != floor(seed)) {
    stop("`seed` must be a single integer.", call. = FALSE)
  }
  in_range <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) > 0L &&
    all(is.finite(x) & x >= 0 & x <= 1)
  if (!in_range(r.threshold) || anyDuplicated(r.threshold)) {
    stop("`r.threshold` must contain distinct cutoffs in [0, 1].", call. = FALSE)
  }
  if (!in_range(p.threshold) || length(p.threshold) != 1L) {
    stop("`p.threshold` must be one value in [0, 1].", call. = FALSE)
  }
  settings <- list(transfrom.method = transfrom.method, r.threshold = r.threshold,
                   p.threshold = p.threshold, method = method, cor.method = cor.method,
                   proc = proc, module.method = module.method, seed = seed)
  # Row-major upper triangle, the same pair order as .ggnv_matrix_pairs().
  counts <- rev(seq_len(nrow(mat) - 1L))
  i <- rep.int(seq_along(counts), counts)
  list(mat = mat, min_samples = min_samples, settings = settings,
       i = i, j = i + sequence(counts))
}

.ggnv_stability_pairs <- function(mat, design, keep_data = FALSE) {
  x <- removal_state <- NULL
  s <- design$settings
  r <- p <- rep(NA_real_, length(design$i))
  if (length(unique(colnames(mat))) >= 3L) {
    # A bootstrap can repeat a column. Give each copy a distinct technical
    # name while retaining the original column indices in the result.
    colnames(mat) <- make.unique(colnames(mat))
    active <- rowSums(mat != 0) > 0L
    if (sum(active) >= 2L) {
      x <- apply_transform_method(mat[active, , drop = FALSE], s$transfrom.method)
      if (keep_data && s$transfrom.method %in% c("rrarefy", "rrarefy_relative")) {
        removal_state <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
      }
      variable <- apply(x, 1L, function(row) all(is.finite(row)) && diff(range(row)) > 0)
      if (sum(variable) >= 2L) {
        active[active] <- variable
        take <- active[design$i] & active[design$j]
        x <- x[variable, , drop = FALSE]
        if (s$method == "WGCNA" && s$cor.method == "spearman") {
          # All rows here are complete. Ranking each feature once per draw
          # avoids ranking both endpoints again for every pair. Preserve the
          # pairwise Pearson calculation on ranks and WGCNA's two-sided test.
          rho <- stats::cor(apply(x, 1L, rank), use = "pairwise.complete.obs")
          r[take] <- rho[lower.tri(rho)]
          p[take] <- WGCNA::corPvalueStudent(r[take], ncol(x))
        } else {
          estimates <- .ggnv_matrix_pairs(list(x), source_id = NULL, scope = "all",
                                           method = s$method, cor.method = s$cor.method,
                                           seed = s$seed)
          r[take] <- estimates$r
          p[take] <- estimates$p
        }
      }
    }
  }
  adjusted <- stats::p.adjust(p, method = s$proc)
  pairs <- list(r = r, p = p, adjusted = adjusted, valid = is.finite(r) & is.finite(adjusted))
  if (keep_data) {
    pairs$data <- x
    pairs$removal_state <- removal_state
  }
  pairs
}

.ggnv_stability_edges <- function(design, pairs) {
  ids <- rownames(design$mat)
  data.frame(from = ids[design$i], to = ids[design$j], correlation = pairs$r,
             p_value = pairs$p, p_adjusted = pairs$adjusted)
}

.ggnv_stability_fit <- function(design, pairs, threshold) {
  keep <- pairs$valid & pairs$r != 0 & abs(pairs$r) >= threshold &
    pairs$adjusted < design$settings$p.threshold
  ids <- rownames(design$mat)
  i <- design$i[keep]
  j <- design$j[keep]
  degree <- tabulate(c(i, j), nbins = length(ids))
  present <- which(degree > 0L)
  module <- ranks <- rep(NA_integer_, length(ids))
  components <- 0L
  if (length(present)) {
    # Preserve the input vertex order, including when isolates disappear.
    ends <- rbind(match(i, present), match(j, present))
    graph <- igraph::make_empty_graph(length(present), directed = FALSE)
    graph <- igraph::add_edges(graph, as.vector(ends), attr = list(weight = abs(pairs$r[keep])))
    module[present] <- as.integer(.ggnv_matrix_membership(graph, design$settings$module.method))
    components <- igraph::components(graph)$no
    ranks[present] <- rank(-degree[present], ties.method = "min")
  }
  hubs <- ids[which(ranks == 1L)]
  summary <- data.frame(r.threshold = threshold, nodes = length(present), edges = length(i),
                        modules = length(unique(module[present])), components = components,
                        highest_degree = max(degree),
                        highest_nodes = if (length(hubs)) paste(sort(hubs), collapse = ", ") else NA_character_,
                        n_valid = sum(pairs$valid))
  list(summary = summary, selected = keep,
       nodes = data.frame(name = ids, Degree = degree, rank = ranks, Modularity = module))
}
