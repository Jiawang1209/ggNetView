.ggnv_attack_groups <- function(graphs, column, target, exclude, expand) {
  labels <- lapply(graphs, function(g) {
    if (!column %in% igraph::vertex_attr_names(g)) {
      stop(sprintf("Column `%s` not found on the node table.", column), call. = FALSE)
    }
    as.character(igraph::vertex_attr(g, column))
  })
  if (expand && (is.null(target) || identical(target, "all"))) {
    values <- unique(unlist(labels, use.names = FALSE))
    target <- values[!is.na(values) & nzchar(trimws(values)) &
                       !tolower(trimws(values)) %in% tolower(exclude)]
  }
  if (!length(target) || !any(target %in% unlist(labels, use.names = FALSE))) {
    stop("No nodes matched `target`; nothing to remove.", call. = FALSE)
  }
  list(labels = labels, targets = target)
}

.ggnv_attack_curve <- function(strategy, fraction, values, sd = NA_real_, se = NA_real_) {
  data.frame(strategy = strategy, fraction = fraction, metric = names(values),
             value = values, value_sd = sd, value_se = se,
             row.names = NULL, stringsAsFactors = FALSE)
}

.ggnv_attack_index <- function(curve) {
  d <- curve[curve$metric == "LCC_fraction", ]
  d <- d[order(d$fraction), ]
  sum(diff(d$fraction) * (utils::head(d$value, -1L) + utils::tail(d$value, -1L)) / 2)
}

# IDs and original edge annotations are retained. The graph reflects the
# first draw for random attacks, never an artificial average of graphs.
.ggnv_attack_snapshot <- function(ig, sub, removed, key, opts) {
  ids <- igraph::V(ig)$name
  lost <- which(!ids %in% igraph::V(sub)$name)
  idx <- c(removed, setdiff(lost, removed))
  nodes <- igraph::as_data_frame(ig, what = "vertices")[idx, , drop = FALSE]
  edges <- igraph::as_data_frame(ig, what = "edges")
  edges <- edges[edges$from %in% ids[lost] | edges$to %in% ids[lost], , drop = FALSE]
  bind <- function(tab, reason = NULL) {
    # Preserve user columns even when called "network", "target", etc.
    meta <- key[rep.int(1L, nrow(tab)), , drop = FALSE]
    if (!is.null(reason)) meta$reason <- reason
    conflicts <- names(tab) %in% names(meta)
    names(tab)[conflicts] <- paste0("original_", names(tab)[conflicts])
    names(tab) <- make.unique(names(tab))
    # Module levels and their order can differ between the input graphs.
    if (opts$multiple) {
      factors <- vapply(tab, is.factor, logical(1))
      tab[factors] <- lapply(tab[factors], as.character)
    }
    data.frame(meta, tab, check.names = FALSE, row.names = NULL)
  }
  list(graph = .ggnv_survivor_graph(sub, opts$update_centrality, opts$recompute_modules),
       nodes = bind(nodes, as.character(ifelse(idx %in% removed, "selected", "isolated"))),
       edges = bind(edges))
}

.ggnv_attack_series <- function(ig, network, label, selected, before, simulate_null, opts) {
  n <- igraph::vcount(ig)
  strategy <- opts$strategy
  random <- strategy == "random"
  fixed <- strategy %in% c("manual", "module", "group")
  absent <- fixed && !length(selected)
  if (absent && !opts$multiple && strategy != "group") {
    stop("No nodes matched `target`; nothing to remove.", call. = FALSE)
  }
  fractions <- if (fixed) {
    if (absent) NA_real_ else length(selected) / n
  } else opts$fractions
  if (strategy == "targeted") {
    ord <- .ggnv_attack_order(ig, opts$centrality, opts$decreasing, opts$adaptive,
                              max(round(n * fractions)), opts$extended)
  }
  steps <- lapply(fractions, function(fr) {
    k <- if (absent) 0L else as.integer(round(n * fr))
    removed <- if (fixed) selected else if (random) {
      if (k) sample.int(n, k) else integer()
    } else ord[seq_len(k)]
    sub <- .ggnv_survivors(ig, removed, opts$keep_isolates)
    after <- if (absent) before * NA_real_ else .ggnv_attack_metrics(sub, n)
    sd <- se <- NA_real_
    if (random) {
      sd <- se <- rep(0, length(before))
      if (k) {
        draws <- vapply(seq_len(opts$bootstrap), function(b) {
          if (b == 1L) return(after)
          g <- .ggnv_survivors(ig, sample.int(n, k), opts$keep_isolates)
          .ggnv_attack_metrics(g, n)
        }, numeric(length(before)))
        after <- rowMeans(draws)
        names(after) <- names(before)
        sd <- apply(draws, 1L, stats::sd)
        se <- sd / sqrt(opts$bootstrap)
      }
    }
    curve <- .ggnv_attack_curve(strategy, fr, after, sd, se)
    if (!opts$extended) return(list(curve = curve))
    key <- data.frame(network = network, target = label, strategy = strategy,
                      fraction = fr, n_removed = k)
    loss <- before - after
    detail <- data.frame(key, status = if (absent) "absent" else "ok", n_original = n,
                         metric = names(before), before = before, after = after,
                         loss = loss, relative_loss = loss / ifelse(before == 0, NA_real_, abs(before)),
                         row.names = NULL)
    if (!is.null(simulate_null)) {
      draws <- if (absent) matrix(NA_real_, length(before), 0L) else simulate_null(removed)
      detail <- cbind(detail, .ggnv_attack_effect(loss, draws))
    }
    snap <- if (opts$return_graph && !absent) .ggnv_attack_snapshot(ig, sub, removed, key, opts)
    list(curve = curve, topology = detail, snapshot = snap)
  })
  names(steps) <- as.character(fractions)
  initial <- if (random) .ggnv_attack_curve(strategy, 0, before, 0, 0) else
    .ggnv_attack_curve(strategy, 0, before)
  curve <- do.call(rbind, c(list(initial), unname(lapply(steps, "[[", "curve"))))
  area <- data.frame(strategy = strategy, R_index = .ggnv_attack_index(curve))
  if (opts$extended) {
    curve$network <- area$network <- network
    curve$target <- area$target <- label
    curve$n_removed <- round(n * curve$fraction)
  }
  list(curve = curve, index = area, steps = steps)
}

.ggnv_attack_network <- function(ig, network, targets, group_labels, opts) {
  before <- .ggnv_attack_metrics(ig, igraph::vcount(ig))
  simulate_null <- if (opts$null_model != "none") {
    .ggnv_attack_null(ig, opts$null_model, opts$abundance_col, opts$match_bins,
                      opts$bootstrap, opts$keep_isolates, before)
  }
  series <- lapply(targets, function(label) {
    selected <- switch(opts$strategy,
      group = which(group_labels %in% label),
      module = which(group_labels %in% opts$target),
      manual = which(igraph::V(ig)$name %in% opts$target),
      integer())
    .ggnv_attack_series(ig, network, label, selected, before, simulate_null, opts)
  })
  names(series) <- targets
  series
}

# Snapshot records retain all metadata. A categorical annotation may be
# coded as an integer in one network and as a label in another.
.ggnv_stack_records <- function(snapshots, field) {
  tabs <- unname(Filter(Negate(is.null), lapply(snapshots, "[[", field)))
  for (nm in unique(unlist(lapply(tabs, names), use.names = FALSE))) {
    types <- unique(vapply(tabs, function(d) typeof(d[[nm]]), character(1)))
    if ("character" %in% types && any(types %in% c("double", "integer", "logical"))) {
      tabs <- lapply(tabs, function(d) {
        if (nm %in% names(d)) d[[nm]] <- as.character(d[[nm]])
        d
      })
    }
  }
  dplyr::bind_rows(tabs)
}

.ggnv_attack_result <- function(results, opts) {
  series <- do.call(c, unname(results))
  stack <- function(x, field) dplyr::bind_rows(unname(lapply(x, "[[", field)))
  curve <- stack(series, "curve")
  index <- stack(series, "index")
  p <- if (isTRUE(opts$plot) && opts$strategy %in% c("random","targeted")) {
    ggnetview_perturbation_curve(curve)
  }
  out <- list(curve = curve, robustness_index = index, plot = p)
  if (!opts$extended) return(out)
  steps <- do.call(c, unname(lapply(series, "[[", "steps")))
  out$topology <- stack(steps, "topology")
  if (!any(out$topology$status == "ok")) {
    stop("No nodes matched `target`; nothing to remove.", call. = FALSE)
  }
  if (opts$null_model != "none") {
    out$topology$FDR <- stats::p.adjust(out$topology$p_value, method = "BH")
  }
  out$settings <- opts
  if (opts$return_graph) {
    out$graph <- lapply(results, function(by_target) {
      graphs <- lapply(by_target, function(x) {
        by_step <- lapply(x$steps, function(s) s$snapshot$graph)
        if (length(by_step) == 1L) by_step[[1L]] else by_step
      })
      if (opts$strategy == "group" && length(graphs) > 1L) graphs else graphs[[1L]]
    })
    if (!opts$multiple) out$graph <- out$graph[[1L]]
    snapshots <- lapply(steps, "[[", "snapshot")
    out$removed_nodes <- .ggnv_stack_records(snapshots, "nodes")
    out$removed_edges <- .ggnv_stack_records(snapshots, "edges")
  }
  out
}
