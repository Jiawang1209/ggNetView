# Both single and linked networks drop nodes before computing coordinates.
# The separate hide_others option only filters already positioned nodes.
.ggnv_drop_others <- function(graph, layout, group_by) {
  if (length(layout) == 1L && layout %in% .ggnv_position_layouts) {
    return(.ggnv_drop_groups(graph, group_by))
  }
  active <- tidygraph::activate(graph, nodes)
  tab <- tidygraph::as_tibble(active)
  fields <- intersect(c("Modularity", "modularity3", "modularity2"), names(tab))
  if (!length(fields)) {
    warning("`drop_others = TRUE` but no module column found in `graph_obj` nodes.")
    return(graph)
  }
  by <- fields[1L]
  if ("name" %in% names(tab)) {
    keep <- tab %>%
      dplyr::filter(as.character(.data[[by]]) != "Others") %>%
      dplyr::pull(name)
    return(tidygraph::filter(active, name %in% !!keep))
  }
  tidygraph::filter(active, as.character(.data[[by]]) != "Others")
}

# The constructor signature determines whether a disc or grid option applies.
# The validated layout-specific controls are supplied by .ggnv_layout_controls().
.ggnv_layout_positions <- function(graph, layout, extra, node_add, r, scale, anchor_dist,
                                   orientation, angle, inner_shrink, nrow, ncol) {
  make_layout <- utils::getFromNamespace(paste0("create_layout_", layout), "ggNetView")
  fields <- names(formals(make_layout))
  args <- list(graph_obj = graph, node_add = node_add, r = r, scale = scale,
               anchor_dist = anchor_dist, orientation = orientation, angle = angle)
  if ("inner_shrink" %in% fields) args["inner_shrink"] <- list(inner_shrink)
  if ("nrow" %in% fields) args["nrow"] <- list(nrow)
  if ("ncol" %in% fields) args["ncol"] <- list(ncol)
  do.call(make_layout, c(args, extra))
}

# A vertex-specific layout already identifies each point. For other layouts
# the assignment step owns jitter and shrink unless refinement is deferred.
.ggnv_assign_modules <- function(graph, positions, layout, layout_module, passthrough,
                                 center, idx, k_nn, push_others_delta, shrink, jitter, jitter_sd) {
  if (passthrough) {
    return(module_layout_passthrough(graph, positions, jitter = jitter, jitter_sd = jitter_sd))
  }
  if (layout_module == "random") {
    return(module_layout(graph, layout = positions, center = center, idx = idx,
                         shrink = shrink, jitter = jitter, jitter_sd = jitter_sd))
  }
  if (layout_module == "order") {
    assign_order <- if (layout == "multirings") module_layout5 else module_layout4
    return(assign_order(graph, layout = positions, center = center, k_nn = k_nn,
                        push_others_delta = push_others_delta, shrink = shrink,
                        jitter = jitter, jitter_sd = jitter_sd))
  }

  # Only an insufficient run of adjacent slots is recoverable.
  cap <- max(1, nrow(positions) - 1)
  repeat {
    attempt <- tryCatch(
      module_layout3(graph, layout = positions, center = center, k_nn = k_nn,
                     push_others_delta = push_others_delta, shrink = shrink,
                     jitter = jitter, jitter_sd = jitter_sd),
      error = identity
    )
    if (!inherits(attempt, "error")) return(attempt)
    if (!grepl("consecutive slots", conditionMessage(attempt), ignore.case = TRUE) ||
        k_nn >= cap) stop(attempt)
    next_k <- min(cap, max(k_nn + 20, ceiling(k_nn * 1.25)))
    if (next_k <= k_nn) stop(attempt)
    warning(sprintf(
      "`layout_module = 'adjacent'` failed at k_nn = %d; retrying with k_nn = %d.",
      k_nn, next_k
    ))
    k_nn <- next_k
  }
}
