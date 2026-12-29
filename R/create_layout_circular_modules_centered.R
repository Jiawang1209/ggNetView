#' Arrange local module layouts around a selected central module
#'
#' The largest non-Others group is central by default. Ties follow group
#' order, as do the surrounding groups, clockwise from the top. Each disc
#' has radius `r * sqrt(n)`, or the largest such radius when `scale = FALSE`.
#' The requested ring radius `anchor_dist` is increased if needed to give
#' the discs a 15 percent gap. As in WGCNA, `inner_shrink` changes only
#' the point clouds, so values above one can extend beyond their discs.
#'
#' @inheritParams ggNetView
#' @returns A data frame with x and y coordinates in graph vertex order.
#' @noRd
create_layout_circular_modules_centered <- function(
    graph_obj, node_add = 7, r = 1, scale = TRUE, anchor_dist = 6,
    orientation = "up", angle = 0, group_by = "Modularity",
    center_module = NULL, inner_shrink = 1, iterations = NULL,
    layout_module = "random", module_strength = 0, shrink = 1) {
  .ggnv_layout_number(r, "r", positive = TRUE)
  .ggnv_layout_number(anchor_dist, "anchor_dist", positive = TRUE)
  .ggnv_layout_number(inner_shrink, "inner_shrink", positive = TRUE)
  .ggnv_layout_number(shrink, "shrink")
  .ggnv_layout_flag(scale, "scale")
  groups <- .ggnv_position_groups(graph_obj, group_by)
  sizes <- lengths(groups)
  if (is.null(center_module)) {
    eligible <- which(names(groups) != "Others")
    central <- if (length(eligible)) eligible[which.max(sizes[eligible])] else 1L
  } else {
    if (length(center_module) != 1L || !is.null(dim(center_module)) ||
        !(is.character(center_module) || is.numeric(center_module)) ||
        is.na(center_module) || (is.numeric(center_module) && !is.finite(center_module))) {
      stop("`center_module` must be a single group name or NULL.", call. = FALSE)
    }
    central <- match(as.character(center_module), names(groups))
    if (is.na(central)) {
      stop("`center_module` '", center_module, "' was not found in '", group_by,
           "'. Available groups: ", paste(names(groups), collapse = ", "), call. = FALSE)
    }
  }

  radii <- r * sqrt(sizes)
  if (!scale) radii[] <- max(radii)
  anchors <- matrix(0, nrow = length(groups), ncol = 2L)
  outer <- setdiff(seq_along(groups), central)
  k <- length(outer)
  if (k > 0L) {
    required <- radii[central] + max(radii[outer])
    if (k > 1L) {
      # The shortest chord must fit even the two largest outer discs.
      largest <- sort(radii[outer], decreasing = TRUE)[1:2]
      required <- max(required, sum(largest) / (2 * sin(pi / k)))
    }
    theta <- 2 * pi * (seq_len(k) - 1L) / k
    anchors[outer, ] <- max(anchor_dist, 1.15 * required) * cbind(sin(theta), cos(theta))
  }

  # FR needs positive weights. Zero edges exert no attraction and are
  # removed from the working copy only. Keep the original graph for plotting.
  graph <- igraph::as.igraph(graph_obj)
  weights <- igraph::edge_attr(graph, "weight")
  if (!is.null(weights)) {
    if (!is.numeric(weights) || any(!is.finite(weights))) {
      stop("Circular modules require finite numeric edge weights.", call. = FALSE)
    }
    if (any(weights < 0)) graph <- igraph::set_edge_attr(graph, "weight", value = abs(weights))
    if (any(weights == 0)) graph <- igraph::delete_edges(graph, which(weights == 0))
  }

  xy <- matrix(0, nrow = igraph::vcount(graph), ncol = 2L)
  key <- .ggnv_position_key(graph_obj, layout_module)
  for (i in seq_along(groups)) {
    # Induced subgraphs use original vertex order, even for interleaved groups.
    keep <- groups[[i]]
    if (length(keep) == 1L) {
      xy[keep, ] <- anchors[i, ]
      next
    }
    local <- as.matrix(.fill_disc_fr(graph, keep, 0, 0, radius = 1, iterations = iterations))
    # Disconnected groups may include uniform draws. Recenter them and
    # enforce the disc bound without moving the anchor or changing shape.
    local <- sweep(local, 2L, colMeans(local))
    local <- local / max(1, sqrt(rowSums(local^2)))
    if (names(groups)[i] != "Others" && (module_strength > 0 || shrink != 1)) {
      # Unequal attraction can shift the mean of an asymmetric point cloud.
      local <- .ggnv_attract_offsets(local, module_strength)
      local <- sweep(local, 2L, colMeans(local)) * shrink
    }
    if (!is.null(key)) {
      # Retain the local FR slots and their relative order for tied degrees.
      distance <- rowSums(local^2)
      keep <- keep[order(key[keep], distance)]
      local <- local[order(distance), , drop = FALSE]
    }
    xy[keep, ] <- sweep(local * radii[i] * inner_shrink, 2L, anchors[i, ], "+")
  }
  .ggnv_rotate_positions(xy, orientation, angle)
}
