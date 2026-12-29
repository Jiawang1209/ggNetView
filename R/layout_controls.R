.ggnv_layout_number <- function(x, name, positive = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < 0 || (positive && x == 0)) {
    stop("`", name, "` must be a single finite ",
         if (positive) "positive" else "non-negative", " number.", call. = FALSE)
  }
}

.ggnv_layout_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  }
}

#' Validate layout controls and select the arguments for the coordinate generator
#'
#' @inheritParams ggNetView
#' @returns A named list for the selected layout. Omit a NULL iteration
#'   limit to retain the engine's own default, including the size-dependent
#'   limit in fr1 and the per-module limit in WGCNA.
#' @noRd
.ggnv_layout_controls <- function(layout, group_by, module_strength, prevent_overlap,
                                  overlap_padding, overlap_span_mm, iterations, gravity,
                                  scaling_ratio, linlog, strong_gravity,
                                  node_order = NULL, center_module = NULL, core_by = NULL,
                                  center = TRUE, layout_module = "random", shrink = 1) {
  .ggnv_layout_number(module_strength, "module_strength")
  .ggnv_layout_flag(prevent_overlap, "prevent_overlap")
  .ggnv_layout_number(overlap_padding, "overlap_padding")
  if (!is.null(overlap_span_mm)) {
    .ggnv_layout_number(overlap_span_mm, "overlap_span_mm", positive = TRUE)
  }
  if (identical(group_by, "pie") &&
      (layout %in% c("forceatlas2", .ggnv_position_layouts) || prevent_overlap || module_strength > 0 ||
       !is.null(iterations))) {
    stop("ForceAtlas2 and node layout controls do not apply to pie plots.", call. = FALSE)
  }
  extra <- list()
  selectors <- list(node_order = node_order, center_module = center_module, core_by = core_by)
  for (arg in names(selectors)) {
    value <- selectors[[arg]]
    if (!is.null(value)) {
      target <- .ggnv_position_selectors[[arg]]
      if (layout != target) {
        stop("`", arg, "` is specific to layout '", target, "'.", call. = FALSE)
      }
      extra[[arg]] <- value
    }
  }
  if (layout %in% .ggnv_position_layouts) {
    extra$group_by <- group_by
    extra$layout_module <- layout_module
    # The generators know the exact bands and anchors before rotation.
    if (layout %in% c("core_periphery", "circular_modules_centered")) {
      extra$module_strength <- module_strength
      extra$shrink <- shrink
    }
  }
  if (layout == "core_periphery") extra$center <- center
  if (!is.null(iterations)) {
    if (!layout %in% c("forceatlas2", "fr", "fr1", "fr2", "kk", "stress", "WGCNA",
                       "circular_modules_centered")) {
      stop("`iterations` is not supported by layout '", layout, "'.", call. = FALSE)
    }
    .ggnv_layout_number(iterations, "iterations", positive = TRUE)
    if (iterations > .Machine$integer.max || iterations != floor(iterations)) {
      stop("`iterations` must be a positive integer.", call. = FALSE)
    }
    extra$iterations <- as.integer(iterations)
  }
  .ggnv_layout_number(gravity, "gravity")
  .ggnv_layout_number(scaling_ratio, "scaling_ratio", positive = TRUE)
  .ggnv_layout_flag(linlog, "linlog")
  .ggnv_layout_flag(strong_gravity, "strong_gravity")
  if (layout == "forceatlas2") {
    extra <- c(extra, list(gravity = gravity, scaling_ratio = scaling_ratio,
                           linlog = linlog, strong_gravity = strong_gravity,
                           module_strength = module_strength, group_by = group_by))
  } else if (gravity != 1 || scaling_ratio != 2 || linlog || strong_gravity) {
    stop("`gravity`, `scaling_ratio`, `linlog` and `strong_gravity` are ",
         "specific to layout 'forceatlas2'.", call. = FALSE)
  }
  extra
}

# Use the existing degree-first convention only inside a fixed column,
# disc or band. The native positions already keep group members adjacent.
.ggnv_position_key <- function(graph_obj, layout_module) {
  if (layout_module != "order") return(NULL)
  degree <- igraph::vertex_attr(graph_obj, "Degree")
  if (is.null(degree)) degree <- igraph::degree(graph_obj)
  dplyr::desc(degree)
}

#' Identify the groups eligible for module attraction
#'
#' @param nodes Node table or list of vertex attributes in coordinate order.
#' @param group_by Name of the attribute defining visual groups.
#' @returns Integer group indices. Zero marks missing labels and Others.
#' @noRd
.ggnv_layout_groups <- function(nodes, group_by) {
  if (!is.character(group_by) || length(group_by) != 1L ||
      is.na(group_by) || !group_by %in% names(nodes)) {
    stop("`group_by` must name a node column for module attraction.", call. = FALSE)
  }
  label <- as.character(nodes[[group_by]])
  # Others often combines many independent communities.
  match(label, unique(label[!is.na(label) & label != "Others"]), nomatch = 0L)
}

.ggnv_force_layouts <- c("fr", "fr1", "fr2", "kk", "stress", "nicely", "nicely1", "lgl")

# Slot exchange should not send the largest hubs from the centre to the
# outside of their module. Preserve each member's previous radial rank.
.ggnv_refine_slots <- function(xy, groups, strength) {
  slots <- ggnv_swap_slots_cpp(xy, groups, strength)
  active <- which(groups > 0L)
  radial_order <- function(z) order(rowSums(sweep(z, 2L, colMeans(z))^2))
  for (i in split(active, groups[active])) {
    old <- xy[i, , drop = FALSE]
    new <- slots[i, , drop = FALSE]
    if (!identical(old, new)) {
      slots[i[radial_order(old)], ] <- new[radial_order(new), , drop = FALSE]
    }
  }
  slots
}

# For existing force engines, start at the assigned coordinates and balance
# attraction to the module mean against motion from the starting point and
# changes in the original edge vectors. Isolated vertices have no edge term.
.ggnv_relax_modules <- function(xy, groups, placed, strength) {
  active <- which(groups > 0L)
  if (!length(active)) return(xy)
  edges <- placed$ggplot_data$ggplot_edge_df
  ids <- placed$graph_ly_final$name
  source <- match(edges$from_id, ids)
  target <- match(edges$to_id, ids)
  from <- c(source, target)
  to <- c(target, source)
  degree <- tabulate(from, nrow(xy))
  linked <- which(degree > 0L)
  count <- tabulate(groups)
  current <- xy
  for (iter in seq_len(30L)) {
    centre <- rowsum(current[active, , drop = FALSE], groups[active]) / count
    offset <- current - xy
    smooth <- matrix(0, nrow(xy), 2L)
    if (length(linked)) {
      smooth[linked, ] <- rowsum(offset[to, , drop = FALSE], from) / degree[linked]
    }
    target <- centre[groups[active], , drop = FALSE]
    update <- (target - xy[active, , drop = FALSE]) * strength +
      smooth[active, , drop = FALSE]
    update <- update / (1 + strength + (degree[active] > 0L))
    current[active, ] <- xy[active, , drop = FALSE] + update
    if (max(abs(update - offset[active, , drop = FALSE])) < 1e-9) break
  }
  current
}

# Keep a module's local frame. Increasing attraction acts more strongly on
# outlying nodes than on its core, unlike the uniform shrink multiplier.
.ggnv_attract_offsets <- function(delta, strength) {
  if (strength > 0) {
    distance <- sqrt(rowSums(delta^2))
    if (max(distance) > 0) {
      delta <- delta / (1 + strength * distance / max(distance))
    }
  }
  delta
}

.ggnv_contract_groups <- function(xy, group, strength, shrink) {
  members <- which(group > 0L)
  for (rows in split(members, group[members])) {
    if (length(rows) < 2L) next
    pos <- xy[rows, , drop = FALSE]
    centre <- colMeans(pos)
    delta <- .ggnv_attract_offsets(sweep(pos, 2L, centre), strength)
    xy[rows, ] <- sweep(delta * shrink, 2L, centre, "+")
  }
  xy
}

# Unwrap each occupied arc across its largest gap, so that a group straddling
# -pi and pi stays together. For a complete evenly spaced ring, use its
# first point as the cut to make the result equivariant to rotating the plot.
.ggnv_contract_arcs <- function(xy, groups, strength, shrink, band = NULL) {
  radius <- sqrt(rowSums(xy^2))
  active <- which(groups > 0L & radius > 0)
  ring <- if (is.null(band)) signif(radius[active], 12L) else band[active]
  ring <- interaction(ring, groups[active], drop = TRUE)
  for (i in split(active, ring)) {
    if (length(i) < 2L) next
    a <- atan2(xy[i, 2], xy[i, 1])
    sorted <- sort(a)
    gaps <- diff(c(sorted, sorted[1] + 2 * pi))
    first <- if (diff(range(gaps)) < 1e-10) a[1] else {
      sorted[which.max(gaps) %% length(i) + 1L]
    }
    unwrapped <- (a - first) %% (2 * pi)
    mid <- mean(unwrapped)
    offset <- unwrapped - mid
    if (max(abs(offset)) > 0) {
      offset <- offset / (1 + strength * abs(offset) / max(abs(offset)))
    }
    theta <- first + mid + shrink * offset
    xy[i, ] <- radius[i] * cbind(cos(theta), sin(theta))
  }
  xy
}

.ggnv_jitter_nodes <- function(d, sd) {
  .ggnv_layout_number(sd, "node_jitter_sd")
  d$x <- d$x + stats::rnorm(nrow(d), sd = sd)
  d$y <- d$y + stats::rnorm(nrow(d), sd = sd)
  d
}

#' Adjust leaves of a circular dendrogram and separate its node symbols
#'
#' @inheritParams ggNetView
#' @param ly Circular ggraph layout with leaf and original vertex indices.
#' @param graph Tree whose edges identify the parent of each leaf.
#' @param strength Module attraction within each set of sibling leaves.
#' @param jitter,sd Whether to jitter leaves and the standard deviation in layout units.
#' @param padding,span_mm Requested gap and longer network span in millimetres.
#' @returns The ggraph layout with adjusted coordinates and its original indices.
#' @noRd
.ggnv_finish_tree <- function(ly, graph, group_by, strength, shrink, jitter, sd,
                              prevent_overlap, padding, span_mm) {
  d <- as.data.frame(ly)
  if (strength > 0 || shrink != 1) {
    .ggnv_layout_number(shrink, "shrink")
    if (identical(group_by, "Modularity") && !"Modularity" %in% names(d)) {
      group_by <- "type"
    }
    groups <- .ggnv_layout_groups(d, group_by)
    edges <- igraph::as_edgelist(graph, names = FALSE)
    parent <- edges[match(d$.ggraph.orig_index, edges[, 2]), 1]
    active <- d$leaf & groups > 0L & !is.na(parent)
    siblings <- interaction(parent, groups, drop = TRUE)
    groups <- match(siblings, unique(siblings[active]), nomatch = 0L)
    groups[!active] <- 0L
    d[, c("x", "y")] <- .ggnv_contract_arcs(as.matrix(d[, c("x", "y")]),
                                             groups, strength, shrink)
  }
  if (isTRUE(jitter)) {
    moved <- .ggnv_jitter_nodes(d[d$leaf, , drop = FALSE], sd)
    d[d$leaf, c("x", "y")] <- moved[, c("x", "y")]
  }
  if (prevent_overlap) {
    d <- .ggnv_separate_nodes(d, "node_size", c(3, 15), .55, padding, span_mm)
  }
  ly$x <- d$x
  ly$y <- d$y
  ly
}

# Some force layouts put most nodes into a small part of the drawing.
# Reserve space for each group before separating individual points, otherwise
# local collision resolution can interleave neighbouring communities.
.ggnv_reserve_groups <- function(xy, groups, radius) {
  active <- groups > 0L
  if (length(unique(groups[active])) < 2L) return(xy)
  centres <- rowsum(xy[active, , drop = FALSE], groups[active]) / tabulate(groups)
  # Approximate packed discs, with room for gaps and irregular boundaries.
  area <- rowsum(radius[active]^2, groups[active])[, 1]
  if (sum(area) * pi > 0.45) return(xy)
  packed_radius <- sqrt(area)
  adjusted <- ggnv_separate_cpp(centres, 1.3 * packed_radius)
  if (identical(adjusted, centres)) return(xy)
  # Leave a margin for outer members. Without it, dense groups at the
  # boundary can flatten into rows when individual points are separated.
  limit <- 0.5 - 1.1 * packed_radius
  shifts <- pmin(pmax(adjusted, -limit), limit) - centres
  xy[active, ] <- xy[active, , drop = FALSE] + shifts[groups[active], , drop = FALSE]
  extent <- apply(xy, 2L, range)
  sweep(xy, 2L, colMeans(extent)) / max(extent[2, ] - extent[1, ])
}

#' Separate nodes using the area palette of the plotted size scale
#'
#' @param d Node table with x and y coordinates.
#' @param node_size Fixed size or the name of a numeric node attribute.
#' @param size_range Output range for mapped sizes, including the midpoint
#'   used when the attribute is constant.
#' @param stroke Border width added to the estimated diameter.
#' @param padding,span_mm Requested gap and longer network span in millimetres.
#'   If the span is NULL, validate inputs and defer separation to grid.
#' @param columns Optional group vector for preserving linear column order.
#' @param reserve_groups Optional integer group indices for reserving space
#'   around crowded force-layout groups before separating individual points.
#' @returns The node table in the original order and layout units.
#' @noRd
.ggnv_separate_nodes <- function(d, node_size, size_range, stroke, padding, span_mm,
                                 reserve_groups = NULL, columns = NULL) {
  if (nrow(d) < 2L) return(d)
  .ggnv_layout_number(stroke, "node_stroke")
  if (is.character(node_size)) {
    if (length(node_size) != 1L || !node_size %in% names(d) ||
        !is.numeric(d[[node_size]]) || any(!is.finite(d[[node_size]]))) {
      stop("`node_size` must name a finite numeric column for overlap prevention.",
           call. = FALSE)
    }
    if (!is.numeric(size_range) || length(size_range) != 2L ||
        any(!is.finite(size_range)) || any(size_range < 0)) {
      stop("`node_size_range` must contain two finite non-negative sizes.", call. = FALSE)
    }
  } else {
    .ggnv_layout_number(node_size, "node_size")
  }
  xy <- as.matrix(d[, c("x", "y")])
  if (any(!is.finite(xy))) stop("Non-finite layout coordinates.", call. = FALSE)
  if (is.null(span_mm)) return(d)
  sizes <- if (is.character(node_size)) {
    ggplot2::scale_size(range = size_range)$palette(scales::rescale(d[[node_size]]))
  } else rep(node_size, nrow(d))
  radius <- (sizes + stroke + padding) / (2 * span_mm)
  if (any(!is.finite(radius)) || max(radius) > 1) {
    stop("Node size or padding is too large for `overlap_span_mm`.", call. = FALSE)
  }
  extent <- apply(xy, 2L, range)
  span <- max(extent[2, ] - extent[1, ])
  if (span == 0) span <- 1
  centre <- colMeans(extent)
  unit_xy <- sweep(xy, 2L, centre) / span
  start <- if (is.null(reserve_groups)) unit_xy else {
    .ggnv_reserve_groups(unit_xy, reserve_groups, radius)
  }
  adjusted <- if (!is.null(columns)) .ggnv_separate_columns(start, radius, columns)
  if (is.null(adjusted)) adjusted <- ggnv_separate_cpp(start, radius)
  if (!identical(unit_xy, adjusted)) {
    d$x <- centre[1] + adjusted[, 1] * span
    d$y <- centre[2] + adjusted[, 2] * span
  }
  d
}

#' Apply optional adjustments and refresh edge endpoints
#'
#' @inheritParams ggNetView
#' @param placed Assigned node coordinates, graph and plotting data.
#' @param jitter,jitter_sd Whether to jitter and the standard deviation in layout units.
#' @param size_range,stroke Range for mapped node sizes and node border width.
#' @param padding,span_mm Requested gap and longer network span in millimetres.
#' @returns The updated placement with original vertex identities and
#'   edge endpoints matched to the adjusted positions.
#' @noRd
.ggnv_finish_layout <- function(placed, layout, group_by, module_strength, shrink,
                                jitter, jitter_sd, prevent_overlap, node_size,
                                size_range, stroke, padding, span_mm) {
  d <- placed$graph_ly_final
  reserve_groups <- NULL
  if (layout %in% c("forceatlas2", .ggnv_position_layouts) || module_strength > 0) {
    .ggnv_layout_number(shrink, "shrink")
    xy <- as.matrix(d[, c("x", "y")])
    if (!layout %in% c("core_periphery", "circular_modules_centered") &&
        (module_strength > 0 || shrink != 1)) {
      groups <- .ggnv_layout_groups(d, group_by)
      # Self-arranging and block layouts keep their assigned module regions.
      if (layout == "forceatlas2") {
        # The solver already applied the module springs.
        if (module_strength > 0) reserve_groups <- groups
        strength <- 0
      } else if (layout == "multirings") {
        xy <- .ggnv_contract_arcs(xy, groups, module_strength, shrink)
        strength <- 0
        shrink <- 1
      } else if (layout %in% .ggnv_force_layouts) {
        xy <- .ggnv_relax_modules(xy, groups, placed, module_strength)
        reserve_groups <- groups
        strength <- 0
      } else if (layout == "multipartite_linear") {
        # Each column is already defined by group_by.
        strength <- module_strength
      } else if (layout %in% c("WGCNA", "circlepack") ||
                 grepl("partite|^circular_modules_|^consensus_module_", layout)) {
        # A custom grouping may span several fixed discs. Contract only
        # within the intersection of a disc and the selected group.
        block <- interaction(d$Modularity, groups, drop = TRUE)
        groups <- match(block, unique(block[groups > 0L]), nomatch = 0L)
        strength <- module_strength
      } else {
        xy <- .ggnv_refine_slots(xy, groups, module_strength)
        strength <- 0
      }
      if (strength > 0 || shrink != 1) {
        xy <- .ggnv_contract_groups(xy, groups, strength, shrink)
      }
    }
    d$x <- xy[, 1]
    d$y <- xy[, 2]
    if (isTRUE(jitter)) d <- .ggnv_jitter_nodes(d, jitter_sd)
  }
  if (prevent_overlap) {
    d <- .ggnv_separate_nodes(d, node_size, size_range, stroke, padding, span_mm,
                              reserve_groups, if (layout == "multipartite_linear") d[[group_by]])
  }
  placed$graph_ly_final <- d
  placed$layout <- d[, c("x", "y")]
  placed$ggplot_data <- get_location(d, placed$graph_obj)
  placed
}
