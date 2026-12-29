# ggplot2 trains the scales before grid knows how much space the panel gets.
# Defer just the network geoms. All layers of a build share a Layout object,
# so even edges drawn behind the points can use the final point sizes.
.ggnv_defer_layer <- function(layer, spec) {
  force(layer)
  force(spec)
  ggplot2::ggproto(NULL, layer, ggnv_spec = spec,
    draw_geom = function(self, data, layout) {
      draw <- ggplot2::ggproto_parent(layer, self)$draw_geom
      if (!nrow(data)) return(draw(data, layout))
      if (nrow(layout$layout) != 1L || !inherits(layout$coord, "CoordCartesian")) {
        if (spec$kind == "points") {
          warning("Automatic node separation requires one Cartesian panel per plot. ",
                  "Use a numeric `overlap_span_mm` for a fixed layout.", call. = FALSE)
        }
        return(draw(data, layout))
      }
      if (is.null(layout$ggnv_state)) {
        layout$ggnv_state <- new.env(parent = emptyenv())
      }
      state <- layout$ggnv_state
      if (spec$kind == "points") {
        state$points[[spec$network]] <- list(data = data, spec = spec)
      }
      list(grid::gTree(cl = "ggnv_layer", data = data, spec = spec,
                       draw = draw, layout = layout, state = state))
    })
}

#' @importFrom grid makeContent
#' @export
makeContent.ggnv_layer <- function(x) {
  mm <- c(grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE),
          grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE))
  state <- x$state
  data <- x$data
  if (length(state$points) && all(is.finite(mm) & mm > 0)) {
    if (!identical(state$mm, mm)) {
      panel <- x$layout$panel_params[[1L]]
      dims <- mm
      if (inherits(x$layout$coord, "CoordFlip")) {
        dims <- rev(dims)
        panel[c("x.range", "y.range")] <- panel[c("y.range", "x.range")]
      }
      state$positions <- lapply(state$points, .ggnv_panel_nodes, panel = panel, mm = dims)
      state$mm <- mm
    }
    data <- .ggnv_panel_data(data, x$spec, state$positions)
  }
  grob <- x$draw(data, x$layout)[[1L]]
  grid::setChildren(x, grid::gList(grob))
}

# Work in physical space. A network may occupy only a fraction of the
# viewport (heatmaps, outside labels, multiple linked networks).
.ggnv_panel_nodes <- function(point, panel, mm) {
  d <- point$data
  spec <- point$spec
  origin <- c(panel$x.range[1], panel$y.range[1])
  scale <- mm / c(diff(panel$x.range), diff(panel$y.range))
  xy <- as.matrix(d[c("x", "y")])
  diameter <- d$size + d$stroke + spec$padding
  ok <- is.finite(xy[, 1]) & is.finite(xy[, 2]) & is.finite(diameter)
  if (sum(ok) > 1L && all(is.finite(scale) & scale != 0)) {
    pos <- sweep(sweep(xy[ok, , drop = FALSE], 2, origin), 2, scale, "*")
    extent <- apply(pos, 2, range)
    centre <- colMeans(extent)
    span <- max(extent[2, ] - extent[1, ])
    if (span == 0) span <- min(mm)
    radius <- diameter[ok] / (2 * span)
    # Keep centres inside the panel even for very flat layouts. Do not
    # change point sizes to force an impossible packing.
    limit <- pmin(.5, pmin(centre, mm - centre) / span - max(radius))
    if (any(limit <= 0) || any(radius > 1) ||
        sum(pi * radius^2) > prod(2 * (limit + max(radius)))) {
      warning("Some nodes may still overlap. Enlarge the network panel or reduce node sizes or padding.",
              call. = FALSE)
    } else {
      unit_xy <- sweep(pos, 2, centre) / span
      start <- unit_xy
      if (!is.null(spec$reserve)) {
        groups <- spec$reserve[ok]
        groups <- match(groups, unique(groups[groups > 0L]), nomatch = 0L)
        start <- .ggnv_reserve_groups(start, groups, radius)
      }
      adjusted <- if (!is.null(spec$columns)) {
        .ggnv_separate_columns(start, radius, spec$columns[ok], limit)
      }
      if (is.null(adjusted)) adjusted <- ggnv_separate_cpp(start, radius, limit[1], limit[2])
      xy[ok, ] <- xy[ok, , drop = FALSE] + sweep((adjusted - unit_xy) * span, 2, scale, "/")
    }
  }
  # The returned layout retains its original coordinates. Only the last
  # drawing of this particular plot is recorded for density map reuse.
  capture <- spec$capture
  if (is.environment(capture)) {
    if (!is.null(spec$tree)) {
      # ggraph may order siblings differently from the input vertex table.
      rows <- order(spec$nodes$.ggraph.orig_index)
      capture$xy <- xy[rows, , drop = FALSE]
      capture$names <- spec$nodes$name[rows]
    } else {
      capture$xy <- xy
      capture$names <- spec$nodes$name
    }
  }
  result <- list(xy = xy, nodes = spec$nodes)
  if (!is.null(spec$tree)) {
    # Recompute the ggraph diagonal paths and leaf angles from the same
    # tree. The dendrogram layout itself is never rerun.
    p <- spec$tree
    p$data$x <- xy[, 1]
    p$data$y <- xy[, 2]
    result$tree <- ggplot2::ggplot_build(p)$data
  }
  result
}

.ggnv_centres <- function(net, by, ids) {
  groups <- as.character(net$nodes[[by]])
  key <- match(groups, unique(groups))
  means <- rowsum(net$xy, key) / tabulate(key)
  means[match(as.character(ids), unique(groups)), , drop = FALSE]
}

.ggnv_panel_mask <- function(data, spec, net) {
  # A contour can have a different vertex count after separation. Reuse
  # trained colours by cluster, and assign a group to each new contour.
  mask <- do.call(generateMask_ggnetview, c(list(
    dims = as.data.frame(net$xy[spec$rows, , drop = FALSE]),
    clusters = spec$clusters
  ), spec$mask))
  style <- match(as.character(mask$cluster), spec$style)
  keep <- !is.na(style)
  data <- data[style[keep], , drop = FALSE]
  data$x <- mask$x[keep]
  data$y <- mask$y[keep]
  data$group <- as.integer(interaction(mask$cluster[keep], mask$polygon_id[keep], drop = TRUE))
  if (!is.null(spec$mask$layout) && "ring_id" %in% names(mask)) {
    data$subgroup <- mask$ring_id[keep]
  }
  data
}

.ggnv_panel_data <- function(data, spec, positions) {
  if (spec$kind == "link") return(.ggnv_panel_link(data, spec, positions))
  net <- positions[[spec$network]]
  if (is.null(net)) return(data)
  if (spec$kind == "mask") return(.ggnv_panel_mask(data, spec, net))
  if (spec$kind == "tree") {
    fresh <- net$tree[[spec$index]]
    cols <- intersect(c("x", "y", "xend", "yend", "angle"), names(fresh))
    data[cols] <- fresh[cols]
    return(data)
  }
  if (spec$kind == "above") {
    data$x <- vapply(spec$rows, function(i) mean(net$xy[i, 1]), numeric(1))
    data$y <- vapply(spec$rows, function(i) max(net$xy[i, 2]), numeric(1)) + spec$pad
    return(data)
  }
  xy <- switch(spec$kind,
    points = net$xy,
    centres = .ggnv_centres(net, spec$by, spec$ids),
    net$xy[spec$rows, , drop = FALSE]
  )
  if (isTRUE(spec$nudge)) {
    data$x_orig <- xy[, 1]
    data$y_orig <- xy[, 2]
  } else {
    data$x <- xy[, 1]
    data$y <- xy[, 2]
  }
  if (spec$kind == "edge") {
    data$xend <- net$xy[spec$to, 1]
    data$yend <- net$xy[spec$to, 2]
  }
  data
}

# Capture vertex identities before ggplot2 drops unmapped columns. No
# coordinate matching: distinct vertices can start at exactly the same spot.
.ggnv_auto_overlap <- function(p, padding, layout, strength = 0, by = "Modularity",
                               mask = NULL, mask_by = "Modularity", tree = FALSE,
                               network = "network", layers = seq_along(p$layers),
                               mask_nodes = NULL, capture = NULL) {
  point <- layers[vapply(p$layers[layers], function(l) {
    inherits(l$geom, "GeomPoint") && (tree || "name" %in% names(l$data))
  }, logical(1))]
  if (length(point) != 1L) return(p)
  nodes <- if (tree) p$data else p$layers[[point]]$data
  reserve <- if (strength > 0 && layout %in% c("forceatlas2", .ggnv_force_layouts)) {
    .ggnv_layout_groups(nodes, by)
  }
  original <- if (tree) p
  for (i in layers) {
    layer <- p$layers[[i]]
    if (!is.null(layer$ggnv_spec)) next
    raw <- layer$data
    spec <- if (i == point) {
      list(kind = "points", nodes = nodes, padding = padding, reserve = reserve, tree = original)
    } else if (tree) {
      list(kind = "tree", index = i)
    } else if (inherits(layer$geom, "GeomSegment") &&
               all(c("from_id", "to_id") %in% names(raw))) {
      list(kind = "edge", rows = match(raw$from_id, nodes$name), to = match(raw$to_id, nodes$name))
    } else if (inherits(layer$geom, "GeomPolygon") && "cluster" %in% names(raw)) {
      src <- if (is.null(mask_nodes)) nodes else mask_nodes
      if (layout %in% .ggnv_position_layouts) mask$layout <- layout
      list(kind = "mask", mask = mask, style = as.character(raw$cluster),
           rows = match(src$name, nodes$name), clusters = src[[mask_by]])
    } else if (all(c("x_to", "y_to", "ID") %in% names(raw))) {
      list(kind = "centres", by = "Modularity", ids = raw$ID)
    } else if (all(c(".ggnv_pad", ".label_text") %in% names(raw))) {
      rows <- split(seq_len(nrow(nodes)), nodes[[by]], drop = TRUE)
      list(kind = "above", rows = rows[as.character(raw[[by]])], pad = raw$.ggnv_pad)
    } else if ("mx" %in% names(raw) && ".label_text" %in% names(raw)) {
      repel <- inherits(layer$geom, "GeomTextRepel")
      if (repel && "elbow_x" %in% names(raw)) next
      list(kind = "centres", by = by, ids = raw[[by]], nudge = repel)
    } else if (".mag_group" %in% names(raw)) {
      list(kind = "node", rows = seq_len(nrow(raw)))
    } else if (all(c("name", "x", "y") %in% names(raw))) {
      list(kind = "node", rows = match(raw$name, nodes$name),
           nudge = inherits(layer$geom, "GeomTextRepel"))
    } else next
    if (i == point && layout == "multipartite_linear") spec$columns <- nodes[[by]]
    if (i == point && !is.null(capture)) spec$capture <- capture
    spec$network <- network
    p$layers[[i]] <- .ggnv_defer_layer(layer, spec)
  }
  p
}

# Cross-network links are drawn in separate layers, sometimes before
# either network. Keep both group keys even when the vertex names agree.
.ggnv_auto_links <- function(p) {
  for (i in seq_along(p$layers)) {
    layer <- p$layers[[i]]
    raw <- layer$data
    links <- attr(raw, "ggnv_links")
    bezier <- !is.null(links)
    if (!bezier) links <- raw
    if (!all(c(".link_type", ".source", ".target", "group_a", "group_b") %in% names(links))) next
    spec <- list(kind = "link", bezier = bezier, module = links$.link_type[1] == "module",
                 a = links$group_a[1], b = links$group_b[1],
                 source = links$.source, target = links$.target)
    p$layers[[i]] <- .ggnv_defer_layer(layer, spec)
  }
  p
}

.ggnv_panel_link <- function(data, spec, positions) {
  endpoint <- function(net, ids) {
    if (spec$module) return(.ggnv_centres(net, "Modularity", ids))
    net$xy[match(ids, net$nodes$name), , drop = FALSE]
  }
  a <- endpoint(positions[[spec$a]], spec$source)
  b <- endpoint(positions[[spec$b]], spec$target)
  if (!spec$bezier) {
    data$x <- a[, 1]
    data$y <- a[, 2]
    data$xend <- b[, 1]
    data$yend <- b[, 2]
  } else {
    # ggforce has already sampled each quadratic. Interpolating the two
    # endpoint shifts preserves its bend relative to the new chord.
    path <- rle(data$group)
    start <- cumsum(path$lengths) - path$lengths + 1L
    end <- cumsum(path$lengths)
    k <- rep(seq_along(start), path$lengths)
    t <- (seq_len(nrow(data)) - start[k]) / (end[k] - start[k])
    for (axis in c("x", "y")) {
      d <- data[[axis]]
      data[[axis]] <- d + (1 - t) * (a[, axis] - d[start])[k] + t * (b[, axis] - d[end])[k]
    }
  }
  data
}
