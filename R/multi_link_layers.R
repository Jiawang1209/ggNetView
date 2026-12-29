.ggnv_link_palette <- c(
  "#1f78b4", "#e7298a", "#41ab5d", "#807dba", "#fb9a99", "#4eb3d3", "#bc80bd",
  "#e31a1c", "#a6cee3", "#b2df8a", "#33a02c", "#fdbf6f", "#ff7f00", "#cab2d6",
  "#6a3d9a", "#ffff99", "#8dd3c7", "#ffffb3", "#bebada", "#fb8072", "#80b1d3",
  "#fdb462", "#b3de69", "#fccde5", "#d9d9d9", "#bc80bd", "#ccebc5", "#ffed6f"
)

.ggnv_link_style <- function(values, key, i) {
  if (!length(values)) return(values)
  if (length(values) > 1L && key %in% names(values)) return(values[key])
  values[((i - 1L) %% length(values)) + 1L]
}

# Rendering and reporting share a single set of matched pairs. Only plots
# with automatic separation need endpoint identifiers on the layers.
.ggnv_draw_links <- function(p, batches, type, routing, styles) {
  if (!length(styles$color)) styles$color <- .ggnv_link_palette
  for (i in seq_along(batches)) {
    links <- batches[[i]]
    if (!nrow(links)) next
    key <- .ggnv_link_key(links$group_a[1L], links$group_b[1L])
    style <- lapply(styles, .ggnv_link_style, key = key, i = i)
    draw <- dplyr::select(links, x, y, xend, yend)
    if (routing$auto_overlap) {
      draw$.source <- links$source
      draw$.target <- links$target
    }
    draw$group_a <- links$group_a
    draw$group_b <- links$group_b
    if (routing$auto_overlap) draw$.link_type <- type
    p <- .ggnv_draw_link_batch(p, draw, routing, key, style)
  }
  p
}

.ggnv_draw_link_batch <- function(p, links, routing, key, style) {
  if (!routing$curved) {
    return(p + ggplot2::geom_segment(
      data = links, mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
      linetype = style$linetype, linewidth = style$linewidth,
      alpha = style$alpha, color = style$color
    ))
  }
  if (identical(routing$mode, "cross")) {
    points <- .ggnv_link_beziers(links, routing$circles, routing$curvature, key)
    if (!nrow(points)) return(p)
    if (routing$auto_overlap) {
      attr(points, "ggnv_links") <- links[unique(points$.curve_id), , drop = FALSE]
    }
    return(p + ggforce::geom_bezier2(
      data = points, mapping = ggplot2::aes(x = x, y = y, group = .curve_id),
      linetype = style$linetype, linewidth = style$linewidth,
      alpha = style$alpha, color = style$color, lineend = "round"
    ))
  }

  dx <- links$xend - links$x
  dy <- links$yend - links$y
  mx <- (links$x + links$xend) / 2
  my <- (links$y + links$yend) / 2
  side <- ifelse(mx * (-dy) + my * dx >= 0, 1, -1)
  if (!identical(routing$mode, "inward")) side <- -side
  links$.curv_abs <- abs(routing$curvature)
  for (direction in c(1, -1)) {
    part <- links[side == direction, , drop = FALSE]
    if (!nrow(part)) next
    p <- p + ggplot2::geom_curve(
      data = part, mapping = ggplot2::aes(x = x, xend = xend, y = y, yend = yend),
      curvature = direction * abs(routing$curvature), linetype = style$linetype,
      linewidth = style$linewidth, alpha = style$alpha, color = style$color
    )
  }
  p
}
