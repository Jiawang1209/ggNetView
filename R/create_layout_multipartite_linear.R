#' Place each group in a column without permuting graph rows
#'
#' @inheritParams ggNetView
#' @returns Positions in graph vertex order.
#' @noRd
create_layout_multipartite_linear <- function(
    graph_obj, node_add = 7, r = 1, scale = TRUE, anchor_dist = 6,
    orientation = "up", angle = 0, group_by = "Modularity", node_order = NULL) {
  .ggnv_layout_number(r, "r", positive = TRUE)
  .ggnv_layout_number(anchor_dist, "anchor_dist", positive = TRUE)
  .ggnv_layout_flag(scale, "scale")
  groups <- .ggnv_position_groups(graph_obj, group_by)
  if (!is.null(node_order)) {
    key <- .ggnv_position_column(graph_obj, node_order, "node_order")
  }
  x <- (seq_along(groups) - (length(groups) + 1) / 2) * anchor_dist
  height <- (max(lengths(groups)) - 1) * r
  xy <- matrix(0, igraph::vcount(graph_obj), 2L)
  for (i in seq_along(groups)) {
    rows <- groups[[i]]
    if (!is.null(node_order)) rows <- rows[order(key[rows], rows)]
    xy[rows, 1L] <- x[i]
    n <- length(rows)
    if (n > 1L) {
      h <- if (scale) height else (n - 1) * r
      xy[rows, 2L] <- seq(h / 2, -h / 2, length.out = n)
    }
  }
  .ggnv_rotate_positions(xy, orientation, angle)
}

# A collinear group has zero hull area. Buffer its convex hull by a small
# circle. This also works for singletons, arbitrary rotations and jitter.
.ggnv_linear_mask <- function(df, expand) {
  groups <- split(seq_len(nrow(df)), df$cluster, drop = TRUE)
  centres <- t(vapply(groups, function(i) c(mean(df$x[i]), mean(df$y[i])), numeric(2)))
  span <- max(diff(range(df$x)), diff(range(df$y)))
  gap <- if (length(groups) > 1L) min(FNN::get.knn(centres, k = 1L)$nn.dist) else span / 3
  width <- if (gap > 0) gap * .12 else max(span * .02, .1)
  theta <- seq(0, 2 * pi, length.out = 49L)[-49L]
  pieces <- lapply(groups, function(i) {
    v <- i[grDevices::chull(df$x[i], df$y[i])]
    x <- as.vector(outer(df$x[v], width * cos(theta), "+"))
    y <- as.vector(outer(df$y[v], width * sin(theta), "+"))
    hull <- grDevices::chull(x, y)
    hull <- c(hull, hull[1L])
    cx <- mean(range(df$x[i]))
    cy <- mean(range(df$y[i]))
    data.frame(x = cx + (x[hull] - cx) * expand, y = cy + (y[hull] - cy) * expand,
               cluster = as.character(df$cluster[i[1L]]), polygon_id = 1L)
  })
  dplyr::bind_rows(pieces)
}

# Keep collinear nodes on their own axis, including after rotation. Removing
# the cumulative marker gaps turns the shortest possible adjustment into
# isotonic regression. For jittered positions use the usual 2D solver.
.ggnv_separate_columns <- function(xy, radius, columns, limit = c(.5, .5)) {
  rows <- split(seq_len(nrow(xy)), columns, drop = TRUE)
  v <- rows[[which.max(lengths(rows))]]
  delta <- sweep(xy[v, , drop = FALSE], 2L, xy[v[1L], ])
  axis <- delta[which.max(rowSums(delta^2)), ]
  len <- sqrt(sum(axis^2))
  if (len < 1e-12) return(NULL)
  axis <- axis / len
  along <- as.vector(xy %*% axis)
  normal <- c(-axis[2L], axis[1L])
  across <- as.vector(xy %*% normal)
  if (any(vapply(rows, function(i) diff(range(across[i])) > 1e-9, TRUE))) return(NULL)

  # At a diagonal the end columns can hit the corners. Leave room for
  # the tallest stack, adjusting the column centres together if needed.
  rows <- lapply(rows, function(i) i[order(along[i])])
  centres <- vapply(rows, function(i) across[i[1L]], numeric(1))
  widths <- vapply(rows, function(i) max(radius[i]), numeric(1))
  height <- max(vapply(rows, function(i) {
    2 * sum(radius[i]) - radius[i[1L]] - radius[i[length(i)]]
  }, numeric(1)))
  side <- which(abs(normal) > 1e-12)
  edge <- min((limit[side] - abs(axis[side]) * height / 2) / abs(normal[side]))
  idx <- order(centres)
  w <- widths[idx]
  gaps <- c(0, cumsum(w[-1L] + w[-length(w)]))
  if (2 * edge < max(gaps)) return(NULL)
  if (length(rows) > 1L && (any(abs(centres) > edge) || any(diff(centres[idx] - gaps) < 0))) {
    target <- stats::isoreg(centres[idx] - gaps)$yf
    shift <- gaps + pmax(-edge, pmin(edge - max(gaps), target)) - centres[idx]
    by_row <- rep(shift, lengths(rows[idx]))[order(unlist(rows[idx], use.names = FALSE))]
    xy <- xy + outer(by_row, normal)
  }

  crowded <- FALSE
  for (i in rows) {
    if (length(i) < 2L) next
    t <- along[i]
    r <- radius[i]
    gaps <- c(0, cumsum(r[-1L] + r[-length(r)]))
    # Intersect this line with the available rectangle in panel coordinates.
    active <- which(abs(axis) > 1e-12)
    offset <- xy[i[1L], active] - axis[active] * t[1L]
    mid <- -offset / axis[active]
    half <- limit[active] / abs(axis[active])
    lo <- max(mid - half)
    hi <- min(mid + half)
    if (hi <= lo) return(NULL)
    if (max(gaps) > hi - lo) {
      crowded <- TRUE
      fitted <- lo + gaps * ((hi - lo) / max(gaps))
    } else {
      if (t[1L] >= lo && max(t) <= hi && all(diff(t - gaps) >= 0)) next
      fitted <- gaps + pmax(lo, pmin(hi - max(gaps), stats::isoreg(t - gaps)$yf))
    }
    xy[i, ] <- xy[i, , drop = FALSE] + outer(fitted - t, axis)
  }
  if (crowded) {
    warning("Some nodes may still overlap. Enlarge the network panel or reduce node sizes or padding.",
            call. = FALSE)
  }
  xy
}
