# Pair keys are shared by named colours, line styles and preferred bends.
.ggnv_link_key <- function(a, b) paste(sort(c(a, b)), collapse = "|")

# The three-group layout has distinct outward channels for the top-left,
# top-right and bottom pairs. Keep its historical tie-breaking directions.
.ggnv_link_channels <- function(cx, cy) {
  groups <- names(cx)
  if (length(groups) < 2L) return(list())
  triangle <- length(groups) == 3L
  if (triangle) {
    top <- which.max(cy)
    bottom <- setdiff(seq_len(3L), top)
    left <- bottom[which.min(cx[bottom])]
    groups <- groups[c(top, left, setdiff(bottom, left))]
  }
  pairs <- utils::combn(groups, 2L)
  channels <- list()
  center_x <- mean(cx)
  center_y <- mean(cy)
  for (i in seq_len(ncol(pairs))) {
    a <- pairs[1L, i]
    b <- pairs[2L, i]
    mx <- (cx[a] + cx[b]) / 2
    my <- (cy[a] + cy[b]) / 2
    if (triangle) {
      outward <- mx * (cy[a] - cy[b]) + my * (cx[b] - cx[a])
      bend <- if (outward != 0) -sign(outward) else if (i == 1L) -1L else 1L
    } else {
      bend <- sign((center_x - mx) * (cy[b] - cy[a]) - (center_y - my) * (cx[b] - cx[a]))
      if (!is.finite(bend) || bend == 0) bend <- 1L
    }
    channels[[.ggnv_link_key(a, b)]] <- as.integer(bend)
  }
  channels
}

# Build the group envelopes once for both node and module links.
.ggnv_link_circles <- function(graph_info) {
  nodes <- lapply(graph_info, "[[", "ggplot_node_df")
  cx <- vapply(nodes, function(d) mean(d$x), numeric(1))
  cy <- vapply(nodes, function(d) mean(d$y), numeric(1))
  radius <- vapply(names(nodes), function(g) {
    d <- nodes[[g]]
    distance <- sqrt((d$x - cx[g])^2 + (d$y - cy[g])^2)
    max(stats::quantile(distance, 0.98, na.rm = TRUE),
        max(distance, na.rm = TRUE) * 0.98, 1e-6)
  }, numeric(1))
  pad <- max(stats::median(radius, na.rm = TRUE) * 0.06, 1e-6)
  list(x = cx, y = cy, radius2 = (radius + pad)^2, channels = .ggnv_link_channels(cx, cy))
}

# Count a sampled location once even when it falls inside several circles.
# Permit a short stretch of the curve inside each endpoint's own group.
.ggnv_link_hits <- function(x, y, t, circles, a, b) {
  hits <- rep(FALSE, length(t))
  for (g in names(circles$radius2)) {
    inside <- (x - circles$x[[g]])^2 + (y - circles$y[[g]])^2 < circles$radius2[[g]]
    if (identical(g, a)) inside <- inside & (t > 0.26)
    if (identical(g, b)) inside <- inside & (t < 1 - 0.26)
    hits <- hits | inside
  }
  sum(hits)
}

# Search in ascending magnitude, preferred side first. Retain the first
# minimum if every candidate crosses a group.
.ggnv_link_control <- function(start, end, candidates, t, circles, a, b) {
  delta <- end - start
  distance <- sqrt(delta[1]^2 + delta[2]^2)
  if (!is.finite(distance) || distance <= .Machine$double.eps) return(NULL)
  mid <- (start + end) / 2
  normal <- c(-delta[2], delta[1]) / distance
  best_hits <- Inf
  for (k in candidates) {
    control <- mid + normal * (k * distance * 0.42)
    x <- (1 - t)^2 * start[1] + 2 * (1 - t) * t * control[1] + t^2 * end[1]
    y <- (1 - t)^2 * start[2] + 2 * (1 - t) * t * control[2] + t^2 * end[2]
    hits <- .ggnv_link_hits(x, y, t, circles, a, b)
    if (hits < best_hits) {
      best <- control
      best_hits <- hits
    }
    if (!hits) break
  }
  best
}

.ggnv_link_beziers <- function(links, circles, curvature, key) {
  preferred <- circles$channels[[key]]
  sides <- if (is.null(preferred)) c(-1L, 1L) else c(preferred, -preferred)
  magnitudes <- max(abs(curvature), 0.02) *
    c(0.10, 0.14, 0.20, 0.27, 0.36, 0.48, 0.64, 0.84, 1.1, 1.45, 1.9, 2.5, 3.1, 4.0, 5.2, 6.6)
  candidates <- rep(magnitudes, each = 2L) * sides
  t <- seq(0.05, 0.95, length.out = 81L)
  points <- lapply(seq_len(nrow(links)), function(i) {
    start <- c(links$x[i], links$y[i])
    end <- c(links$xend[i], links$yend[i])
    ctrl <- .ggnv_link_control(start, end, candidates, t, circles,
                               as.character(links$group_a[i]), as.character(links$group_b[i]))
    if (is.null(ctrl)) return(NULL)

    # Preserve the original de Casteljau rounding at t = 1. The old
    # t = 0 split left all three finite input points unchanged.
    p1 <- start + (ctrl - start)
    p2 <- ctrl + (end - ctrl)
    finish <- p1 + (p2 - p1)
    data.frame(x = c(start[1], p1[1], finish[1]), y = c(start[2], p1[2], finish[2]),
               .curve_id = i, .pt = 1:3)
  })
  dplyr::bind_rows(points)
}
