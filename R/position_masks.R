# Preserve the usual masks on the radial layouts and complete only modules
# that have too few points, no area or too few angular bins for the spline.
.ggnv_complete_mask <- function(df, method, q, expand, bandwidth_scale,
                                n_grid, min_polygon_points) {
  groups <- split(df, df$cluster, drop = TRUE)
  regular <- vapply(groups, function(d) {
    if (nrow(d) < 5L) return(FALSE)
    xy <- cbind(d$x - mean(d$x), d$y - mean(d$y))
    s <- svd(xy, nu = 0L, nv = 0L)$d
    s[2L] > s[1L] * sqrt(.Machine$double.eps)
  }, logical(1))
  d <- df[df$cluster %in% names(groups)[regular], , drop = FALSE]
  mask <- generateMask_ggnetview(d, d$cluster, q, expand, bandwidth_scale,
                                 n_grid, min_polygon_points, method)
  missing <- setdiff(names(groups), as.character(mask$cluster))
  if (!length(missing)) return(mask)

  # Use a local graph scale so a lone point gets a small disk even when
  # the surrounding layout is rescaled for the final drawing device.
  xy <- unique(as.matrix(df[c("x", "y")]))
  width <- .1
  if (nrow(xy) > 1L) {
    spacing <- stats::median(FNN::get.knn(xy, k = 1L)$nn.dist)
    width <- min(.35 * spacing, .04 * max(diff(range(df$x)), diff(range(df$y))))
  }
  extra <- lapply(groups[missing], .ggnv_buffer_mask, width = width, expand = expand)
  .ggnv_bind_masks(mask, extra, method)
}

# A disk swept over the convex hull handles singletons, segments and small
# point clouds alike. For columns, fit a closed cubic spline in arc length.
.ggnv_buffer_mask <- function(d, width, expand, spline = FALSE) {
  theta <- seq(0, 2 * pi, length.out = 49L)[-49L]
  v <- grDevices::chull(d$x, d$y)
  x <- as.vector(outer(d$x[v], width * cos(theta), "+"))
  y <- as.vector(outer(d$y[v], width * sin(theta), "+"))
  h <- grDevices::chull(x, y)
  h <- c(h, h[1L])
  x <- x[h]
  y <- y[h]
  if (spline) {
    t <- c(0, cumsum(sqrt(diff(x)^2 + diff(y)^2)))
    # Keep long straight edges straight between the two rounded caps.
    long <- which(diff(t) > 2 * width)
    knots <- sort(c(t, t[long] + width, t[long + 1L] - width))
    at <- sort(unique(c(t, seq(0, max(t), length.out = 121L))))
    fit <- function(v) {
      z <- stats::approx(t, v, xout = knots)$y
      stats::splinefun(knots, z, method = "periodic")(at)
    }
    x <- fit(x)
    y <- fit(y)
  }
  cx <- mean(range(d$x))
  cy <- mean(range(d$y))
  data.frame(x = cx + (x - cx) * expand, y = cy + (y - cy) * expand,
             cluster = as.character(d$cluster[1L]), polygon_id = 1L)
}

.ggnv_bind_masks <- function(mask, extra, method) {
  if (!length(extra)) return(mask)
  mask$cluster <- as.character(mask$cluster)
  if (method == "mascarade") {
    for (i in seq_along(extra)) {
      extra[[i]]$polygon_id <- max(0L, mask$polygon_id) + i
      extra[[i]]$ring_id <- max(0L, mask$ring_id) + i
    }
  }
  mask <- dplyr::bind_rows(c(list(mask), extra))
  mask$cluster <- factor(mask$cluster, levels = unique(mask$cluster), ordered = TRUE)
  mask
}

# Give each column a transverse direction even after rotation. Only mask
# coordinates enter this frame; the graph and node positions are unchanged.
.ggnv_linear_mask <- function(df, method, q, expand, bandwidth_scale,
                              n_grid, min_polygon_points) {
  groups <- split(seq_len(nrow(df)), df$cluster, drop = TRUE)
  xy <- as.matrix(df[c("x", "y")])
  centres <- t(vapply(groups, function(i) colMeans(xy[i, , drop = FALSE]), numeric(2)))
  delta <- xy - centres[match(as.character(df$cluster), names(groups)), , drop = FALSE]
  if (any(delta != 0)) {
    axis <- svd(delta, nu = 0L, nv = 1L)$v[, 1L]
  } else {
    axis <- c(0, 1)
  }
  basis <- cbind(c(axis[2L], -axis[1L]), axis)
  df[c("x", "y")] <- as.data.frame(xy %*% basis)
  span <- max(diff(range(df$x)), diff(range(df$y)))
  gap <- if (length(groups) > 1L) min(FNN::get.knn(centres, k = 1L)$nn.dist) else span / 3
  width <- if (gap > 0) gap * .12 else max(span * .02, .1)
  pieces <- split(df, df$cluster, drop = TRUE)
  pieces <- lapply(pieces, function(d) {
    # Remove round-off from projection without discarding intentional jitter.
    if (diff(range(d$x)) < width * 1e-9) d$x <- mean(d$x)
    d
  })

  if (method == "mascarade") {
    # Mascarade estimates both bandwidths from the data. Give the lines
    # finite support before fitting all columns on the same density grid.
    columns <- pieces[lengths(groups) > 1L]
    support <- lapply(columns, .ggnv_column_support, width = width)
    mask <- if (length(support)) .mask_mascarade(dplyr::bind_rows(support), expand) else .empty_mask_table()
    missing <- setdiff(names(pieces), as.character(mask$cluster))
    extra <- lapply(pieces[missing], .ggnv_buffer_mask, width = width, expand = expand)
  } else {
    mask <- .empty_mask_table()
    extra <- lapply(pieces, function(d) {
      if (method == "kde") {
        p <- .mask_kde_hdr(d, q, expand, bandwidth_scale, n_grid,
                           min_polygon_points, column_width = width)
        if (!is.null(p)) return(p)
      } else {
        # A column has two populated directions. Use the radius quantile
        # on each half separately, then round the ends of the interval.
        mid <- mean(d$y)
        lo <- stats::quantile(d$y[d$y <= mid + width * 1e-9], 1 - q, names = FALSE)
        hi <- stats::quantile(d$y[d$y >= mid - width * 1e-9], q, names = FALSE)
        d$y <- pmin(hi, pmax(lo, d$y))
      }
      .ggnv_buffer_mask(d, width, expand, spline = method == "spline")
    })
  }
  mask <- .ggnv_bind_masks(mask, extra, method)
  mask[c("x", "y")] <- as.data.frame(as.matrix(mask[c("x", "y")]) %*% t(basis))
  mask
}

.ggnv_column_support <- function(d, width) {
  if (nrow(d) > 1L) {
    d <- d[order(d$y), ]
    n <- min(200L, ceiling(diff(range(d$y)) / (2 * width)))
    if (n > nrow(d)) {
      at <- seq(1, nrow(d), length.out = n)
      d <- data.frame(x = stats::approx(d$x, xout = at)$y,
                      y = stats::approx(d$y, xout = at)$y, cluster = d$cluster[1L])
    }
  }
  theta <- (1:8) * pi / 4
  data.frame(x = as.vector(outer(d$x, width * .8 * cos(theta), "+")),
             y = as.vector(outer(d$y, width * .8 * sin(theta), "+")),
             cluster = as.character(d$cluster[1L]))
}
