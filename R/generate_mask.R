#' Generate module outline polygons
#'
#' Produces one or more closed polygons per cluster that visually enclose the
#' cluster's points. Three methods are available:
#'
#' - `"spline"` (default) draws a polar-quantile outline. Points are binned by angle
#'   around the cluster centroid, the `q` quantile of the radius is taken in
#'   each bin, and the radii are joined by a periodic `smooth.spline()` fit.
#'   Gives one rounded blob per cluster (the pre-0.2.1 behaviour).
#' - `"kde"`: 2D kernel density estimation followed by a
#'   Highest-Density-Region (HDR) contour drawn at the density level whose
#'   iso-density region contains a fraction `q` of the cluster's probability
#'   mass. Small clusters (n < 10) fall back to a convex hull, since KDE
#'   bandwidth selection is unreliable for very few points.
#' - `"mascarade"` uses `mascarade::generateMask()` to compute
#'   the boundaries of all eligible modules on a common density grid.
#'
#' @param layout Optional layout name for collinear module boundaries.
#' @param method `"spline"` (default), `"kde"` or `"mascarade"`.
#' @param dims data.frame / tibble with numeric columns `x` and `y`
#'        (node coordinates).
#' @param clusters Vector (same length as `nrow(dims)`) giving the cluster /
#'        module id for each node.
#' @param q Per-angle radius quantile for `"spline"` or HDR coverage for
#'        `"kde"`. Ignored by `"mascarade"`.
#' @param expand Multiplicative scaling applied to each polygon from its own
#'        centroid. Same semantic as the previous polar `expand_outer`.
#' @param bandwidth_scale (`"kde"` only) Multiplier on the robust
#'        normal-reference KDE bandwidth. > 1 produces smoother / wider contours, < 1 produces
#'        tighter / more wiggly ones.
#' @param n_grid (`"kde"` only) Resolution of the KDE grid along each axis. 100 is usually
#'        sufficient; raise for finer contours, lower for speed.
#' @param min_polygon_points Minimum number of points a contour piece must
#'        have to be kept. Used to drop degenerate tiny artifacts.
#'
#' @return A data.frame with columns `x`, `y`, `cluster`, `polygon_id`.
#'         Disconnected components have separate polygon IDs. Mascarade
#'         polygons also have a `ring_id` for the exterior and any holes.
#'
#' @noRd
generateMask_ggnetview <- function(dims,
                                   clusters,
                                   q = 0.88,
                                   expand = 1.02,
                                   bandwidth_scale = 1.0,
                                   n_grid = 100L,
                                   min_polygon_points = 4L,
                                   method = c("spline", "kde", "mascarade"),
                                   layout = NULL) {

  method <- match.arg(method)

  if (is.null(dims) || nrow(dims) == 0L) {
    return(.empty_mask_table())
  }

  dims <- as.data.frame(dims)

  if (!all(c("x", "y") %in% colnames(dims))) {
    stop("`dims` must contain numeric columns `x` and `y`.")
  }

  if (length(clusters) != nrow(dims)) {
    stop("`clusters` must have the same length as the number of rows in `dims`.")
  }

  df <- dims
  df$cluster <- clusters

  if (isTRUE(layout %in% .ggnv_position_layouts)) {
    keep <- is.finite(df$x) & is.finite(df$y) & !is.na(clusters) & clusters != "Others"
    df <- df[keep, c("x", "y", "cluster"), drop = FALSE]
    if (!nrow(df)) return(.empty_mask_table())
    df$cluster <- as.character(df$cluster)
    if (identical(layout, "multipartite_linear")) {
      return(.ggnv_linear_mask(df, method, q, expand, bandwidth_scale,
                               n_grid, min_polygon_points))
    }
    # Keep the existing contours for well-defined two-dimensional modules.
    # A small or collinear module should still have a visible boundary.
    return(.ggnv_complete_mask(df, method, q, expand, bandwidth_scale,
                               n_grid, min_polygon_points))
  }

  if (method == "mascarade") {
    return(.mask_mascarade(df, expand))
  }

  polys <- lapply(split(df, df$cluster), function(d) {
    d <- stats::na.omit(d[, c("x", "y", "cluster")])
    n <- nrow(d)

    # Too small to draw anything meaningful
    if (n < 5L) return(NULL)

    if (method == "spline") {
      return(.mask_polar_spline(d, q = q, expand = expand))
    }

    # For small modules, KDE bandwidth would be unreliable -> convex-hull fallback
    if (n < 10L) {
      return(.mask_convex_hull(d, expand))
    }

    # Try KDE/HDR; fall back to convex hull on any failure (e.g. colinear points)
    res <- tryCatch(
      .mask_kde_hdr(
        d,
        q                  = q,
        expand             = expand,
        bandwidth_scale    = bandwidth_scale,
        n_grid             = n_grid,
        min_polygon_points = min_polygon_points
      ),
      error = function(e) NULL
    )

    if (is.null(res) || nrow(res) < 4L) {
      res <- .mask_convex_hull(d, expand)
    }

    res
  })

  polys <- polys[!vapply(polys, is.null, logical(1))]

  if (length(polys) == 0L) {
    return(.empty_mask_table())
  }

  mask <- do.call(rbind, polys)
  mask$cluster <- factor(mask$cluster,
                         levels = unique(mask$cluster),
                         ordered = TRUE)
  rownames(mask) <- NULL
  mask
}


# Mascarade resolves competing densities jointly. Splitting by module before
# this call would allow neighbouring modules to cover each other.
.mask_mascarade <- function(df, expand) {
  df$cluster <- as.character(df$cluster)
  keep <- is.finite(df$x) & is.finite(df$y) & !is.na(df$cluster) & df$cluster != "Others"
  df <- df[keep, c("x", "y", "cluster"), drop = FALSE]
  counts <- table(df$cluster)
  df <- df[df$cluster %in% names(counts[counts >= 5L]), , drop = FALSE]
  if (!nrow(df)) return(.empty_mask_table())

  # A flat layout has no area on which to build the density grid.
  spans <- c(diff(range(df$x)), diff(range(df$y)))
  if (min(spans) <= max(spans) * sqrt(.Machine$double.eps)) return(.empty_mask_table())

  modules <- unique(df$cluster)
  empty <- character()
  borders <- tryCatch(
    withCallingHandlers(
      mascarade::generateMask(dims = as.matrix(df[c("x", "y")]), clusters = df$cluster),
      warning = function(w) {
        # Sparse modules can lose every density component. Supply a hull
        # for these below, leaving unrelated warnings visible.
        prefix <- "Mask is empty for cluster "
        if (startsWith(conditionMessage(w), prefix)) {
          empty <<- c(empty, substring(conditionMessage(w), nchar(prefix) + 1L))
          invokeRestart("muffleWarning")
        }
      }
    ),
    error = function(e) {
      # generateMask may try to rename x/y in a table with no columns.
      if (all(modules %in% empty)) return(NULL)
      stop(e)
    }
  )

  mask <- .empty_mask_table()
  mask$ring_id <- integer()
  if (NROW(borders)) {
    mask <- data.frame(x = borders$x, y = borders$y, cluster = borders$cluster,
                       polygon_id = match(borders$part, unique(borders$part)),
                       ring_id = match(borders$group, unique(borders$group)))
    # ggNetView's expand is a multiplier. Mascarade's own expand is a
    # dilation distance. Scale each part and all of its holes together.
    if (expand != 1) {
      for (axis in c("x", "y")) {
        center <- stats::ave(mask[[axis]], mask$polygon_id)
        mask[[axis]] <- center + (mask[[axis]] - center) * expand
      }
    }
  }

  for (id in setdiff(modules, mask$cluster)) {
    hull <- .mask_convex_hull(df[df$cluster == id, ], expand)
    if (nrow(hull) < 4L) next
    hull$polygon_id <- max(0L, mask$polygon_id) + 1L
    hull$ring_id <- max(0L, mask$ring_id) + 1L
    mask <- rbind(mask, hull)
  }
  if (!nrow(mask)) return(.empty_mask_table())
  mask$cluster <- factor(mask$cluster, levels = unique(mask$cluster), ordered = TRUE)
  mask
}


# Separate polygons are distinct groups. A hole is a subgroup of its polygon.
.ggnv_mask_aes <- function(mask, colour = TRUE) {
  mapping <- ggplot2::aes(x = x, y = y, group = interaction(cluster, polygon_id),
                          fill = cluster, colour = cluster)
  if (!colour) mapping$colour <- NULL
  if ("ring_id" %in% names(mask)) mapping$subgroup <- rlang::sym("ring_id")
  mapping
}


#' Empty mask table with the expected column structure.
#' @noRd
.empty_mask_table <- function() {
  data.frame(
    x          = numeric(0),
    y          = numeric(0),
    cluster    = factor(),
    polygon_id = integer(0)
  )
}


#' KDE + HDR contour for a single cluster.
#' @noRd
.mask_kde_hdr <- function(d,
                          q,
                          expand,
                          bandwidth_scale,
                          n_grid,
                          min_polygon_points,
                          column_width = NULL) {

  # Robust normal-reference bandwidth with safety floor
  hx <- .robust_bw(d$x) * bandwidth_scale
  hy <- .robust_bw(d$y) * bandwidth_scale
  if (hx <= 0 || !is.finite(hx)) hx <- diff(range(c(d$x, d$y))) * 0.05
  if (hy <= 0 || !is.finite(hy)) hy <- diff(range(c(d$x, d$y))) * 0.05
  # final safety: if all points coincide, give a tiny non-zero bandwidth so
  # kde2d does not crash; the convex-hull fallback below will catch the result.
  if (hx <= 0 || !is.finite(hx)) hx <- 1e-3
  if (hy <= 0 || !is.finite(hy)) hy <- 1e-3

  # Pad the grid limits so the contour is not clipped at the bounding box
  pad_x <- max(hx * 4, diff(range(d$x)) * 0.2)
  pad_y <- max(hy * 4, diff(range(d$y)) * 0.2)
  if (!is.null(column_width)) {
    # MASS::kde2d divides h by four. Keep finite transverse support even
    # for zero variance, and resolve the spacing between successive nodes.
    pitch <- diff(range(d$y)) / nrow(d)
    if (diff(range(d$x)) == 0) hx <- 0
    hx <- max(hx, column_width * 1.2 * bandwidth_scale)
    hy <- min(max(hy, max(pitch, column_width * 1.2) * bandwidth_scale),
              2 * column_width * bandwidth_scale)
    pad_x <- 1.25 * hx
    pad_y <- 1.25 * hy
  }
  lims <- c(
    min(d$x) - pad_x, max(d$x) + pad_x,
    min(d$y) - pad_y, max(d$y) + pad_y
  )

  k <- MASS::kde2d(d$x, d$y, h = c(hx, hy), n = n_grid, lims = lims)

  if (is.null(column_width)) {
    # Empirical HDR threshold based on density at the data points.
    z_at_data <- .bilinear_interp(k$x, k$y, k$z, d$x, d$y)
    threshold <- stats::quantile(z_at_data, probs = 1 - q, names = FALSE, na.rm = TRUE)
  } else {
    # Equally spaced points on a line can all have the same density.
    # Integrate the fitted surface instead, cutting between grid values.
    z <- sort(as.vector(k$z), decreasing = TRUE)
    i <- findInterval(q * sum(z), cumsum(z), all.inside = TRUE)
    # A contour exactly through tied grid vertices can split into open arcs.
    threshold <- min(mean(z[c(i, i + 1L)]), z[i] * (1 - sqrt(.Machine$double.eps)))
  }

  # If every data point evaluated to NA/NaN density (e.g. degenerate KDE), the
  # quantile is NA and `contourLines(level = NA)` would crash. Fall back to the
  # convex-hull path by returning NULL up the call chain.
  if (!is.finite(threshold)) return(NULL)

  contours <- grDevices::contourLines(k$x, k$y, k$z, levels = threshold)
  if (length(contours) == 0L) return(NULL)

  polys <- list()
  pid <- 1L
  for (i in seq_along(contours)) {
    ci <- contours[[i]]
    if (length(ci$x) < min_polygon_points) next   # drop tiny artifacts

    px <- ci$x
    py <- ci$y

    # Close polygon if not already
    if (px[1] != px[length(px)] || py[1] != py[length(py)]) {
      px <- c(px, px[1])
      py <- c(py, py[1])
    }

    # expand: scale each polygon outward from its own centroid
    if (expand != 1.0) {
      cx <- mean(px)
      cy <- mean(py)
      px <- cx + (px - cx) * expand
      py <- cy + (py - cy) * expand
    }

    polys[[length(polys) + 1L]] <- data.frame(
      x          = px,
      y          = py,
      cluster    = d$cluster[1],
      polygon_id = pid
    )
    pid <- pid + 1L
  }

  if (length(polys) == 0L) return(NULL)
  do.call(rbind, polys)
}


#' Polar-quantile + smooth-spline outline for a single cluster.
#'
#' Restored from ggNetView <= 0.2.0: bin points by angle around the centroid,
#' take the `q` quantile of the radius per bin, then fit a smoothing spline to
#' radius-vs-angle and trace it back to x/y. Returns NULL when fewer than 8
#' angular bins are occupied.
#' @noRd
.mask_polar_spline <- function(d, q, expand) {
  cx <- mean(d$x)
  cy <- mean(d$y)
  dx <- d$x - cx
  dy <- d$y - cy
  theta <- atan2(dy, dx)                 # [-pi, pi]
  r <- sqrt(dx^2 + dy^2)

  theta[theta < 0] <- theta[theta < 0] + 2 * pi

  n_bins <- max(36L, ceiling(sqrt(nrow(d)) * 6L))
  breaks <- seq(0, 2 * pi, length.out = n_bins + 1L)
  bin_id <- cut(theta, breaks = breaks, include.lowest = TRUE, labels = FALSE)

  theta_bin <- tapply(theta, bin_id, function(x) (min(x) + max(x)) / 2)
  r_bin <- tapply(r, bin_id, function(x) {
    stats::quantile(x, probs = q, names = FALSE, type = 7)
  })

  keep <- !(is.na(theta_bin) | is.na(r_bin))
  theta_bin <- as.numeric(theta_bin[keep])
  r_bin <- as.numeric(r_bin[keep])

  if (length(theta_bin) < 8L) return(NULL)

  ord <- order(theta_bin)
  theta_bin <- theta_bin[ord]
  r_bin <- r_bin[ord]

  theta_ext <- c(theta_bin, theta_bin[1] + 2 * pi)
  r_ext <- c(r_bin, r_bin[1])

  n_grid <- max(120L, length(theta_ext) * 5L)
  theta_grid <- seq(from = theta_ext[1], to = theta_ext[length(theta_ext)],
                    length.out = n_grid)
  spline_fit <- stats::smooth.spline(theta_ext, r_ext, spar = 0.5)
  r_smooth <- stats::predict(spline_fit, theta_grid)$y

  r_smooth <- pmax(r_smooth, 0) * expand

  hx <- cx + r_smooth * cos(theta_grid)
  hy <- cy + r_smooth * sin(theta_grid)

  data.frame(
    x          = c(hx, hx[1]),
    y          = c(hy, hy[1]),
    cluster    = d$cluster[1],
    polygon_id = 1L
  )
}


#' Convex-hull fallback (for small / degenerate clusters).
#' @noRd
.mask_convex_hull <- function(d, expand) {
  hi <- grDevices::chull(d$x, d$y)
  hx <- d$x[hi]
  hy <- d$y[hi]

  # Close hull
  hx <- c(hx, hx[1])
  hy <- c(hy, hy[1])

  if (expand != 1.0) {
    cx <- mean(hx)
    cy <- mean(hy)
    hx <- cx + (hx - cx) * expand
    hy <- cy + (hy - cy) * expand
  }

  data.frame(
    x          = hx,
    y          = hy,
    cluster    = d$cluster[1],
    polygon_id = 1L
  )
}


#' Robust normal-reference bandwidth (similar to `MASS::bandwidth.nrd`) with
#' safety floors so it never returns 0 / NA on small or degenerate input.
#' @noRd
.robust_bw <- function(x) {
  n <- length(x)
  if (n < 2L) return(0)
  iqr_term <- stats::IQR(x) / 1.34
  sd_term  <- stats::sd(x)
  scale <- if (is.finite(iqr_term) && iqr_term > 0) {
    min(iqr_term, sd_term)
  } else {
    sd_term
  }
  bw <- 1.06 * scale * n ^ (-1 / 5)
  if (!is.finite(bw) || bw <= 0) bw <- diff(range(x, finite = TRUE)) * 0.1
  if (!is.finite(bw) || bw <= 0) bw <- 1e-3
  bw
}


#' Bilinear interpolation of a 2D grid (xg x yg, values zg) at scattered
#' query points (x, y). Used to evaluate KDE density at the data points
#' themselves when computing the HDR threshold.
#' @noRd
.bilinear_interp <- function(xg, yg, zg, x, y) {
  nx <- length(xg)
  ny <- length(yg)

  ix <- findInterval(x, xg, all.inside = TRUE)
  iy <- findInterval(y, yg, all.inside = TRUE)
  ix <- pmax(1L, pmin(nx - 1L, ix))
  iy <- pmax(1L, pmin(ny - 1L, iy))

  tx <- (x - xg[ix]) / (xg[ix + 1L] - xg[ix])
  ty <- (y - yg[iy]) / (yg[iy + 1L] - yg[iy])

  z00 <- zg[cbind(ix,       iy)]
  z10 <- zg[cbind(ix + 1L,  iy)]
  z01 <- zg[cbind(ix,       iy + 1L)]
  z11 <- zg[cbind(ix + 1L,  iy + 1L)]

  z00 * (1 - tx) * (1 - ty) +
    z10 *      tx  * (1 - ty) +
    z01 * (1 - tx) *      ty  +
    z11 *      tx  *      ty
}
