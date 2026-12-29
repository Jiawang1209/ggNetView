# The same formatter is used by the module labels and the node legends,
# even when the labels themselves are hidden.
.ggnv_module_formatter <- function(module_label) {
  if (!(is.logical(module_label) || is.character(module_label)) ||
      length(module_label) != 1L || is.na(module_label)) {
    stop("`module_label` must be a single logical or character string.")
  }
  prefix <- if (is.character(module_label)) trimws(module_label) else "Modularity"
  if (identical(prefix, "")) prefix <- "Modularity"
  function(x) {
    x <- as.character(x)
    ifelse(x == "Others", "Others", paste0(prefix, x))
  }
}

.ggnv_module_field <- function(field) {
  is.character(field) && length(field) == 1L && !is.na(field) &&
    tolower(field) %in% c("modularity", "modularity2", "modularity3")
}

# Break the circle at the widest gap, separate neighbouring anchors by at
# least half the average spacing and recenter to remove angular drift.
.ggnv_spread_angles <- function(theta) {
  n <- length(theta)
  if (n < 2L) return(theta)
  idx <- order(theta)
  sorted <- theta[idx]
  gap <- which.max(c(diff(sorted), sorted[1] + 2 * pi - sorted[n]))
  if (gap < n) {
    idx <- idx[c((gap + 1):n, seq_len(gap))]
    sorted <- theta[idx]
    wrapped <- (n - gap + 1):n
    sorted[wrapped] <- sorted[wrapped] + 2 * pi
  }
  min_gap <- 2 * pi / (2 * n)
  spaced <- sorted
  for (i in 2:n) {
    if (spaced[i] - spaced[i - 1] < min_gap) spaced[i] <- spaced[i - 1] + min_gap
  }
  spaced <- spaced + (mean(sorted) - mean(spaced))
  out <- numeric(n)
  out[idx] <- atan2(sin(spaced), cos(spaced))
  out
}

# Compute anchors and panel limits together, without modifying the caller.
.ggnv_label_positions <- function(placed, by, style, padding, wrap, formatter, frame, columns) {
  xr <- range(placed$layout$x, frame$x, columns$x)
  yr <- range(placed$layout$y, frame$y, columns$y)
  dx <- diff(xr) * padding
  pad <- dx * 1.2
  label <- function(x) {
    txt <- as.character(formatter(x))
    if (is.null(wrap)) txt else stringr::str_wrap(txt, width = wrap)
  }
  nodes <- placed$graph_ly_final
  first <- nodes %>%
    dplyr::distinct(.data[[by]], .keep_all = TRUE) %>%
    dplyr::filter(.data[[by]] != "Others")
  follow <- identical(style, "two_column_follow")
  fixed <- identical(style, "two_column")
  if (fixed) {
    mid <- stats::median(placed$layout$x)
    labs <- first %>%
      dplyr::mutate(side = ifelse(x < !!mid, "left", "right")) %>%
      dplyr::group_by(side) %>%
      dplyr::arrange(y, .by_group = TRUE) %>%
      dplyr::mutate(y_rank = dplyr::row_number(), y_target = scales::rescale(y_rank, to = !!yr)) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        x_anchor = dplyr::if_else(side == "left", !!(xr[1] - dx), !!(xr[2] + dx)),
        y_anchor = y_target, nudge_x = x_anchor - x, nudge_y = y_target - y,
        hjust = dplyr::if_else(side == "left", 1, 0), vjust = 0.5,
        .label_text = label(.data[[by]])
      )
    ylim <- yr
  } else {
    # Both radial styles use the same outer ellipse. Only two_column_follow
    # starts the repelled segment at an elbow on the inner ellipse.
    centre <- nodes %>%
      dplyr::filter(.data[[by]] != "Others") %>%
      dplyr::group_by(.data[[by]]) %>%
      dplyr::summarise(mx = mean(x), my = mean(y), .groups = "drop")
    cx <- mean(xr)
    cy <- mean(yr)
    radius <- c(diff(xr), diff(yr)) / 2
    radius[!is.finite(radius) | radius <= 0] <- 1
    outer <- radius * (1 + padding)
    # Geometry constants must not resolve to same-named node attributes.
    labs <- dplyr::left_join(first, centre, by = by)
    labs$theta_actual <- atan2(labs$my - cy, labs$mx - cx)
    labs$theta_target <- .ggnv_spread_angles(labs$theta_actual)
    labs$x_anchor <- cx + outer[1] * cos(labs$theta_target)
    labs$y_anchor <- cy + outer[2] * sin(labs$theta_target)
    if (follow) {
      labs$elbow_x <- cx + radius[1] * cos(labs$theta_actual)
      labs$elbow_y <- cy + radius[2] * sin(labs$theta_actual)
      labs$x <- labs$elbow_x
      labs$y <- labs$elbow_y
    } else {
      labs$x <- labs$mx
      labs$y <- labs$my
    }
    labs <- dplyr::mutate(labs,
      nudge_x = x_anchor - x, nudge_y = y_anchor - y,
      hjust = (1 - cos(theta_target)) / 2, vjust = (1 - sin(theta_target)) / 2,
      .label_text = label(.data[[by]]))
    ylim <- c(cy - outer[2], cy + outer[2])
  }
  if (!is.factor(labs[[by]]) && !is.character(labs[[by]])) {
    labs[[by]] <- factor(as.character(labs[[by]]), levels = .ggnv_class_order(labs[[by]]))
  }
  list(data = labs, follow = follow, force = if (fixed) 0.05 else 0,
       xlim = c(xr[1] - pad, xr[2] + pad), ylim = ylim)
}

.ggnv_add_module_labels <- function(p, positions, by, palette, formatter, size, width, alpha) {
  d <- positions$data
  p <- p + ggnewscale::new_scale_color()
  if (positions$follow) {
    p <- p + ggplot2::geom_segment(
      data = d, mapping = ggplot2::aes(x = mx, y = my, xend = elbow_x, yend = elbow_y,
                                       color = .data[[by]]),
      linewidth = width, alpha = alpha, lineend = "round", show.legend = FALSE
    )
  }
  p + ggrepel::geom_text_repel(
    data = d, mapping = ggplot2::aes(x = x, y = y, label = .label_text, color = .data[[by]]),
    size = size, nudge_x = d$nudge_x, nudge_y = d$nudge_y, hjust = d$hjust, vjust = d$vjust,
    min.segment.length = 0, segment.size = width, segment.alpha = alpha,
    segment.square = FALSE, segment.squareShape = 1, max.overlaps = Inf,
    box.padding = 0.15, point.padding = if (positions$follow) 0 else 0.15,
    force = positions$force, show.legend = FALSE
  ) + .ggnv_discrete_scale("colour", .ggnv_class_order(d[[by]]), palette, labels = formatter)
}

.ggnv_add_module_outline <- function(p, placed, by, levels, layout, parameters,
                                     palette, formatter, labelled, width, linetype, alpha) {
  clusters <- placed$graph_obj %>%
    tidygraph::activate(nodes) %>%
    tidygraph::as_tibble() %>%
    dplyr::pull(dplyr::all_of(by))
  mask <- generateMask_ggnetview(
    dims = placed$layout, clusters = clusters, q = parameters$q,
    expand = parameters$expand, bandwidth_scale = parameters$bandwidth_scale,
    method = parameters$method, layout = layout
  )
  mask$cluster <- factor(mask$cluster, levels = levels, ordered = TRUE)
  classes <- .ggnv_class_order(mask$cluster)
  # Historically the default outline has transparent missing values when
  # outside labels are present. Explicit palettes keep ggplot2's own default.
  outline_scale <- function(aes) {
    if (labelled && is.null(palette)) {
      .ggnv_discrete_scale(aes, classes, palette, labels = formatter, na_value = NA)
    } else {
      .ggnv_discrete_scale(aes, classes, palette, labels = formatter)
    }
  }
  p + ggnewscale::new_scale_fill() + ggnewscale::new_scale_color() +
    ggplot2::geom_polygon(
      data = dplyr::filter(mask, cluster != "Others"), mapping = .ggnv_mask_aes(mask),
      linewidth = width, linetype = linetype, alpha = alpha, show.legend = FALSE
    ) + outline_scale("fill") + outline_scale("colour")
}
