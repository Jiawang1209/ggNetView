# Resolve a single aesthetic consistently across points and edges.
.ggnv_is_mapped <- function(x, data) {
  is.character(x) && length(x) == 1L && !is.na(x) && x %in% names(data)
}

# Explicit palettes use ggplot2's matching and NA defaults. The package
# palette also preserves the special "Others" colour and factor ordering.
.ggnv_discrete_scale <- function(aesthetic, classes, palette, ...) {
  if (is.null(palette)) {
    scale <- if (aesthetic == "fill") scale_fill_ggnetview else scale_color_ggnetview
    scale(classes, ...)
  } else {
    scale <- if (aesthetic == "fill") ggplot2::scale_fill_manual else ggplot2::scale_color_manual
    scale(values = palette, ...)
  }
}

.ggnv_network_circle <- function(nodes, expand, color, fill, alpha, linetype, width) {
  data <- dplyr::mutate(nodes, .group_outer = 1L)
  n <- max(40, min(300, as.integer(round(8 * sqrt(nrow(data))))))
  fill <- if (length(fill)) fill[1L] else NA
  ggforce::geom_mark_circle(
    data = data, mapping = ggplot2::aes(x = x, y = y, group = .group_outer),
    fill = fill, alpha = if (is.na(fill)) 1 else alpha,
    color = color, linetype = linetype, linewidth = width,
    n = n, expand = grid::unit(expand, "mm")
  )
}

.ggnv_add_edges <- function(p, edge_df, show_edges, edge_color, edge_color_values,
                            edge_width, edge_width_range, edge_linetype, edge_alpha,
                            edge_curve, edge_curvature) {
  edge_color_mapped    <- .ggnv_is_mapped(edge_color, edge_df)
  edge_width_mapped    <- .ggnv_is_mapped(edge_width, edge_df)
  edge_linetype_mapped <- .ggnv_is_mapped(edge_linetype, edge_df)

  if (is.character(edge_color) && length(edge_color) != 1L) {
    stop("`edge_color` must be a single colour or a single edge column name.")
  }
  if (is.character(edge_width) && !edge_width_mapped) {
    stop("`edge_width` must be a single number or the name of a numeric edge column.")
  }
  if (edge_width_mapped && !is.numeric(edge_df[[edge_width]])) {
    stop("`edge_width = \"", edge_width, "\"` must refer to a numeric edge column.")
  }

  if (!isTRUE(show_edges) || !nrow(edge_df)) return(p)
  edge_aes <- list(x = quote(from_x), xend = quote(to_x),
                   y = quote(from_y), yend = quote(to_y))
  edge_params <- list(data = edge_df, alpha = edge_alpha)

  # colour
  edge_color_scale <- NULL
  if (edge_color_mapped) {
    edge_aes$colour <- rlang::sym(edge_color)
    edge_vals <- edge_df[[edge_color]]
    if (is.numeric(edge_vals)) {
      edge_color_scale <- ggplot2::scale_color_gradient(
        low = "#4393c3", high = "#d6604d", name = edge_color)
    } else if (!is.null(edge_color_values)) {
      edge_color_scale <- ggplot2::scale_color_manual(
        values = edge_color_values, name = edge_color)
    } else if (identical(edge_color, "corr_direction")) {
      edge_color_scale <- ggplot2::scale_color_manual(
        values = c("Positive" = "#d6604d", "Negative" = "#4393c3"),
        name = edge_color)
    } else {
      edge_color_scale <- scale_color_ggnetview(
        .ggnv_class_order(edge_vals), name = edge_color)
    }
  } else {
    edge_params$colour <- edge_color
  }

  # width
  edge_width_scale <- NULL
  if (edge_width_mapped) {
    edge_aes$linewidth <- rlang::sym(edge_width)
    edge_width_scale <- ggplot2::scale_linewidth(
      range = edge_width_range, name = edge_width,
      guide = ggplot2::guide_legend(ncol = 1, order = 5))
  } else {
    edge_params$linewidth <- edge_width
  }

  # linetype
  edge_linetype_scale <- NULL
  if (edge_linetype_mapped) {
    edge_aes$linetype <- if (is.numeric(edge_df[[edge_linetype]])) {
      call("factor", rlang::sym(edge_linetype))
    } else rlang::sym(edge_linetype)
    edge_linetype_scale <- ggplot2::scale_linetype(
      name = edge_linetype,
      guide = ggplot2::guide_legend(ncol = 1, order = 6))
  } else if (!is.null(edge_linetype)) {
    edge_params$linetype <- edge_linetype
  }

  edge_geom <- if (isTRUE(edge_curve)) ggplot2::geom_curve else ggplot2::geom_segment
  if (isTRUE(edge_curve)) edge_params$curvature <- edge_curvature

  edge_layer <- do.call(edge_geom,
                        c(list(mapping = ggplot2::aes(!!!edge_aes)), edge_params))

  p <- p +
    edge_layer +
    edge_color_scale +
    edge_width_scale +
    edge_linetype_scale +
    theme_ggnetview()
  # Edge colour and node colour are independent scales.
  if (edge_color_mapped) {
    p <- p + ggnewscale::new_scale_color()
  }
  p
}

# Return the trained reference limits and resolved fill palette alongside
# the plot so overlays use the same classes, even for subsets of a reference.
.ggnv_add_nodes <- function(p, node_df, positions, reference, formatter, coord,
                            node_fill, node_fill_values, node_color, node_color_values,
                            node_size, node_size_range, node_shape, node_alpha, node_stroke) {
  legend_labels <- function(field) {
    if (.ggnv_module_field(field)) formatter else as.character
  }
  node_fill_mapped  <- .ggnv_is_mapped(node_fill, node_df)
  node_color_mapped <- .ggnv_is_mapped(node_color, node_df)
  node_shape_mapped <- .ggnv_is_mapped(node_shape, node_df)
  node_size_mapped  <- .ggnv_is_mapped(node_size, node_df)

  if (is.character(node_shape) && !node_shape_mapped) {
    stop("`node_shape` must be a shape code or the name of a node column.")
  }
  if (is.character(node_size) && !node_size_mapped) {
    stop("`node_size` must be a single number or the name of a numeric node column.")
  }
  if (node_size_mapped && !is.numeric(node_df[[node_size]])) {
    stop("`node_size = \"", node_size, "\"` must refer to a numeric node column.")
  }
  if (is.character(node_fill) && length(node_fill) != 1L) {
    stop("`node_fill` must be a single colour or a single node column name.")
  }
  if (!is.null(node_color) && is.character(node_color) && length(node_color) != 1L) {
    stop("`node_color` must be NULL, a single colour or a single node column name.")
  }

  # Shapes 0-20 have no fill slot: route the fill mapping to `colour`.
  shape_has_fill <- node_shape_mapped || (is.numeric(node_shape) && all(node_shape %in% 21:25))
  fill_aes <- "fill"
  if (!shape_has_fill && node_fill_mapped) {
    if (node_color_mapped) {
      warning("`node_shape = ", node_shape, "` has no fill slot; `node_fill = \"",
              node_fill, "\"` is ignored because `node_color` is also mapped. ",
              "Use a fillable shape (21-25) to map both.", call. = FALSE)
      node_fill_mapped <- FALSE
    } else {
      fill_aes <- "colour"
      if (!is.null(node_color)) node_color <- NULL   # mapping wins over constant
    }
  }

  merge_point_legends <- node_shape_mapped && node_fill_mapped &&
    identical(node_shape, node_fill)
  same_fill_color_mapping <- node_color_mapped && node_fill_mapped &&
    identical(node_color, node_fill)

  # -- fill scale (or colour scale when routed) --
  fill_scale_points <- NULL
  if (node_fill_mapped) {
    fill_vals <- positions[[node_fill]]
    if (is.numeric(fill_vals)) {
      fill_scale_points <- if (fill_aes == "fill") {
        ggplot2::scale_fill_gradient(low = "#4393c3", high = "#d6604d", name = node_fill)
      } else {
        ggplot2::scale_color_gradient(low = "#4393c3", high = "#d6604d", name = node_fill)
      }
    } else {
      fill_classes <- .ggnv_class_order(fill_vals)
      if (!is.null(reference) && is.null(node_fill_values)) {
        # Keep category colours stable even when the first group is absent.
        base_classes <- if (identical(node_fill, reference$fill_field)) {
          reference$fill_classes
        } else .ggnv_class_order(reference$points[[node_fill]])
        fill_classes <- union(base_classes, fill_classes)
        node_fill_values <- get_palette(fill_classes)
        reference$fill_field <- node_fill
        reference$fill_classes <- fill_classes
      }
      fill_scale_points <- .ggnv_discrete_scale(
        fill_aes, fill_classes, node_fill_values, breaks = fill_classes,
        labels = legend_labels(node_fill), guide = ggplot2::guide_legend(ncol = 1, order = 1)
      )
    }
  }

  # -- colour scale (node border) --
  color_scale_points <- NULL
  if (node_color_mapped) {
    color_values <- node_df[[node_color]]
    if (is.numeric(color_values)) {
      color_scale_points <- ggplot2::scale_color_gradient(
        low = "#4393c3",
        high = "#d6604d",
        name = node_color,
        guide = if (same_fill_color_mapping) "none" else "legend"
      )
    } else {
      color_scale_points <- .ggnv_discrete_scale(
        "colour", .ggnv_class_order(color_values), node_color_values,
        labels = legend_labels(node_color),
        guide = if (same_fill_color_mapping) "none" else ggplot2::guide_legend(ncol = 1, order = 2)
      )
    }
  }

  # -- shape scale --
  shape_scale_points <- NULL
  if (node_shape_mapped) {
    shape_classes <- .ggnv_class_order(positions[[node_shape]])
    shape_values <- rep(21:25, length.out = length(shape_classes))
    shape_scale_points <- ggplot2::scale_shape_manual(
      values = shape_values,
      breaks = shape_classes,
      labels = legend_labels(node_shape),
      guide = ggplot2::guide_legend(ncol = 1, order = if (merge_point_legends) 1 else 2)
    )
  }

  # -- size scale --
  size_scale_points <- NULL
  if (node_size_mapped) {
    size_scale_points <- ggplot2::scale_size(
      range = node_size_range, name = node_size,
      guide = ggplot2::guide_legend(ncol = 1, order = 3))
    if (!is.null(reference)) {
      limits <- .ggnv_reference_size(reference, node_size, node_df[[node_size]])
      if (!is.null(limits)) {
        size_scale_points$limits <- limits
        size_scale_points$oob <- scales::squish
      }
      reference$size_limits <- limits
    }
  }

  # -- legend key overrides --
  legend_shape <- if (node_shape_mapped) 21 else node_shape[1L]
  size_guide_points <- NULL
  if (node_size_mapped && isTRUE(node_stroke == 0)) {
    size_guide_points <- ggplot2::guides(
      size = ggplot2::guide_legend(
        ncol = 1,
        order = 3,
        override.aes = list(
          shape = legend_shape,
          fill = "grey70",
          colour = "grey70",
          stroke = 0.3
        )
      )
    )
  }
  fill_guide_points <- NULL
  if (node_fill_mapped && fill_aes == "fill" && !node_color_mapped && !merge_point_legends) {
    fill_guide_points <- ggplot2::guides(
      fill = ggplot2::guide_legend(
        ncol = 1,
        order = 1,
        override.aes = list(
          shape = legend_shape,
          colour = if (!is.null(node_color)) node_color else "grey40",
          stroke = node_stroke
        )
      )
    )
  }

  # -- point layer --
  pt_aes <- list(x = quote(x), y = quote(y))
  if (node_size_mapped)  pt_aes$size  <- rlang::sym(node_size)
  if (node_fill_mapped)  pt_aes[[fill_aes]] <- rlang::sym(node_fill)
  if (node_shape_mapped) pt_aes$shape <- if (is.numeric(node_df[[node_shape]])) {
    call("factor", rlang::sym(node_shape))
  } else rlang::sym(node_shape)
  if (node_color_mapped) pt_aes$colour <- rlang::sym(node_color)

  pt_params <- list(data = node_df, alpha = node_alpha, stroke = node_stroke)
  if (!node_shape_mapped) pt_params$shape <- node_shape
  if (!node_size_mapped)  pt_params$size  <- node_size
  if (!node_fill_mapped && !is.null(node_fill) && shape_has_fill) pt_params$fill <- node_fill
  if (!node_fill_mapped && !is.null(node_fill) && !shape_has_fill && is.null(node_color)) {
    pt_params$colour <- node_fill
  }
  if (!node_color_mapped && !is.null(node_color)) pt_params$colour <- node_color

  point_layer <- do.call(ggplot2::geom_point,
                         c(list(mapping = ggplot2::aes(!!!pt_aes)), pt_params))


  p <- p + point_layer + size_scale_points + coord + theme_ggnetview() +
    fill_scale_points + color_scale_points + shape_scale_points +
    size_guide_points + fill_guide_points
  list(plot = p, reference = reference, fill_mapped = node_fill_mapped, fill_values = node_fill_values)
}
