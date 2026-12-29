# Widths are fractions of the node union within a graph pair. Order each
# endpoint by its own role, then by the role at the other end.
.ggnv_role_ribbons <- function(d) {
  spans <- function(from, to) {
    idx <- order(from, to)
    hi <- cumsum(d$fraction[idx])[order(idx)]
    data.frame(role = from, lo = hi - d$fraction, hi = hi)
  }
  a <- spans(d$role_a, d$role_b)
  b <- spans(d$role_b, d$role_a)
  bars <- rbind(data.frame(a, x = 0), data.frame(b, x = 1))
  bars$comparison <- d$comparison[1L]
  x <- seq(0, 1, length.out = 41L)
  t <- x^2 * (3 - 2 * x)
  ribbons <- lapply(seq_len(nrow(d)), function(i) {
    low <- (1 - t) * a$lo[i] + t * b$lo[i]
    data.frame(comparison = d$comparison[i], id = i, role = a$role[i],
               x = c(x, rev(x)), y = c(low, rev(low) + d$fraction[i]))
  })
  list(bars = bars, paths = dplyr::bind_rows(ribbons))
}

#' Visualize node role transitions between networks
#'
#' Display counts in transition matrices or draw flows between pairs of graphs.
#' Absent nodes have a distinct label. Each panel compares a pair in the
#' order chosen by [get_node_role_transition()].
#'
#' @param x Result of [get_node_role_transition()].
#' @param type `"heatmap"` shows counts, with original roles in rows and
#'   destination roles in columns. Blank cells indicate zero nodes.
#'   In `"flow"`, ribbon widths are fractions of the pair's node union.
#'   Ribbons use source colours, end bars show the role at each end.
#' @param color High colour for the heatmap.
#' @param role_colors Named colour overrides for the flow plot, or a vector
#'   in legend order. The default uses the Zi-Pi colour scheme when available.
#' @param ncol Optional number of panels per row.
#' @returns A ggplot object.
#' @seealso [ggnetview_zipi()]
#' @md
#' @export
#' @examples
#' data(ppi_example)
#' g <- build_graph_from_df(ppi_example$ppi)
#' r <- get_node_role_transition(list(full = g, subset = igraph::delete_vertices(g, 1)))
#' ggnetview_role_transition(r)
#' ggnetview_role_transition(r, type = "flow")
ggnetview_role_transition <- function(x, type = c("heatmap", "flow"), color = "#146F83",
                                      role_colors = NULL, ncol = NULL) {
  type <- match.arg(type)
  if (!is.list(x) || !is.data.frame(x$counts) || !is.data.frame(x$node_info) ||
      !is.list(x$settings) || !is.data.frame(x$settings$pairs) ||
      !all(c("group_a", "group_b", "role_a", "role_b", "n", "fraction") %in% names(x$counts))) {
    stop("Supply a get_node_role_transition() result.", call. = FALSE)
  }
  d <- x$counts
  if (!nrow(d)) {
    return(ggplot2::ggplot() + ggplot2::theme_void() +
             ggplot2::annotate("text", x = 0, y = 0, label = "No nodes to compare"))
  }
  pairs <- x$settings$pairs
  labels <- make.unique(paste(pairs$group_a, "to", pairs$group_b))
  pairs$comparison <- factor(labels, levels = labels)
  d <- dplyr::left_join(d, pairs, by = c("group_a", "group_b"))

  roles <- unique(x$node_info$role)
  canonical <- c("Peripherals" = "#377eb8", "Connectors" = "#4daf4a",
                 "Module hubs" = "#e41a1c", "Network hubs" = "#ff7f00")
  roles <- union(intersect(names(canonical), roles), roles)
  palette <- stats::setNames(scales::hue_pal()(length(roles)), roles)
  known <- intersect(roles, names(canonical))
  palette[known] <- canonical[known]
  if (anyNA(d$role_a) || anyNA(d$role_b)) {
    roles <- make.unique(c(roles, "Absent"))
    absent <- roles[length(roles)]
    palette[absent] <- "#909EAC"
    d$role_a[is.na(d$role_a)] <- absent
    d$role_b[is.na(d$role_b)] <- absent
  }
  d$role_a <- factor(d$role_a, levels = roles)
  d$role_b <- factor(d$role_b, levels = roles)
  if (type == "heatmap") {
    d$tone <- ifelse(d$n >= max(d$n) * 0.6, "white", "#162F40")
    p <- ggplot2::ggplot(d, ggplot2::aes(.data$role_b, .data$role_a)) +
      ggplot2::geom_tile(ggplot2::aes(fill = .data$n), colour = "white", linewidth = 0.8) +
      ggplot2::geom_text(ggplot2::aes(label = .data$n, colour = .data$tone)) +
      ggplot2::scale_colour_identity() +
      ggplot2::scale_fill_gradient(low = "#EEF6F7", high = color, limits = c(0, max(d$n))) +
      ggplot2::scale_y_discrete(limits = rev(roles)) +
      ggplot2::scale_x_discrete(limits = roles, guide = ggplot2::guide_axis(angle = 35)) +
      ggplot2::labs(x = "Target role", y = "Source role", fill = "Nodes")
  } else {
    flow <- lapply(split(d, d$comparison, drop = TRUE), .ggnv_role_ribbons)
    bars <- dplyr::bind_rows(lapply(flow, "[[", "bars"))
    paths <- dplyr::bind_rows(lapply(flow, "[[", "paths"))
    p <- ggplot2::ggplot() +
      ggplot2::geom_polygon(data = paths, alpha = 0.56,
        mapping = ggplot2::aes(.data$x, .data$y, group = .data$id, fill = .data$role)) +
      ggplot2::geom_rect(data = bars,
        mapping = ggplot2::aes(xmin = .data$x - 0.025, xmax = .data$x + 0.025,
                               ymin = .data$lo, ymax = .data$hi, fill = .data$role)) +
      ggplot2::scale_fill_manual(values = .resolve_zipi_colors(role_colors, palette),
                                 breaks = roles) +
      ggplot2::scale_x_continuous(breaks = 0:1, labels = c("From", "To")) +
      ggplot2::scale_y_continuous(labels = scales::label_percent()) +
      ggplot2::labs(x = NULL, y = "Share of nodes", fill = "Role")
  }
  p + ggplot2::facet_wrap(~ comparison, ncol = ncol, drop = FALSE) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"))
}
