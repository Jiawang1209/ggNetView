#' Plot a threshold scan or sample resampling analysis
#'
#' @param x A result from [get_network_sensitivity()] or [get_network_stability()].
#' @param metric Choose `"edges"`, `"rank"`, `"nodes"`, `"modules"` or
#'   `"components"`. A scan plots the chosen value against the cutoff.
#'   For resampling, `"edges"` plots selection frequencies against full-sample
#'   correlations for pairs selected at least once or in the full sample.
#'   Dashed lines mark the correlation cutoffs. `"rank"` shows the median
#'   and central 95 percent range of observed node ranks, conditional on
#'   presence. Other metrics show counts across draws with a dashed line
#'   at the full-sample count.
#' @param top_n Maximum number of nodes in rank plots. Scans choose nodes
#'   by best rank across cutoffs. Resampling uses the full-sample rank.
#' @param color Main plot colour. Rank trajectories use one colour per node.
#' @returns A ggplot object. Add layers or change the theme with `+`.
#' @md
#' @export
#' @examples
#' data(otu_rare_relative)
#' scan <- get_network_sensitivity(
#'   otu_rare_relative[1:30, ], r.threshold = seq(0.4, 0.8, 0.1), proc = "BH"
#' )
#' ggnetview_stability(scan, metric = "nodes")
ggnetview_stability <- function(x, metric = c("edges", "rank", "nodes", "modules", "components"),
                                 top_n = 10, color = "#157D78") {
  scan <- inherits(x, "ggnetview_sensitivity")
  if (!scan && !inherits(x, "ggnetview_stability")) {
    stop("`x` must come from get_network_sensitivity() or get_network_stability().", call. = FALSE)
  }
  metric <- match.arg(metric)
  if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) ||
      top_n < 1 || top_n != floor(top_n)) {
    stop("`top_n` must be a positive integer.", call. = FALSE)
  }

  whole_breaks <- function(limits) unique(round(pretty(limits)))
  label <- switch(metric, nodes = "Nodes", edges = "Edges", modules = "Modules",
                  components = "Connected components")
  if (metric == "rank") {
    p <- .ggnv_rank_plot(x$node_info, scan, top_n, color)
  } else if (scan) {
    df <- x$summary
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$r.threshold, y = .data[[metric]]))
    if (nrow(df) > 1L) p <- p + ggplot2::geom_line(colour = color, linewidth = 0.9)
    p <- p +
      ggplot2::geom_point(size = 3.5, shape = 21, colour = "white", fill = color) +
      ggplot2::expand_limits(y = 0) +
      ggplot2::labs(x = "Absolute correlation threshold", y = label)
    if (nrow(df) <= 10L) {
      p <- p +
        ggplot2::scale_x_continuous(breaks = df$r.threshold) +
        ggplot2::scale_y_continuous(breaks = whole_breaks,
                                     expand = ggplot2::expansion(mult = c(0.03, 0.14))) +
        ggplot2::geom_text(ggplot2::aes(label = .data[[metric]]), colour = color,
                           vjust = -1, fontface = "bold")
    }
  } else if (metric == "edges") {
    e <- x$edge_info
    e <- e[(e$selected | e$n_selected > 0) & is.finite(e$selection_frequency) &
             is.finite(e$correlation), , drop = FALSE]
    cuts <- unique(c(-1, 1) * x$settings$r.threshold)
    p <- ggplot2::ggplot(e, ggplot2::aes(x = .data$correlation, y = .data$selection_frequency)) +
      ggplot2::geom_vline(xintercept = cuts, linetype = "dashed", colour = "#889BA7") +
      ggplot2::geom_point(colour = color, alpha = 0.55, size = 2.3) +
      ggplot2::scale_y_continuous(limits = c(0, 1), labels = scales::label_percent()) +
      ggplot2::labs(x = "Full-sample correlation", y = "Edge selection frequency")
    if (!nrow(e)) {
      p <- p + ggplot2::annotate("text", x = 0, y = 0.5,
                                 label = "No comparable selected edges")
    }
  } else {
    p <- ggplot2::ggplot(x$summary, ggplot2::aes(x = .data[[metric]])) +
      ggplot2::geom_bar(fill = color, width = 0.8) +
      ggplot2::scale_x_continuous(breaks = whole_breaks) +
      ggplot2::scale_y_continuous(breaks = whole_breaks) +
      ggplot2::geom_vline(xintercept = x$reference[[metric]], linetype = "dashed",
                          colour = "#B04F33", linewidth = 0.8) +
      ggplot2::labs(x = label, y = "Resamples")
  }
  p + ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(axis.line = ggplot2::element_line(colour = "#526878"),
                   axis.text = ggplot2::element_text(colour = "#324955"),
                   axis.title = ggplot2::element_text(colour = "#213E4D"),
                   panel.grid.major.y = ggplot2::element_line(colour = "#E6ECEE", linewidth = 0.35),
                   legend.title = ggplot2::element_blank())
}

.ggnv_rank_plot <- function(nodes, scan, top_n, color) {
  d <- nodes[is.finite(nodes$rank), , drop = FALSE]
  if (!scan) d <- d[is.finite(d$rank_median), , drop = FALSE]
  if (!nrow(d)) stop("No retained nodes have comparable ranks.", call. = FALSE)
  d <- d[order(d$rank, d$name), , drop = FALSE]
  ids <- utils::head(unique(d$name), top_n)
  d <- d[d$name %in% ids, , drop = FALSE]
  d$name <- factor(d$name, levels = ids)

  rank_breaks <- function(limits) sort(unique(pmax(1, round(pretty(limits)))))
  if (scan) {
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$r.threshold, y = .data$rank,
                                         colour = .data$name, group = .data$name))
    # A feature can drop out as the cutoff increases. Draw only nontrivial
    # paths and keep even a single observed rank visible as a point.
    paths <- d[duplicated(d$name) | duplicated(d$name, fromLast = TRUE), , drop = FALSE]
    if (nrow(paths)) p <- p + ggplot2::geom_line(data = paths, linewidth = 0.8)
    return(p + ggplot2::geom_point(size = 2.8) +
             ggplot2::scale_y_reverse(breaks = rank_breaks) +
             ggplot2::scale_colour_manual(values = grDevices::hcl.colors(length(ids), "Dark 3")) +
             ggplot2::labs(x = "Absolute correlation threshold", y = "Degree rank"))
  }

  d$name <- factor(d$name, levels = rev(ids))
  ggplot2::ggplot(d, ggplot2::aes(y = .data$name)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$rank_lower, xend = .data$rank_upper,
                                       yend = .data$name), linewidth = 1.4,
                          colour = color, alpha = 0.45, lineend = "round") +
    ggplot2::geom_point(ggplot2::aes(x = .data$rank_median, shape = "Median"), size = 3,
                         colour = color) +
    ggplot2::geom_point(ggplot2::aes(x = .data$rank, shape = "Full sample"), size = 3.6,
                         colour = "#263F50", stroke = 0.9) +
    ggplot2::scale_x_continuous(breaks = rank_breaks) +
    ggplot2::scale_shape_manual(values = c("Full sample" = 1, "Median" = 16)) +
    ggplot2::labs(x = "Degree rank when present", y = NULL)
}
