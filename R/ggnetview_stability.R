#' Plot a threshold scan or sample resampling analysis
#'
#' @param x A result from [get_network_sensitivity()] or [get_network_stability()].
#' @param metric Choose `"edges"`, `"rank"`, `"nodes"`, `"modules"`,
#'   `"components"` or `"topology"`. A scan plots the chosen value against the cutoff.
#'   For resampling, `"edges"` plots selection frequencies against full-sample
#'   correlations for pairs selected at least once or in the full sample.
#'   Dashed lines mark the correlation cutoffs. `"rank"` shows the median
#'   and central 95 percent range of observed node ranks, conditional on
#'   presence. With `get_network_stability(topology = TRUE)`, `"topology"`
#'   compares each full-sample value to the mean and central percentile
#'   range across valid resamples. Other metrics show counts across draws
#'   with a dashed line at the full-sample count.
#' @param top_n Maximum number of nodes in rank plots. Scans choose nodes
#'   by best rank across cutoffs. Resampling uses the full-sample rank.
#' @param color Main plot colour. Rank trajectories use one colour per node.
#' @param topology For `metric = "topology"`, a character vector of names
#'   from `x$topology$Topology` in display order. The default shows Node, Edge,
#'   Degree, Density, Transitivity_global and Modularity where available.
#'   Each panel has its own vertical scale.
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
                                 top_n = 10, color = "#157D78", topology = NULL) {
  scan <- inherits(x, "ggnetview_sensitivity")
  if (!scan && !inherits(x, "ggnetview_stability")) {
    stop("`x` must come from get_network_sensitivity() or get_network_stability().", call. = FALSE)
  }
  if (identical(metric, "topology")) {
    if (scan || is.null(x$topology)) {
      stop("Run get_network_stability() with `topology = TRUE` first.", call. = FALSE)
    }
    d <- .ggnv_topology_panels(x$topology, topology)
    return(.ggnv_topology_plot(d, d$Target_network, d$mean,
      c("Full sample", "Mean"), paste(d$n_valid, "valid draws"), color,
      sprintf("Bars show the central %g%% of valid draws.", 100 * x$settings$conf.level)))
  }
  if (!is.null(topology)) stop("Use `metric = \"topology\"` to select topology measures.",
                                call. = FALSE)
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

# Keep the same panel ordering and axes in both topology views. Choosing
# measures for display must never change the set of tests used for adjustment.
.ggnv_topology_panels <- function(d, topology) {
  ids <- as.character(d$Topology)
  if (is.null(topology)) {
    usual <- c("Node", "Edge", "Degree", "Density", "Transitivity_global", "Modularity")
    topology <- intersect(usual, ids)
    if (!length(topology)) topology <- utils::head(ids, 6L)
  }
  if (!is.character(topology) || !length(topology) || anyNA(topology) ||
      anyDuplicated(topology) || !all(topology %in% ids)) {
    stop("Choose distinct `topology` names from x$topology$Topology.", call. = FALSE)
  }
  d <- d[match(topology, ids), , drop = FALSE]
  d$Topology <- factor(d$Topology, levels = topology)
  d
}

.ggnv_topology_plot <- function(d, first, second, labels, details, color, caption) {
  d$first <- first
  d$second <- second
  available <- is.finite(first) & is.finite(second)
  strips <- stats::setNames(paste(gsub("_", " ", d$Topology), details, sep = "\n"),
                            as.character(d$Topology))
  p <- ggplot2::ggplot(d) +
    ggplot2::geom_segment(data = d[available, , drop = FALSE],
      ggplot2::aes(x = 1, xend = 2, y = .data$first, yend = .data$second),
      colour = "#AFBFCA", linewidth = 0.8)
  if ("lower" %in% names(d)) {
    ok <- is.finite(d$lower) & is.finite(d$upper)
    p <- p + ggplot2::geom_errorbar(data = d[ok, , drop = FALSE],
      ggplot2::aes(x = 2, ymin = .data$lower, ymax = .data$upper),
      width = 0.12, linewidth = 0.8, colour = color)
  }
  for (i in 1:2) {
    values <- c("first", "second")[i]
    ok <- is.finite(d[[values]])
    p <- p + ggplot2::geom_point(data = d[ok, , drop = FALSE],
      ggplot2::aes(y = .data[[values]]), x = i, shape = 21, colour = "white",
      fill = c("#334F65", color)[i], size = 3.6, stroke = 0.7)
    # Show the values as well as a separate vertical scale for each metric.
    d$label <- ifelse(ok, sprintf("%.4g", d[[values]]), "NA")
    p <- p + ggplot2::geom_text(data = d, ggplot2::aes(label = .data$label),
      x = i, y = -Inf, colour = c("#334F65", color)[i], vjust = -0.12, size = 3.2)
  }
  p + ggplot2::facet_wrap(~Topology, scales = "free_y",
                          labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_x_continuous(breaks = 1:2, labels = labels, limits = c(0.55, 2.45)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.34, 0.12)),
                                breaks = scales::breaks_pretty(n = 3)) +
    ggplot2::labs(x = NULL, y = NULL, caption = caption) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(colour = "#213E4D", face = "bold"),
                   axis.text = ggplot2::element_text(colour = "#324955"))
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
