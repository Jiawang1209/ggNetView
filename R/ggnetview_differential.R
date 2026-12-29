#' Plot differences in correlations or network topology between two groups
#'
#' Inspect all estimable pairs in a scatter plot, view bootstrap intervals
#' for the largest changes, or draw a network with [ggNetView()].
#'
#' @param x The result of [get_differential_network()] or
#'   [get_differential_topology()]. For topology results, omit edge options
#'   and choose measures with `topology`. Panel headers show the permutation
#'   P value after the original adjustment and the number of valid permutations.
#' @param type `"scatter"` compares group correlations. Points above the
#'   diagonal have a larger correlation in the second group. A black ring
#'   marks pairs passing the adjusted P value threshold. `"interval"` requires
#'   bootstrap replicates. `"network"` maps the sign of the difference
#'   to edge colour and its magnitude to line width.
#' @param top_n Positive integer. Order pairs by absolute change. In a scatter
#'   plot label this many pairs (default none). In the other views show
#'   this many edges (default 12 for intervals and all for networks).
#' @param significant_only Restrict to pairs passing the adjusted P value
#'   threshold. Defaults to `TRUE` for networks and `FALSE` otherwise.
#'   Use `FALSE` for an exploratory network of nonzero changes. Changing
#'   this display option never alters the tested family or its P values.
#' @param layout Layout for the network view, as in [ggNetView()]. Defaults
#'   to `"circle"` unless `layout_reference` supplies fixed coordinates.
#' @param ... Additional [ggNetView()] arguments for `type = "network"`,
#'   e.g. `node_label = "ALL"` or `edge_alpha = 0.6`.
#' @param topology Character vector of names from `x$topology$Topology`
#'   in display order, as in [ggnetview_stability()]. Each panel has its
#'   own vertical scale. Selection leaves the original P values unchanged.
#' @returns A ggplot. With `type = "network", return_layout = TRUE` the
#'   result follows the [ggNetView()] return convention.
#' @md
#' @export
#' @examples
#' data(otu_rare_relative)
#' data(otu_sample)
#' d <- get_differential_network(
#'   otu_rare_relative[1:8, ], otu_sample, groups = c("WT", "KO"),
#'   cor.method = "spearman", permutations = 99, bootstrap = 99
#' )
#' ggnetview_differential(d, type = "interval", top_n = 5)
#' ggnetview_differential(d, type = "network", significant_only = FALSE,
#'                        top_n = 8, node_label = "ALL")
ggnetview_differential <- function(
    x, type = c("scatter", "interval", "network"), top_n = NULL,
    significant_only = NULL, layout = NULL, ..., topology = NULL) {
  if (inherits(x, "ggnetview_differential_topology")) {
    if (!missing(type) || !is.null(top_n) || !is.null(significant_only) ||
        !is.null(layout) || ...length()) {
      stop("Topology comparisons take `x` and `topology` only. Omit edge plotting options.",
           call. = FALSE)
    }
    d <- .ggnv_topology_panels(x$topology, topology)
    proc <- x$settings$topology.proc
    label <- if (proc == "none") "Raw P" else paste(proc, "P")
    p <- ifelse(is.finite(d$p_adjusted), sprintf("%.3g", d$p_adjusted), "NA")
    details <- paste0(label, " = ", p, "   (n = ", d$valid_permutations, ")")
    return(.ggnv_topology_plot(d, d$group1, d$group2, x$groups, details, "#CA5430",
                               "n counts valid permutations. Each panel has its own scale."))
  }
  if (!is.null(topology)) {
    stop("Use `topology` with a get_differential_topology() result.", call. = FALSE)
  }
  type <- match.arg(type)
  if (!is.list(x) || !inherits(x$graph, "tbl_graph") ||
      !is.data.frame(x$edge_info) || length(x$groups) != 2L ||
      !all(c("r1", "r2", "delta", "significant") %in% names(x$edge_info))) {
    stop("`x` must be the result of get_differential_network().", call. = FALSE)
  }
  if (!is.null(top_n) && (!is.numeric(top_n) || length(top_n) != 1L ||
      !is.finite(top_n) || top_n < 1 || top_n != floor(top_n))) {
    stop("`top_n` must be a positive integer.", call. = FALSE)
  }
  if (is.null(significant_only)) significant_only <- type == "network"
  .ggnv_layout_flag(significant_only, "significant_only")
  if (type != "network" && ...length()) {
    stop("Additional ggNetView arguments require type = 'network'.", call. = FALSE)
  }

  observed <- x$edge_info[is.finite(x$edge_info$delta), , drop = FALSE]
  d <- if (significant_only) observed[observed$significant, , drop = FALSE] else observed
  d <- d[order(-abs(d$delta)), , drop = FALSE]
  contrast <- paste(x$groups[2L], "-", x$groups[1L])
  info <- sprintf("%d of %d tested pairs pass %s P < %g",
                  sum(observed$significant), nrow(observed),
                  if (x$settings$proc == "none") "raw" else x$settings$proc,
                  x$settings$p.threshold)
  colors <- c(Decrease = "#207797", Increase = "#CA5430")
  if (type == "network") {
    d <- d[d$delta != 0, , drop = FALSE]
    if (!is.null(top_n)) d <- utils::head(d, top_n)
    g <- if (significant_only && is.null(top_n)) x$graph else
      .ggnv_differential_graph(igraph::V(x$graph)$name, d)
    dots <- list(...)
    if (is.null(layout) && is.null(dots[["layout_reference"]])) layout <- "circle"
    opts <- list(graph_obj = g, layout = layout, seed = x$settings$seed,
                 edge_color = "change", edge_width = "weight",
                 edge_color_values = colors, edge_alpha = 0.8,
                 node_fill = if (is.null(dots[["node_label"]])) "#354F67" else "#E3EEF3",
                 node_label_size = 3)
    if (is.null(dots[["layout_reference"]])) opts$node_size_range <- c(2, 6)
    if ("graph_obj" %in% names(dots)) stop("The graph is derived from `x`.", call. = FALSE)
    p <- do.call(ggNetView, utils::modifyList(opts, dots, keep.null = TRUE))
    title <- if (significant_only) "Differential network" else "Exploratory differences"
    label <- list(
      ggplot2::labs(title = paste(title, contrast, sep = "   "),
                    subtitle = paste(nrow(d), "edges shown  | ", info)),
      ggplot2::theme(legend.box = "vertical", plot.title.position = "plot",
                     plot.title = ggplot2::element_text(size = 15, hjust = 0),
                     plot.subtitle = ggplot2::element_text(size = 11, colour = "#446072"))
    )
    if (inherits(p, "ggplot")) return(p + label)
    p$plot <- p$plot + label
    return(p)
  }

  axis_theme <- ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(axis.line = ggplot2::element_line(colour = "#677988"),
                   axis.text = ggplot2::element_text(colour = "#324F63"),
                   plot.subtitle = ggplot2::element_text(colour = "#446072"),
                   legend.position = "bottom")
  if (type == "interval") {
    if (!x$settings$bootstrap) {
      stop("Use `bootstrap` in get_differential_network() to estimate intervals.",
           call. = FALSE)
    }
    d <- d[is.finite(d$ci_low) & is.finite(d$ci_high), , drop = FALSE]
    d <- utils::head(d, if (is.null(top_n)) 12L else top_n)
    if (!nrow(d)) stop("No finite intervals match the selection.", call. = FALSE)
    d$pair <- factor(seq_len(nrow(d)), levels = rev(seq_len(nrow(d))))
    pair_labels <- setNames(paste(d$from, "/", d$to), as.character(d$pair))
    return(ggplot2::ggplot(d, ggplot2::aes(x = .data$delta, y = .data$pair)) +
      ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
      ggplot2::geom_segment(ggplot2::aes(x = .data$ci_low, xend = .data$ci_high,
                                         yend = .data$pair), colour = "#95AAB7", linewidth = 1) +
      ggplot2::geom_point(ggplot2::aes(fill = .data$delta), shape = 21, size = 3.4,
                          colour = "white", stroke = 0.6) +
      ggplot2::scale_y_discrete(labels = pair_labels) +
      ggplot2::scale_fill_gradient2(low = colors[1L], mid = "#869CAD",
                                    high = colors[2L], guide = "none") +
      ggplot2::labs(x = paste("Correlation difference  | ", contrast), y = NULL,
                    subtitle = info, caption = sprintf("%g%% pointwise bootstrap intervals",
                                                       100 * x$settings$conf.level)) +
      axis_theme)
  }

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$r1, y = .data$r2)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#E1E7EB") +
    ggplot2::geom_vline(xintercept = 0, colour = "#E1E7EB") +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "#8EA1B0") +
    ggplot2::geom_point(ggplot2::aes(fill = .data$delta), shape = 21, size = 2.8,
                        alpha = 0.9, colour = "white", stroke = 0.3) +
    ggplot2::geom_point(data = d[d$significant, , drop = FALSE], shape = 1,
                        size = 3.3, colour = "#1E303D") +
    ggplot2::scale_fill_gradient2(name = contrast, low = colors[1L],
                                   mid = "#C5D0DA", high = colors[2L]) +
    ggplot2::coord_fixed(xlim = c(-1, 1), ylim = c(-1, 1)) +
    ggplot2::labs(x = paste(x$groups[1L], "correlation"),
                  y = paste(x$groups[2L], "correlation"), subtitle = info) +
    axis_theme
  if (!is.null(top_n) && nrow(d)) {
    d$label <- ifelse(seq_len(nrow(d)) <= top_n, paste(d$from, "/", d$to), "")
    p <- p + ggrepel::geom_label_repel(
      data = d, ggplot2::aes(label = .data$label),
      seed = x$settings$seed, size = 3, box.padding = 0.2, point.padding = 0.3,
      label.size = 0, min.segment.length = 0, max.overlaps = Inf, colour = "#1E303D")
  }
  p
}
