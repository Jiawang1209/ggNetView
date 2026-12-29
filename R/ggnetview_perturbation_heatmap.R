#' Compare the effects of node removals across networks
#'
#' Display the long topology table from [get_network_perturbation()]. Columns
#' are networks. Each row is an independent target removed from the original
#' graph. The default loss is the original value minus the survivor value.
#' Missing targets and undefined statistics are grey, never zero.
#'
#' @param x An extended perturbation result or its `topology` table.
#' @param metric Name of one of the eight perturbation metrics.
#' @param value One of `"loss"`, `"relative_loss"`, `"SES"`, `"after"` or
#'   `"before"`. SES requires a matched or random null model.
#' @param fraction Requested removal fraction. Required when multiple
#'   snapshots exist per target and network.
#' @param show_values Print rounded values in each tile.
#' @param digits Number of digits after the decimal point.
#' @returns A ggplot object.
#' @md
#' @export
#' @examples
#' g <- igraph::make_ring(8)
#' igraph::V(g)$name <- letters[1:8]
#' igraph::V(g)$guild <- rep(c("A", "B"), each = 4)
#' fit <- get_network_perturbation(tidygraph::as_tbl_graph(g), "group",
#'                                 group_by = "guild")
#' ggnetview_perturbation_heatmap(fit, metric = "Efficiency")
ggnetview_perturbation_heatmap <- function(x, metric = "Natural_connectivity",
                                           value = c("loss", "relative_loss", "SES",
                                                     "after", "before"),
                                           fraction = NULL, show_values = TRUE, digits = 2) {
  value <- match.arg(value)
  d <- if (is.data.frame(x)) x else x$topology
  if (!is.data.frame(d) || !all(c("metric","network","target","fraction",value) %in% names(d))) {
    stop("Supply an extended perturbation result with column `", value, "`.",
         if (value == "SES") " Set `null_model` when fitting.", call. = FALSE)
  }
  if (length(metric) != 1L || !metric %in% d$metric) stop("Unknown `metric`.")
  d <- d[d$metric == metric, , drop = FALSE]
  if (!is.null(fraction)) {
    if (!is.numeric(fraction) || length(fraction) != 1L || !is.finite(fraction) ||
        fraction <= 0 || fraction > 1) stop("Supply one `fraction` in (0, 1].")
    d <- d[is.na(d$fraction) | abs(d$fraction - fraction) < 1e-10, , drop = FALSE]
    if (!any(is.finite(d$fraction))) stop("No results for that `fraction`.")
  }
  if (anyDuplicated(d[c("network","target")])) {
    stop("Select a single `fraction` per network and target.")
  }
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits < 0 || digits > 12 || digits != floor(digits)) stop("Invalid `digits`.")
  d$network <- factor(d$network, levels = unique(d$network))
  d$target <- factor(d$target, levels = rev(unique(d$target)))
  d$.score <- d[[value]]
  d$.score[!is.finite(d$.score)] <- NA_real_
  d$.text <- ifelse(is.na(d$.score), "NA", sprintf("%.*f", as.integer(digits), d$.score))
  bound <- max(abs(d$.score), 0, na.rm = TRUE)
  if (bound == 0) bound <- 1
  d$.ink <- ifelse(!is.na(d$.score) & abs(d$.score) > 0.63 * bound, "white", "#182535")
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$network, y = .data$target)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$.score), colour = "white", linewidth = 0.6) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", high = "#B2182B", mid = "#FAFAF7",
                                  limits = c(-bound, bound), na.value = "#DDE2E6") +
    ggplot2::labs(x = NULL, y = NULL, fill = value, title = metric) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text = ggplot2::element_text(colour = "grey15"))
  if (isTRUE(show_values)) {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = .data$.text, colour = .data$.ink), size = 3.5) +
      ggplot2::scale_colour_identity()
  }
  p
}
