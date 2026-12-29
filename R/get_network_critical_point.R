#' Locate a loss threshold or a change in the slope of an attack curve
#'
#' The threshold estimate is the first observed fraction at or below the
#' specified proportion of the original positive value. The steepest decline
#' is reported at the right endpoint of the interval with the largest positive
#' loss per unit fraction. The breakpoint is an exploratory continuous
#' two-segment least-squares fit over observed interior knots, requiring two
#' observations on either side and improvement over a straight line. None
#' of these estimates establishes a statistically significant transition.
#'
#' @param x A [get_network_perturbation()] result or its `curve` data frame.
#' @param metric A single metric name.
#' @param threshold Proportion of the baseline remaining, between 0 and 1.
#' @param method One of `"threshold"`, `"steepest"`, `"breakpoint"` or
#'   `"all"`. Use increasing removal fractions for progressive attacks.
#' @returns A data frame per network, strategy, target and method with the
#'   fraction, value, baseline, cutoff, preceding fraction and status.
#'   Missing estimates are explicitly flagged. Only sampled fractions are
#'   evaluated. A fixed knockout supplies just two points, so it cannot
#'   identify a breakpoint. Duplicate fractions are averaged within a series.
#' @md
#' @export
#' @examples
#' g <- tidygraph::as_tbl_graph(igraph::make_ring(10))
#' fit <- get_network_perturbation(g, "targeted", plot = FALSE)
#' get_network_critical_point(fit, method = "all")
get_network_critical_point <- function(x, metric = "LCC_fraction", threshold = 0.5,
                                       method = c("threshold", "steepest", "breakpoint", "all")) {
  method <- match.arg(method)
  if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold) ||
      threshold < 0 || threshold > 1) stop("`threshold` must lie in [0, 1].")
  d <- if (is.data.frame(x)) x else x$curve
  if (!is.data.frame(d) || !all(c("metric","strategy","fraction","value") %in% names(d)) ||
      !is.numeric(d$value) || !is.numeric(d$fraction) || length(metric) != 1L ||
      !metric %in% d$metric) stop("Supply a valid perturbation curve and metric.")
  d <- d[d$metric == metric, , drop = FALSE]
  if (!"network" %in% names(d)) d$network <- "network"
  if (!"target" %in% names(d)) d$target <- d$strategy
  groups <- dplyr::group_split(d, .data$network, .data$strategy, .data$target)
  methods <- if (method == "all") c("threshold","steepest","breakpoint") else method
  dplyr::bind_rows(lapply(groups, function(g) {
    key <- g[1L, c("network","strategy","target","metric")]
    g <- g[is.finite(g$fraction) & is.finite(g$value), ]
    fractions <- sort(unique(g$fraction))
    y <- vapply(fractions, function(f) mean(g$value[g$fraction == f]), numeric(1))
    dplyr::bind_rows(lapply(methods, function(m) {
      .ggnv_critical_estimate(key, fractions, y, threshold, m)
    }))
  }))
}

.ggnv_critical_estimate <- function(key, x, y, threshold, method) {
  baseline <- y[match(0, x)]
  cutoff <- if (method == "threshold") threshold * baseline else NA_real_
  i <- NA_integer_
  n <- length(x)
  status <- "ok"
  if (n < 2L || !is.finite(baseline)) {
    status <- "insufficient_data"
  } else if (method == "threshold") {
    if (baseline <= 0) {
      status <- "nonpositive_baseline"
    } else {
      i <- which(y <= cutoff)[1L]
      if (is.na(i)) status <- "not_reached"
    }
  } else if (method == "steepest") {
    slopes <- diff(y) / diff(x)
    if (any(slopes < 0)) i <- which.min(slopes) + 1L else status <- "no_decline"
  } else if (n < 5L) {
    status <- "insufficient_data"
  } else {
    knots <- 3L:(n - 2L)
    rss <- function(design) sum(stats::lm.fit(design, y)$residuals^2)
    straight <- rss(cbind(1, x))
    errors <- vapply(knots, function(j) rss(cbind(1, x, pmax(x - x[j], 0))), numeric(1))
    tol <- 100 * .Machine$double.eps * sum(y^2)
    if (straight - min(errors) > tol) i <- knots[which.min(errors)] else status <- "no_break"
  }
  data.frame(key, method = method, baseline = baseline, cutoff = cutoff,
             previous_fraction = if (!is.na(i) && i > 1L) x[i - 1L] else NA_real_,
             fraction = x[i], value = y[i], status = status, row.names = NULL)
}
