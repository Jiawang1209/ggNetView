# Under the conditional null, every set with the observed stratum counts
# is equally likely, including the observed set itself. Never sample with
# replacement to fill a sparse stratum.
.ggnv_attack_strata <- function(ig, model, abundance_col, match_bins) {
  n <- igraph::vcount(ig)
  if (model == "degree") return(igraph::degree(ig))
  if (model != "abundance") return(rep.int(1L, n))
  if (!is.character(abundance_col) || length(abundance_col) != 1L ||
      !abundance_col %in% igraph::vertex_attr_names(ig)) {
    stop("`abundance_col` must name a numeric node attribute.", call. = FALSE)
  }
  x <- igraph::vertex_attr(ig, abundance_col)
  if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0)) {
    stop("`abundance_col` must contain finite nonnegative values.", call. = FALSE)
  }
  # Equal values always share a bin, even at empirical quantile boundaries.
  breaks <- unique(stats::quantile(x, seq(0, 1, length.out = min(match_bins, n) + 1L),
                                   names = FALSE))
  findInterval(x, breaks, rightmost.closed = TRUE)
}

.ggnv_attack_null <- function(ig, model, abundance_col, match_bins,
                              bootstrap, keep_isolates, before) {
  n <- igraph::vcount(ig)
  strata <- .ggnv_attack_strata(ig, model, abundance_col, match_bins)
  pools <- split(seq_len(n), strata)
  index <- match(as.character(strata), names(pools))
  cache <- new.env(parent = emptyenv())
  function(removed) {
    counts <- tabulate(index[removed], nbins = length(pools))
    key <- paste(counts, collapse = ",")
    if (!is.null(cache[[key]])) return(cache[[key]])
    used <- which(counts > 0L)
    draw <- function(i) {
      # Index through sample.int even for singleton strata.
      pool <- pools[[i]]
      pool[sample.int(length(pool), counts[i])]
    }
    fixed <- all(counts[used] == lengths(pools)[used])
    values <- vapply(seq_len(if (fixed) 1L else bootstrap), function(b) {
      idx <- if (fixed) removed else unlist(lapply(used, draw), use.names = FALSE)
      before - .ggnv_attack_metrics(.ggnv_survivors(ig, idx, keep_isolates), n)
    }, numeric(length(before)))
    if (fixed) values <- values[, rep.int(1L, bootstrap), drop = FALSE]
    cache[[key]] <- values
    values
  }
}

.ggnv_attack_effect <- function(observed, draws) {
  out <- t(vapply(seq_along(observed), function(i) {
    x <- draws[i, is.finite(draws[i, ])]
    n <- length(x)
    if (!n) return(c(NA_real_, NA_real_, NA_real_, NA_real_, 0))
    mu <- mean(x)
    sd <- stats::sd(x)
    # Eigenvalues of isomorphic survivor graphs can differ at machine
    # precision. Treat that spread as a constant reference, not a real SD.
    if (is.finite(sd) && sd <= 1e-12 * max(1, abs(x))) sd <- 0
    obs <- observed[i]
    ses <- p <- NA_real_
    if (is.finite(obs)) {
      if (is.finite(sd) && sd > 0) ses <- (obs - mu) / sd
      tol <- 1e-12 * max(1, abs(obs))
      tail_count <- min(sum(x >= obs - tol), sum(x <= obs + tol))
      p <- min(1, 2 * (1 + tail_count) / (1 + n))
    }
    c(mu, sd, ses, p, n)
  }, numeric(5)))
  colnames(out) <- c("null_mean", "null_sd", "SES", "p_value", "n_null")
  as.data.frame(out)
}
